//! Tabix für Textformate (VCF, BED, GFF, SAM und allgemein): Index bauen und Bereiche lesen.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufReader, Read, Seek};
use std::path::Path;

use super::{Format, Index};
use crate::bgzf;
use crate::fehler::{fehler, Code};

/// Spaltenbelegung wie htslib `tbx_conf_t`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Conf {
    /// 0 allgemein, 1 SAM, 2 VCF; Bit 0x10000 = Start 0-basiert (BED).
    pub preset: i32,
    pub sc: i32,
    pub bc: i32,
    pub ec: i32,
    pub meta: u8,
    pub skip: i32,
}

pub const TBX_GENERIC: i32 = 0;
pub const TBX_SAM: i32 = 1;
pub const TBX_VCF: i32 = 2;
pub const TBX_UCSC: i32 = 0x10000;

impl Conf {
    pub const VCF: Conf = Conf {
        preset: TBX_VCF,
        sc: 1,
        bc: 2,
        ec: 0,
        meta: b'#',
        skip: 0,
    };
    pub const BED: Conf = Conf {
        preset: TBX_UCSC,
        sc: 1,
        bc: 2,
        ec: 3,
        meta: b'#',
        skip: 0,
    };
    pub const GFF: Conf = Conf {
        preset: TBX_GENERIC,
        sc: 1,
        bc: 4,
        ec: 5,
        meta: b'#',
        skip: 0,
    };
    pub const SAM: Conf = Conf {
        preset: TBX_SAM,
        sc: 3,
        bc: 4,
        ec: 0,
        meta: b'@',
        skip: 0,
    };

    pub fn preset(name: &str) -> Option<Conf> {
        match name {
            "vcf" => Some(Self::VCF),
            "bed" => Some(Self::BED),
            "gff" => Some(Self::GFF),
            "sam" => Some(Self::SAM),
            _ => None,
        }
    }

    /// Wählt die Vorgabe nach der Dateiendung wie `tabix` ohne `-p`.
    pub fn from_path(p: &str) -> Option<Conf> {
        let p = p
            .strip_suffix(".gz")
            .or_else(|| p.strip_suffix(".bgz"))
            .unwrap_or(p);
        let ext = p.rsplit('.').next()?;
        match ext {
            "vcf" => Some(Self::VCF),
            "bed" => Some(Self::BED),
            "gff" | "gtf" | "gff3" => Some(Self::GFF),
            "sam" => Some(Self::SAM),
            _ => None,
        }
    }
}

/// Liest Chromosom, Start und Ende (0-basiert, halboffen) aus einer Textzeile.
/// `None`, wenn die Zeile zu wenige Spalten hat.
pub fn parse_interval<'a>(conf: &Conf, line: &'a [u8]) -> Option<(&'a [u8], i64, i64)> {
    let mut name: &[u8] = &[];
    let mut beg = -1i64;
    let mut end = -1i64;
    let fmt = conf.preset & 0xffff;
    let mut id = 0;
    let mut b = 0usize;
    let n = line.len();
    // Nur bis zur letzten gebrauchten Spalte lesen (1000G-Zeilen sind ~20 kB lang).
    let last = match fmt {
        TBX_VCF => conf.sc.max(conf.bc).max(8),
        TBX_SAM => conf.sc.max(conf.bc).max(6),
        _ => conf.sc.max(conf.bc).max(conf.ec),
    };
    let mut i = 0usize;
    while i <= n && id < last {
        if i < n {
            match memchr::memchr(b'\t', &line[i..]) {
                Some(k) => i += k,
                None => i = n,
            }
        }
        if i == n || line[i] == b'\t' {
            id += 1;
            let f = &line[b..i];
            if id == conf.sc {
                name = f;
            } else if id == conf.bc {
                beg = parse_int(f);
                if conf.preset & TBX_UCSC == 0 {
                    beg -= 1;
                }
                if beg < 0 {
                    beg = 0;
                }
                // Ende vorläufig wie htslib: beg + 1.
                end = beg + 1;
            } else if fmt == TBX_GENERIC {
                if id == conf.ec {
                    end = parse_int(f);
                }
            } else if fmt == TBX_SAM {
                if id == 6 {
                    // CIGAR: Länge auf der Referenz.
                    let mut l = 0i64;
                    let mut x = 0i64;
                    for &c in f {
                        if c.is_ascii_digit() {
                            x = x * 10 + (c - b'0') as i64;
                        } else {
                            if matches!(c, b'M' | b'D' | b'N' | b'=' | b'X') {
                                l += x;
                            }
                            x = 0;
                        }
                    }
                    if l < 1 {
                        l = 1;
                    }
                    end = beg + l;
                }
            } else if fmt == TBX_VCF {
                if id == 4 {
                    if !f.is_empty() {
                        end = beg + f.len() as i64;
                    }
                } else if id == 8 {
                    if let Some(e) = info_end(f) {
                        if e > beg {
                            end = e;
                        }
                    }
                }
            }
            b = i + 1;
        }
        i += 1;
    }
    if name.is_empty() || beg < 0 || end < 0 {
        return None;
    }
    Some((name, beg, end))
}

fn parse_int(f: &[u8]) -> i64 {
    // wie strtoll: führende Ziffern, Rest wird ignoriert.
    let mut v = 0i64;
    let mut neg = false;
    let mut s = f;
    if let Some((&b'-', r)) = s.split_first() {
        neg = true;
        s = r;
    } else if let Some((&b'+', r)) = s.split_first() {
        s = r;
    }
    for &c in s {
        if !c.is_ascii_digit() {
            break;
        }
        v = v.saturating_mul(10).saturating_add((c - b'0') as i64);
    }
    if neg {
        -v
    } else {
        v
    }
}

/// `END=` in INFO: am Anfang oder nach `;` (htslib 1.19 `get_intv`).
fn info_end(info: &[u8]) -> Option<i64> {
    let pos = if info.starts_with(b"END=") {
        Some(4)
    } else {
        find(info, b";END=").map(|p| p + 5)
    }?;
    let s = &info[pos..];
    if s.first() == Some(&b'.') {
        return None;
    }
    if !s
        .first()
        .is_some_and(|c| c.is_ascii_digit() || *c == b'-' || *c == b'+')
    {
        return None;
    }
    Some(parse_int(s))
}

fn find(h: &[u8], n: &[u8]) -> Option<usize> {
    // memmem statt Fenster-Vergleich: HG002-INFO ist ~400 Byte lang, die Suche nach ";END="
    // war die Hälfte der Indexzeit (tabix HG002 2,4 s, auch mit 4 Fäden).
    memchr::memmem::find(h, n)
}

/// Tabix-Kopf (`meta` in TBI/CSI): Format, Spalten, Namen.
pub fn meta_bytes(conf: &Conf, names: &[Vec<u8>]) -> Vec<u8> {
    let mut o = Vec::new();
    for v in [
        conf.preset,
        conf.sc,
        conf.bc,
        conf.ec,
        conf.meta as i32,
        conf.skip,
    ] {
        o.extend_from_slice(&v.to_le_bytes());
    }
    let mut nm = Vec::new();
    for n in names {
        nm.extend_from_slice(n);
        nm.push(0);
    }
    o.extend_from_slice(&(nm.len() as i32).to_le_bytes());
    o.extend_from_slice(&nm);
    o
}

/// Liest Conf und Namen aus `meta`.
pub fn parse_meta(meta: &[u8]) -> io::Result<(Conf, Vec<Vec<u8>>)> {
    if meta.len() < 28 {
        return Err(fehler(Code::I001, "tabix header too short"));
    }
    let g = |i: usize| i32::from_le_bytes(meta[i * 4..i * 4 + 4].try_into().unwrap());
    let conf = Conf {
        preset: g(0),
        sc: g(1),
        bc: g(2),
        ec: g(3),
        meta: g(4) as u8,
        skip: g(5),
    };
    let l = g(6) as usize;
    if 28 + l > meta.len() {
        return Err(fehler(Code::I001, "tabix names truncated"));
    }
    let names = meta[28..28 + l]
        .split(|&c| c == 0)
        .filter(|s| !s.is_empty())
        .map(|s| s.to_vec())
        .collect();
    Ok((conf, names))
}

/// Baut einen Tabix-Index (TBI, oder CSI mit `min_shift > 0`) für eine BGZF-Textdatei.
/// Beim CSI hängt die Ebenenzahl wie bei htslib nur von `min_shift` ab.
pub fn build<R: Read + Send + 'static>(
    reader: R,
    conf: &Conf,
    min_shift: u32,
    threads: usize,
) -> io::Result<Index> {
    let (fmt, min_shift, n_lvls) = if min_shift > 0 {
        (Format::Csi, min_shift, (31 - min_shift).div_ceil(3))
    } else {
        (Format::Tbi, 14, 5)
    };
    let mut r = bgzf::MtReader::new(reader, threads);
    let mut names: Vec<Vec<u8>> = Vec::new();
    let mut ids: HashMap<Vec<u8>, i32> = HashMap::new();
    let mut idx: Option<Index> = None;
    let mut line = Vec::with_capacity(1 << 16);
    let mut lineno = 0i32;
    let mut last_off = 0u64;
    loop {
        line.clear();
        let n = r.read_until_into(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        lineno += 1;
        if lineno <= conf.skip || line.first() == Some(&conf.meta) {
            last_off = r.virtual_position();
            continue;
        }
        if idx.is_none() {
            idx = Some(Index::new(fmt, 0, last_off, min_shift, n_lvls));
        }
        let l = if line.last() == Some(&b'\r') {
            &line[..line.len() - 1]
        } else {
            &line[..]
        };
        let (name, beg, end) = parse_interval(conf, l).ok_or_else(|| {
            fehler(
                Code::V002,
                format!("line {lineno}: too few columns for the index"),
            )
        })?;
        let tid = match ids.get(name) {
            Some(&t) => t,
            None => {
                let t = names.len() as i32;
                names.push(name.to_vec());
                ids.insert(name.to_vec(), t);
                t
            }
        };
        idx.as_mut()
            .unwrap()
            .push(tid, beg, end, r.virtual_position(), true)
            .map_err(|e| fehler(Code::I002, format!("line {lineno}: {e}")))?;
    }
    let mut idx = idx.unwrap_or_else(|| Index::new(fmt, 0, last_off, min_shift, n_lvls));
    idx.finish(r.virtual_position());
    idx.meta = meta_bytes(conf, &names);
    Ok(idx)
}

/// Baut den Index für eine Datei und schreibt `<datei>.tbi` bzw. `.csi`.
pub fn index_file(
    path: &Path,
    conf: &Conf,
    min_shift: u32,
    threads: usize,
) -> io::Result<std::path::PathBuf> {
    let f = BufReader::with_capacity(1 << 20, File::open(path)?);
    let idx = build(f, conf, min_shift, threads)?;
    let ext = if min_shift > 0 { "csi" } else { "tbi" };
    let out = path.with_file_name(format!(
        "{}.{ext}",
        path.file_name().unwrap().to_string_lossy()
    ));
    let tmp = out.with_extension(format!("{ext}.tmp"));
    idx.write(std::io::BufWriter::new(File::create(&tmp)?))?;
    std::fs::rename(&tmp, &out)?;
    Ok(out)
}

/// Bereich `chr`, `chr:beg`, `chr:beg-end` (1-basiert, einschließlich) → 0-basiert halboffen.
pub fn parse_region(s: &str) -> io::Result<(String, i64, i64)> {
    let (name, rest) = match s.rfind(':') {
        Some(p)
            if s[p + 1..]
                .chars()
                .all(|c| c.is_ascii_digit() || c == ',' || c == '-')
                && p + 1 < s.len() =>
        {
            (&s[..p], Some(&s[p + 1..]))
        }
        _ => (s, None),
    };
    let num = |t: &str| -> io::Result<i64> {
        t.replace(',', "")
            .parse::<i64>()
            .map_err(|_| fehler(Code::I003, format!("region {s}: number invalid")))
    };
    let (beg, end) = match rest {
        None => (0, i64::MAX >> 2),
        Some(r) => match r.split_once('-') {
            Some((a, "")) => (num(a)? - 1, i64::MAX >> 2),
            Some((a, b)) => (num(a)? - 1, num(b)?),
            None => (num(r)? - 1, i64::MAX >> 2),
        },
    };
    if beg < 0 || beg >= end {
        return Err(fehler(Code::I003, format!("region {s}: start after end")));
    }
    Ok((name.to_string(), beg, end))
}

/// Indizierte Textdatei: Kopf lesen und Bereiche abfragen.
pub struct Tabix<R> {
    pub reader: bgzf::Reader<R>,
    pub index: Index,
    pub conf: Conf,
    pub names: Vec<Vec<u8>>,
    ids: HashMap<Vec<u8>, usize>,
}

impl Tabix<BufReader<File>> {
    /// Öffnet `datei` mit `datei.tbi` oder `datei.csi`.
    pub fn open(path: &Path) -> io::Result<Self> {
        let p = path.to_string_lossy();
        let idx_path = [format!("{p}.tbi"), format!("{p}.csi")]
            .into_iter()
            .find(|x| Path::new(x).exists())
            .ok_or_else(|| fehler(Code::I001, format!("no index for {p}")))?;
        let index = Index::read(File::open(idx_path)?)?;
        Self::with_index(BufReader::with_capacity(1 << 16, File::open(path)?), index)
    }
}

impl<R: Read + Seek> Tabix<R> {
    pub fn with_index(inner: R, index: Index) -> io::Result<Self> {
        let (conf, names) = parse_meta(&index.meta)?;
        let ids = names
            .iter()
            .enumerate()
            .map(|(i, n)| (n.clone(), i))
            .collect();
        Ok(Tabix {
            reader: bgzf::Reader::new(inner),
            index,
            conf,
            names,
            ids,
        })
    }

    /// Alle Kopfzeilen (beginnen mit dem Meta-Zeichen) mit Zeilenende.
    pub fn header(&mut self) -> io::Result<Vec<u8>> {
        self.reader.seek_virtual(0)?;
        let mut out = Vec::new();
        let mut line = Vec::new();
        let mut lineno = 0;
        loop {
            line.clear();
            let n = self.reader.read_until_into(b'\n', &mut line)?;
            if n == 0 {
                break;
            }
            lineno += 1;
            if lineno <= self.conf.skip || line.first() == Some(&self.conf.meta) {
                out.extend_from_slice(&line);
                out.push(b'\n');
            } else {
                break;
            }
        }
        Ok(out)
    }

    /// Ruft `f` für jede Zeile auf, die [beg, end) überlappt (ohne Zeilenende).
    pub fn query(
        &mut self,
        name: &str,
        beg: i64,
        end: i64,
        mut f: impl FnMut(&[u8]) -> io::Result<()>,
    ) -> io::Result<()> {
        let Some(&tid) = self.ids.get(name.as_bytes()) else {
            return Ok(());
        };
        let chunks = self.index.query(tid, beg, end);
        let mut line = Vec::new();
        for c in chunks {
            self.reader.seek_virtual(c.beg)?;
            while self.reader.virtual_position() < c.end {
                line.clear();
                if self.reader.read_until_into(b'\n', &mut line)? == 0 {
                    break;
                }
                if line.first() == Some(&self.conf.meta) {
                    continue;
                }
                let l = if line.last() == Some(&b'\r') {
                    &line[..line.len() - 1]
                } else {
                    &line[..]
                };
                let Some((n, b, e)) = parse_interval(&self.conf, l) else {
                    continue;
                };
                if n != name.as_bytes() {
                    break;
                }
                if b >= end {
                    break;
                }
                if e > beg {
                    f(l)?;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn intervalle() {
        let v = b"chr1\t100\t.\tACG\tA\t.\tPASS\tX=1;END=500\tGT";
        assert_eq!(parse_interval(&Conf::VCF, v), Some((&b"chr1"[..], 99, 500)));
        let v = b"chr1\t100\t.\tACG\tA\t.\tPASS\tSVEND=900\tGT";
        assert_eq!(parse_interval(&Conf::VCF, v), Some((&b"chr1"[..], 99, 102)));
        let b = b"chr2\t10\t20\tname";
        assert_eq!(parse_interval(&Conf::BED, b), Some((&b"chr2"[..], 10, 20)));
        let g = b"chr3\tsrc\tgene\t5\t9\t.";
        assert_eq!(parse_interval(&Conf::GFF, g), Some((&b"chr3"[..], 4, 9)));
        assert_eq!(
            parse_region("chr1:1,000-2,000").unwrap(),
            ("chr1".into(), 999, 2000)
        );
        assert!(parse_region("chr1:5-1").is_err());
    }
}
