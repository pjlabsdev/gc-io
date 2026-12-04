//! FASTA mit FAI-Index: Index bauen wie `samtools faidx`, Ausschnitte lesen.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use crate::fehler::{fehler, Code};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FaiEntry {
    pub name: String,
    pub len: u64,
    pub offset: u64,
    pub line_bases: u64,
    pub line_width: u64,
}

/// Baut den FAI-Index einer unkomprimierten FASTA (Text wie samtools 1.19).
pub fn build_fai<R: Read>(r: R) -> io::Result<Vec<FaiEntry>> {
    let mut br = BufReader::with_capacity(1 << 20, r);
    let mut out: Vec<FaiEntry> = Vec::new();
    let mut pos = 0u64;
    let mut line = Vec::new();
    let mut cur: Option<FaiEntry> = None;
    // Zeilen einer Sequenz: alle außer der letzten müssen gleich lang sein.
    let mut last_short = false;
    loop {
        line.clear();
        let n = br.read_until(b'\n', &mut line)? as u64;
        if n == 0 {
            break;
        }
        if line[0] == b'>' {
            if let Some(e) = cur.take() {
                out.push(e);
            }
            let name_end = line
                .iter()
                .position(|&c| c == b' ' || c == b'\t' || c == b'\n' || c == b'\r')
                .unwrap_or(line.len());
            cur = Some(FaiEntry {
                name: String::from_utf8_lossy(&line[1..name_end]).into_owned(),
                len: 0,
                offset: pos + n,
                line_bases: 0,
                line_width: 0,
            });
            last_short = false;
        } else if let Some(e) = cur.as_mut() {
            let mut bases = n;
            if line.ends_with(b"\n") {
                bases -= 1;
            }
            if line.ends_with(b"\r\n") {
                bases -= 1;
            }
            if bases > 0 {
                if e.line_bases == 0 {
                    e.line_bases = bases;
                    e.line_width = n;
                } else if last_short || bases > e.line_bases || (bases < e.line_bases && false) {
                    return Err(fehler(
                        Code::F001,
                        format!("{}: ungleiche Zeilenlängen", e.name),
                    ));
                }
                if bases < e.line_bases {
                    last_short = true;
                }
                e.len += bases;
            }
        }
        pos += n;
    }
    if let Some(e) = cur.take() {
        out.push(e);
    }
    Ok(out)
}

pub fn fai_text(v: &[FaiEntry]) -> String {
    v.iter()
        .map(|e| {
            format!(
                "{}\t{}\t{}\t{}\t{}\n",
                e.name, e.len, e.offset, e.line_bases, e.line_width
            )
        })
        .collect()
}

pub fn parse_fai(t: &str) -> io::Result<Vec<FaiEntry>> {
    t.lines()
        .filter(|l| !l.is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 5 {
                return Err(fehler(Code::F001, format!("FAI-Zeile ungültig: {l}")));
            }
            let n = |s: &str| {
                s.parse::<u64>()
                    .map_err(|_| fehler(Code::F001, format!("FAI-Zahl ungültig: {l}")))
            };
            Ok(FaiEntry {
                name: f[0].into(),
                len: n(f[1])?,
                offset: n(f[2])?,
                line_bases: n(f[3])?,
                line_width: n(f[4])?,
            })
        })
        .collect()
}

/// FASTA mit wahlfreiem Zugriff.
pub struct Fasta {
    f: File,
    pub entries: Vec<FaiEntry>,
    by_name: HashMap<String, usize>,
    cache: Option<(usize, Vec<u8>)>,
    /// Kleiner Fensterspeicher: (id, Start, Basen) für viele nahe Abfragen.
    win: Option<(usize, u64, Vec<u8>)>,
}

impl Fasta {
    /// Öffnet `ref.fa` mit `ref.fa.fai` (fehlt sie, wird sie gebaut und daneben gelegt).
    pub fn open(path: impl AsRef<Path>) -> io::Result<Fasta> {
        let p = path.as_ref();
        let fai: PathBuf = format!("{}.fai", p.display()).into();
        let entries = if fai.exists() {
            parse_fai(&std::fs::read_to_string(&fai)?)?
        } else {
            let e = build_fai(File::open(p)?)?;
            let _ = std::fs::write(&fai, fai_text(&e));
            e
        };
        let by_name = entries
            .iter()
            .enumerate()
            .map(|(i, e)| (e.name.clone(), i))
            .collect();
        Ok(Fasta {
            f: File::open(p)?,
            entries,
            by_name,
            cache: None,
            win: None,
        })
    }

    pub fn id(&self, name: &str) -> Option<usize> {
        self.by_name.get(name).copied()
    }

    /// Ausschnitt [beg, end) 0-basiert, Groß-/Kleinschreibung wie in der Datei.
    pub fn fetch(&mut self, id: usize, beg: u64, end: u64) -> io::Result<Vec<u8>> {
        let e = &self.entries[id];
        let end = end.min(e.len);
        if beg >= end {
            return Ok(Vec::new());
        }
        if let Some((cid, seq)) = &self.cache {
            if *cid == id {
                return Ok(seq[beg as usize..end as usize].to_vec());
            }
        }
        // Fenster von 256 kB um die Abfrage laden; sortierte VCFs fragen meist nahe Stellen.
        const WIN: u64 = 1 << 18;
        if let Some((wid, ws, wb)) = &self.win {
            if *wid == id && beg >= *ws && end <= *ws + wb.len() as u64 {
                return Ok(wb[(beg - ws) as usize..(end - ws) as usize].to_vec());
            }
        }
        if end - beg < WIN / 4 {
            let ws = beg.saturating_sub(1024);
            let we = (ws + WIN).min(self.entries[id].len);
            if end <= we {
                let wb = self.fetch_raw(id, ws, we)?;
                let r = wb[(beg - ws) as usize..(end - ws) as usize].to_vec();
                self.win = Some((id, ws, wb));
                return Ok(r);
            }
        }
        self.fetch_raw(id, beg, end)
    }

    fn fetch_raw(&mut self, id: usize, beg: u64, end: u64) -> io::Result<Vec<u8>> {
        let e = &self.entries[id];
        let lb = e.line_bases;
        let lw = e.line_width;
        let off = |p: u64| e.offset + p / lb * lw + p % lb;
        let a = off(beg);
        let b = off(end - 1) + 1;
        let mut raw = vec![0u8; (b - a) as usize];
        self.f.seek(SeekFrom::Start(a))?;
        self.f.read_exact(&mut raw)?;
        // Zeilenweise kopieren: die erste Zeile endet nach `lb - beg % lb` Basen,
        // danach folgen je `lw - lb` Zeilenend-Bytes und `lb` Basen.
        let n = (end - beg) as usize;
        if lw == lb || raw.len() == n {
            raw.truncate(n);
            return Ok(raw);
        }
        let mut out = Vec::with_capacity(n);
        let mut p = 0usize;
        let mut take = ((lb - beg % lb) as usize).min(n);
        while out.len() < n {
            let t = take.min(n - out.len()).min(raw.len().saturating_sub(p));
            if t == 0 {
                return Err(fehler(
                    Code::F001,
                    format!("{}: FASTA passt nicht zum FAI", e.name),
                ));
            }
            out.extend_from_slice(&raw[p..p + t]);
            p += t + (lw - lb) as usize;
            take = lb as usize;
        }
        Ok(out)
    }

    /// Lädt eine ganze Sequenz in den Zwischenspeicher (schnell bei vielen Abfragen).
    pub fn load(&mut self, id: usize) -> io::Result<()> {
        if self.cache.as_ref().map(|c| c.0) == Some(id) {
            return Ok(());
        }
        self.cache = None;
        let len = self.entries[id].len;
        let s = self.fetch(id, 0, len)?;
        self.cache = Some((id, s));
        Ok(())
    }

    /// Zwischengespeicherte Sequenz, falls geladen.
    pub fn cached(&self, id: usize) -> Option<&[u8]> {
        self.cache.as_ref().filter(|c| c.0 == id).map(|c| &c.1[..])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fai_wie_samtools() {
        let fa = b">a beschreibung\nACGTA\nCGTAC\nGG\n>b\nTTTT\nTT\n";
        let e = build_fai(&fa[..]).unwrap();
        assert_eq!(fai_text(&e), "a\t12\t16\t5\t6\nb\t6\t34\t4\t5\n");
    }
}
