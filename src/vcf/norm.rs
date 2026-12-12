//! Varianten normalisieren wie `bcftools norm -f REF` (1.19): links ausrichten,
//! gemeinsame Basen kürzen, Ausgabe nach Position sortiert.

use std::borrow::Cow;
use std::collections::VecDeque;
use std::io;

use crate::fasta::Fasta;
use crate::fehler::{fehler, Code};

/// Fensterlänge nach links beim Auffüllen (bcftools `--aln-win`... intern 100).
const ALN_WIN: u64 = 100;
/// Puffer für das Umsortieren (bcftools `--site-win`, Vorgabe 1000).
pub const SITE_WIN: i64 = 1000;

#[derive(Default, Debug, Clone, Copy)]
pub struct Stats {
    pub total: u64,
    /// Aufgeteilte mehrallelische Zeilen (`-m-`).
    pub split: u64,
    pub realigned: u64,
    pub skipped: u64,
}

#[derive(Debug, PartialEq, Eq)]
pub enum Outcome {
    Unchanged,
    Changed,
    /// Symbolisch, `*`, N/IUPAC im ALT oder doppelte Allele: unverändert ausgegeben.
    Skip,
}

fn iupac_to_n(c: u8) -> u8 {
    match c.to_ascii_uppercase() {
        b'A' | b'C' | b'G' | b'T' | b'N' => c,
        _ => b'N',
    }
}

fn has_non_acgtn(s: &[u8]) -> bool {
    s.iter()
        .any(|c| !matches!(c.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
}

/// Normalisiert ein Allel-Set an `pos` (0-basiert). Ändert `pos` und `als`.
pub fn realign(
    fa: &mut Fasta,
    rid: usize,
    pos: &mut u64,
    als: &mut [Vec<u8>],
) -> io::Result<Outcome> {
    let reflen = als[0].len() as u64;
    let mut r = if let Some(s) = fa.cached(rid) {
        s[(*pos as usize).min(s.len())..((*pos + reflen) as usize).min(s.len())].to_vec()
    } else {
        fa.fetch(rid, *pos, *pos + reflen)?
    };
    r.make_ascii_uppercase();
    for c in r.iter_mut() {
        *c = iupac_to_n(*c);
    }
    for c in als[0].iter_mut() {
        *c = iupac_to_n(*c);
    }
    if !r.eq_ignore_ascii_case(&als[0]) {
        return Err(fehler(
            Code::F001,
            format!(
                "REF does not match the reference at position {}: FASTA '{}' against VCF '{}'",
                *pos + 1,
                String::from_utf8_lossy(&r),
                String::from_utf8_lossy(&als[0])
            ),
        ));
    }
    if als.len() == 1 {
        return Ok(Outcome::Unchanged);
    }
    for i in 0..als.len() {
        let a = &als[i];
        if a.first() == Some(&b'<') || a.first() == Some(&b'*') || has_non_acgtn(a) {
            return Ok(Outcome::Skip);
        }
        if i > 0 && a.len() == als[0].len() && a.eq_ignore_ascii_case(&als[0]) {
            return Ok(Outcome::Skip);
        }
    }
    let ori_pos = *pos;
    let ori_ref = als[0].clone();
    // rechts kürzen
    loop {
        let last0 = als[0][als[0].len() - 1].to_ascii_uppercase();
        let mut min_len = als[0].len();
        let mut same = true;
        for a in als[1..].iter() {
            if a[a.len() - 1].to_ascii_uppercase() != last0 {
                same = false;
                break;
            }
            min_len = min_len.min(a.len());
        }
        if !same {
            break;
        }
        if min_len <= 1 && *pos == 0 {
            break;
        }
        let mut pad = false;
        for a in als.iter_mut() {
            a.pop();
            if a.is_empty() {
                pad = true;
            }
        }
        if pad {
            let npad = (*pos).min(ALN_WIN);
            let mut add = if let Some(s) = fa.cached(rid) {
                s[(*pos - npad) as usize..*pos as usize].to_vec()
            } else {
                fa.fetch(rid, *pos - npad, *pos)?
            };
            for c in add.iter_mut() {
                *c = iupac_to_n(*c);
            }
            for a in als.iter_mut() {
                let mut v = add.clone();
                v.extend_from_slice(a);
                *a = v;
            }
            *pos -= npad;
        }
    }
    // links kürzen (bcftools vergleicht hier mit Groß-/Kleinschreibung)
    let mut ntrim = 0usize;
    loop {
        let mut min_len = als[0].len() - ntrim;
        let mut same = true;
        for a in als[1..].iter() {
            if als[0][ntrim] != a[ntrim] {
                same = false;
                break;
            }
            min_len = min_len.min(a.len() - ntrim);
        }
        if !same || min_len <= 1 {
            break;
        }
        ntrim += 1;
    }
    if ntrim > 0 {
        for a in als.iter_mut() {
            a.drain(..ntrim);
        }
        *pos += ntrim as u64;
    }
    if ori_pos == *pos && als[0].eq_ignore_ascii_case(&ori_ref) {
        return Ok(Outcome::Unchanged);
    }
    Ok(Outcome::Changed)
}

/// Puffer, der Zeilen nach Position sortiert ausgibt (stabil wie bcftools).
pub struct SortBuf<T = Vec<u8>> {
    buf: VecDeque<(usize, i64, T)>,
}

impl<T> Default for SortBuf<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T> SortBuf<T> {
    pub fn new() -> Self {
        SortBuf {
            buf: VecDeque::new(),
        }
    }

    /// Fügt eine Zeile ein; gibt Zeilen aus, die sicher vor allen späteren liegen.
    pub fn push(
        &mut self,
        rid: usize,
        pos: i64,
        line: T,
        out: &mut impl FnMut(T) -> io::Result<()>,
    ) -> io::Result<()> {
        if let Some(b) = self.buf.back() {
            if b.0 != rid {
                self.flush(out)?;
            }
        }
        // stabil einsortieren: hinter alle mit pos <= neue pos
        let mut i = self.buf.len();
        while i > 0 && self.buf[i - 1].1 > pos {
            i -= 1;
        }
        if i == self.buf.len() {
            self.buf.push_back((rid, pos, line));
        } else {
            self.buf.insert(i, (rid, pos, line));
        }
        let max = self.buf.back().map(|b| b.1).unwrap_or(pos).max(pos);
        while let Some(f) = self.buf.front() {
            if f.1 + SITE_WIN < max {
                let (_, _, l) = self.buf.pop_front().unwrap();
                out(l)?;
            } else {
                break;
            }
        }
        Ok(())
    }

    pub fn flush(&mut self, out: &mut impl FnMut(T) -> io::Result<()>) -> io::Result<()> {
        while let Some((_, _, l)) = self.buf.pop_front() {
            out(l)?;
        }
        Ok(())
    }
}

/// Normalisiert eine VCF-Zeile (Text). Gibt (rid, neue 0-basierte Position, neue Zeile,
/// Ergebnis) zurück.
pub fn norm_line<'a>(
    fa: &mut Fasta,
    line: &'a [u8],
) -> io::Result<(usize, i64, Cow<'a, [u8]>, Outcome)> {
    let mut f: Vec<&[u8]> = line.splitn(6, |&c| c == b'\t').collect();
    if f.len() < 6 {
        return Err(fehler(Code::V002, "too few columns"));
    }
    let chrom = std::str::from_utf8(f[0]).unwrap_or("");
    let rid = fa
        .id(chrom)
        .ok_or_else(|| fehler(Code::F001, format!("{chrom} missing in the reference")))?;
    let pos1: i64 = std::str::from_utf8(f[1])
        .ok()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| fehler(Code::V002, "POS not a number"))?;
    let mut pos = (pos1 - 1).max(0) as u64;
    let mut als: Vec<Vec<u8>> = vec![f[3].to_vec()];
    if f[4] != b"." {
        als.extend(f[4].split(|&c| c == b',').map(|a| a.to_vec()));
    }
    let res = realign(fa, rid, &mut pos, &mut als)?;
    if res != Outcome::Changed {
        return Ok((rid, pos1 - 1, Cow::Borrowed(line), res));
    }
    let p = (pos + 1).to_string();
    let alt: Vec<u8> = als[1..].join(&b","[..]);
    f[1] = p.as_bytes();
    f[3] = &als[0];
    f[4] = &alt;
    let out = f.join(&b"\t"[..]);
    Ok((rid, pos as i64, Cow::Owned(out), res))
}

/// Ohne Referenz nur Position und Chromosom bestimmen (bcftools `norm -m` ohne `-f`).
fn ohne_fasta_oder<'a>(
    fa: Option<&mut Fasta>,
    line: &'a [u8],
) -> io::Result<(usize, i64, Cow<'a, [u8]>, Outcome)> {
    if let Some(fa) = fa {
        return norm_line(fa, line);
    }
    let mut f = line.splitn(3, |&c| c == b'\t');
    let chrom = f.next().unwrap_or(b"");
    let pos1: i64 = f
        .next()
        .and_then(|p| std::str::from_utf8(p).ok())
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| fehler(Code::V002, "POS not a number"))?;
    // Nur Gleichheit zählt (Chromosomwechsel leert den Sortierpuffer).
    let mut rid = 0xcbf2_9ce4_8422_2325u64;
    for &c in chrom {
        rid = (rid ^ c as u64).wrapping_mul(0x100_0000_01b3);
    }
    Ok((
        rid as usize,
        pos1 - 1,
        Cow::Borrowed(line),
        Outcome::Unchanged,
    ))
}

/// Normalisiert alle Zeilen von `r` nach `w` auf `threads` Fäden. Ausgabe byte-gleich zum
/// Weg Zeile für Zeile (gleiche Sortierung, gleiche htslib-Formatierung).
pub fn run(
    r: &mut super::Reader,
    w: &mut super::Writer,
    fasta: Option<&std::path::Path>,
    split: bool,
    threads: usize,
) -> io::Result<Stats> {
    use super::{bcf, kanon, OutFmt};
    use std::collections::BTreeMap;
    use std::sync::mpsc::sync_channel;
    use std::sync::{Arc, Mutex};
    const BATCH: usize = 4096;
    /// Bytes je Arbeitspaket (ganze Zeilen).
    const BATCH_BYTES: usize = 1 << 20;
    let threads = threads.max(1);
    let snap = Arc::new(w.header.clone());
    let fmt = w.format();
    let durch = !matches!(fmt, OutFmt::B | OutFmt::U) && super::kanon::erlaubt();
    // Ergebnis je Zeile: (rid, pos, fertige Bytes oder None = seriell nachbearbeiten, Ergebnis)
    // (rid, pos, Start, Ende in den Paketbytes, seriell nachbearbeiten, Ergebnis,
    //  neue Eingabezeile, aufgeteilt)
    type Item = (usize, i64, usize, usize, bool, Outcome, bool, bool);
    type Res = (Vec<u8>, Vec<Item>);
    let mut st = Stats::default();
    std::thread::scope(|sc| -> io::Result<()> {
        let (job_tx, job_rx) = sync_channel::<(u64, Vec<u8>)>(threads * 2);
        let job_rx = Arc::new(Mutex::new(job_rx));
        let (res_tx, res_rx) = sync_channel::<(u64, io::Result<Res>)>(threads * 2);
        for _ in 0..threads {
            let job_rx = Arc::clone(&job_rx);
            let res_tx = res_tx.clone();
            let snap = Arc::clone(&snap);
            sc.spawn(move || {
                let mut fa = match fasta.map(Fasta::open).transpose() {
                    Ok(f) => f,
                    Err(e) => {
                        let _ = res_tx.send((0, Err(e)));
                        return;
                    }
                };
                let mut teile: Vec<Vec<u8>> = Vec::new();
                let mut h = (*snap).clone();
                let mut rec = Vec::new();
                let mut pruefer = kanon::Pruefer::default();
                loop {
                    let job = { job_rx.lock().unwrap().recv() };
                    let Ok((seq, lines)) = job else { return };
                    // Alles eines Pakets in einem Puffer: Speicher wird im selben Faden
                    // angelegt und freigegeben (glibc-free über Fäden kostete ~10 %).
                    let mut items = Vec::with_capacity(BATCH);
                    let mut data = Vec::with_capacity(lines.len() + lines.len() / 4);
                    let mut res = Ok(());
                    let mut anf = 0usize;
                    let zeilen = memchr::memchr_iter(b'\n', &lines)
                        .chain(std::iter::once(lines.len()))
                        .map(|e| {
                            let l = &lines[anf.min(e)..e];
                            anf = e + 1;
                            l
                        });
                    'zeilen: for l in zeilen {
                        let l = l.strip_suffix(b"\r").unwrap_or(l);
                        if l.is_empty() {
                            continue;
                        }
                        teile.clear();
                        let geteilt = if split {
                            match super::split::split_line(&snap, l, &mut teile) {
                                Ok(g) => g,
                                Err(e) => {
                                    res = Err(e);
                                    break;
                                }
                            }
                        } else {
                            false
                        };
                        let einzeln = [l];
                        let mut geteilte: Vec<&[u8]> = Vec::new();
                        let liste: &[&[u8]] = if geteilt {
                            geteilte.extend(teile.iter().map(|t| t.as_slice()));
                            &geteilte
                        } else {
                            &einzeln
                        };
                        for (ti, &t) in liste.iter().enumerate() {
                            let (rid, pos, nl, oc) = match ohne_fasta_oder(fa.as_mut(), t) {
                                Ok(x) => x,
                                Err(e) => {
                                    res = Err(e);
                                    break 'zeilen;
                                }
                            };
                            let start = data.len();
                            // Schon in htslib-Form: unverändert durchreichen.
                            if durch && pruefer.kanonisch(&snap, &nl) {
                                data.extend_from_slice(&nl);
                                data.push(b'\n');
                                items.push((
                                    rid,
                                    pos,
                                    start,
                                    data.len(),
                                    false,
                                    oc,
                                    ti == 0,
                                    geteilt,
                                ));
                                continue;
                            }
                            let (nd, nc) = (h.dict.len(), h.contigs.len());
                            let serial = match bcf::encode(&mut h, &nl, &mut rec) {
                                Err(e) => {
                                    res = Err(e);
                                    break 'zeilen;
                                }
                                Ok(()) if h.dict.len() != nd || h.contigs.len() != nc => {
                                    h = (*snap).clone();
                                    data.extend_from_slice(&nl);
                                    true
                                }
                                Ok(()) => {
                                    match fmt {
                                        OutFmt::B | OutFmt::U => data.extend_from_slice(&rec),
                                        _ => {
                                            let ls =
                                                u32::from_le_bytes(rec[0..4].try_into().unwrap())
                                                    as usize;
                                            if let Err(e) = bcf::decode(
                                                &h,
                                                &rec[8..8 + ls],
                                                &rec[8 + ls..],
                                                &mut data,
                                            ) {
                                                res = Err(e);
                                                break 'zeilen;
                                            }
                                            data.push(b'\n');
                                        }
                                    }
                                    false
                                }
                            };
                            items.push((rid, pos, start, data.len(), serial, oc, ti == 0, geteilt));
                        }
                    }
                    if res_tx.send((seq, res.map(|_| (data, items)))).is_err() {
                        return;
                    }
                }
            });
        }
        drop(res_tx);
        // Nur die Arbeitsfäden halten den Empfänger: bricht der Schreibfaden mit Fehler ab,
        // enden sie, und das Senden unten schlägt fehl statt ewig zu warten.
        drop(job_rx);
        let stats = &mut st;
        let writer = sc.spawn(move || -> io::Result<()> {
            let mut pending = BTreeMap::new();
            let mut next = 0u64;
            // Im Sortierpuffer nur Verweise auf die Paketbytes (kein Kopieren je Zeile).
            let mut sb: SortBuf<(Arc<Vec<u8>>, usize, usize, bool)> = SortBuf::new();
            let mut emit =
                |(d, a, b, serial): (Arc<Vec<u8>>, usize, usize, bool)| -> io::Result<()> {
                    if serial {
                        w.write_line_htslib(&d[a..b])
                    } else {
                        w.write_raw(&d[a..b])
                    }
                };
            while let Ok((seq, r)) = res_rx.recv() {
                pending.insert(seq, r);
                while let Some(r) = pending.remove(&next) {
                    let (data, items) = r?;
                    let data = Arc::new(data);
                    for (rid, pos, a, b, serial, oc, neu, geteilt) in items {
                        if neu {
                            stats.total += 1;
                            if geteilt {
                                stats.split += 1;
                            }
                        }
                        if oc == Outcome::Changed {
                            stats.realigned += 1;
                        }
                        sb.push(rid, pos, (Arc::clone(&data), a, b, serial), &mut emit)?;
                    }
                    next += 1;
                }
            }
            sb.flush(&mut emit)
        });
        let mut seq = 0u64;
        let mut read_err = None;
        loop {
            let mut batch = Vec::with_capacity(BATCH_BYTES + (1 << 16));
            match r.read_text_chunk(&mut batch, BATCH_BYTES) {
                Ok(true) => {
                    if job_tx.send((seq, batch)).is_err() {
                        break;
                    }
                    seq += 1;
                }
                Ok(false) => break,
                Err(e) => {
                    read_err = Some(e);
                    break;
                }
            }
        }
        drop(job_tx);
        let wr = writer
            .join()
            .map_err(|_| io::Error::other("writer thread crashed"))?;
        if let Some(e) = read_err {
            return Err(e);
        }
        wr
    })?;
    Ok(st)
}
