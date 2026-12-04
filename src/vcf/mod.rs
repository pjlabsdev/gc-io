//! VCF und BCF lesen und schreiben.
//!
//! - [`Reader`]: liest VCF, VCF.gz (BGZF, mehrfädig) und BCF gleich; jeder Datensatz
//!   kommt als VCF-Textzeile (BCF wird dabei wie `bcftools view` formatiert).
//! - [`Writer`]: schreibt VCF, VCF.gz oder BCF; BCF-Datensätze sind byte-gleich zu
//!   `bcftools view -Ob` (entpackt).
//! - Index: VCF.gz → TBI/CSI ([`crate::index::tabix`]), BCF → CSI ([`index_bcf`]).

pub mod bcf;
pub mod header;
pub mod kanon;
pub mod norm;
pub mod split;

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::Path;

use crate::bgzf;
use crate::fehler::{fehler, Code};
use crate::index::{Format as IdxFormat, Index};
pub use header::Header;

enum Src {
    Plain(Box<dyn BufRead + Send>),
    Bgzf(bgzf::MtReader),
}

impl Src {
    fn read_until(&mut self, d: u8, out: &mut Vec<u8>) -> io::Result<usize> {
        match self {
            Src::Plain(r) => r.read_until(d, out).inspect(|&n| {
                if n > 0 && out.last() == Some(&d) {
                    out.pop();
                }
            }),
            Src::Bgzf(r) => r.read_until_into(d, out),
        }
    }
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        match self {
            Src::Plain(r) => r.fill_buf(),
            Src::Bgzf(r) => r.fill_buf(),
        }
    }
    fn consume(&mut self, n: usize) {
        match self {
            Src::Plain(r) => r.consume(n),
            Src::Bgzf(r) => r.consume(n),
        }
    }
    fn read_exact(&mut self, out: &mut [u8]) -> io::Result<()> {
        match self {
            Src::Plain(r) => r.read_exact(out),
            Src::Bgzf(r) => r.read_exact(out),
        }
    }
    /// Liest genau `out.len()` Byte; `Ok(false)` bei sauberem Ende vor dem ersten Byte.
    fn read_exact_or_eof(&mut self, out: &mut [u8]) -> io::Result<bool> {
        let mut got = 0;
        while got < out.len() {
            let n = match self {
                Src::Plain(r) => r.read(&mut out[got..])?,
                Src::Bgzf(r) => r.read(&mut out[got..])?,
            };
            if n == 0 {
                if got == 0 {
                    return Ok(false);
                }
                return Err(fehler(Code::C001, "Datensatz abgeschnitten"));
            }
            got += n;
        }
        Ok(true)
    }
    fn virtual_position(&self) -> u64 {
        match self {
            Src::Plain(_) => 0,
            Src::Bgzf(r) => r.virtual_position(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Vcf,
    Bcf,
}

/// Liest VCF, VCF.gz oder BCF; Datensätze als VCF-Textzeilen.
pub struct Reader {
    src: Src,
    pub header: Header,
    pub kind: Kind,
    pub compressed: bool,
    buf: Vec<u8>,
    rec: Vec<u8>,
    pending: Option<Vec<u8>>,
    /// Virtueller Offset nach dem Kopf (für den Index).
    pub header_end: u64,
}

impl Reader {
    /// Öffnet eine Datei; `threads` Fäden zum Entpacken (0 = alle Kerne).
    pub fn open(path: impl AsRef<Path>, threads: usize) -> io::Result<Reader> {
        let f = File::open(path)?;
        Self::new(BufReader::with_capacity(1 << 20, f), threads)
    }

    pub fn new<R: Read + Send + 'static>(inner: R, threads: usize) -> io::Result<Reader> {
        let mut br = BufReader::with_capacity(1 << 20, inner);
        let head = br.fill_buf()?;
        let compressed = head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b;
        let mut src = if compressed {
            Src::Bgzf(bgzf::MtReader::new(br, threads))
        } else {
            Src::Plain(Box::new(br))
        };
        let mut magic = [0u8; 5];
        // Erste 5 Byte prüfen: "BCF\2\2" oder Text.
        let mut first = Vec::new();
        let (kind, header) = if src.read_exact_or_eof(&mut magic)? && &magic[..3] == b"BCF" {
            if magic[3] != 2 {
                return Err(fehler(
                    Code::C001,
                    format!("BCF-Version {}.{} nicht unterstützt", magic[3], magic[4]),
                ));
            }
            let mut l = [0u8; 4];
            src.read_exact(&mut l)?;
            let l = u32::from_le_bytes(l) as usize;
            let mut text = vec![0u8; l];
            src.read_exact(&mut text)?;
            let t = String::from_utf8_lossy(&text);
            (Kind::Bcf, Header::parse(t.trim_end_matches('\0'))?)
        } else {
            first.extend_from_slice(&magic);
            let mut text = String::new();
            let mut line = Vec::new();
            // Rest der ersten Zeile
            if !first.contains(&b'\n') {
                src.read_until(b'\n', &mut line)?;
                first.extend_from_slice(&line);
            } else {
                // sehr kurze erste Zeile: nicht für VCF
            }
            let mut cur = first;
            loop {
                if cur.last() == Some(&b'\r') {
                    cur.pop();
                }
                if cur.starts_with(b"#") {
                    text.push_str(&String::from_utf8_lossy(&cur));
                    text.push('\n');
                    if cur.starts_with(b"#CHROM") {
                        break;
                    }
                } else {
                    return Err(fehler(Code::V001, "Datenzeile vor #CHROM"));
                }
                cur = Vec::new();
                if src.read_until(b'\n', &mut cur)? == 0 {
                    return Err(fehler(Code::V001, "Datei endet vor #CHROM"));
                }
            }
            (Kind::Vcf, Header::parse(&text)?)
        };
        let header_end = src.virtual_position();
        Ok(Reader {
            src,
            header,
            kind,
            compressed,
            buf: Vec::with_capacity(1 << 16),
            rec: Vec::new(),
            pending: None,
            header_end,
        })
    }

    pub fn virtual_position(&self) -> u64 {
        self.src.virtual_position()
    }

    /// Hängt ganze Datenzeilen, jede mit `\n` abgeschlossen, an `out`, bis mindestens `min`
    /// Bytes angehängt sind oder die Datei endet. Bei VCF-Text werden die Bytes ungeprüft
    /// in großen Stücken übernommen (Zeilen können `\r` am Ende haben, leere Zeilen
    /// vorkommen). `false`, wenn nichts mehr kam.
    pub fn read_text_chunk(&mut self, out: &mut Vec<u8>, min: usize) -> io::Result<bool> {
        let start = out.len();
        if let Some(p) = self.pending.take() {
            out.extend_from_slice(&p);
            out.push(b'\n');
        }
        match self.kind {
            Kind::Vcf => {
                while out.len() - start < min {
                    let b = self.src.fill_buf()?;
                    if b.is_empty() {
                        break;
                    }
                    let n = b.len();
                    out.extend_from_slice(b);
                    self.src.consume(n);
                }
                if out.len() > start && out.last() != Some(&b'\n') {
                    self.src.read_until(b'\n', out)?;
                    out.push(b'\n');
                }
            }
            Kind::Bcf => {
                let mut l = Vec::new();
                while out.len() - start < min && self.read_line(&mut l)? {
                    out.extend_from_slice(&l);
                    out.push(b'\n');
                }
            }
        }
        Ok(out.len() > start)
    }

    /// Nächster Datensatz als VCF-Zeile (ohne Zeilenende). `false` am Ende.
    pub fn read_line(&mut self, out: &mut Vec<u8>) -> io::Result<bool> {
        out.clear();
        if let Some(p) = self.pending.take() {
            *out = p;
            return Ok(true);
        }
        match self.kind {
            Kind::Vcf => loop {
                out.clear();
                if self.src.read_until(b'\n', out)? == 0 {
                    return Ok(false);
                }
                if out.last() == Some(&b'\r') {
                    out.pop();
                }
                if !out.is_empty() {
                    return Ok(true);
                }
            },
            Kind::Bcf => {
                if !self.read_bcf_raw()? {
                    return Ok(false);
                }
                let (s, i) = self.split_raw();
                bcf::decode(&self.header, s, i, out)?;
                Ok(true)
            }
        }
    }

    fn split_raw(&self) -> (&[u8], &[u8]) {
        let ls = u32::from_le_bytes(self.rec[0..4].try_into().unwrap()) as usize;
        (&self.rec[8..8 + ls], &self.rec[8 + ls..])
    }

    /// Liest den nächsten BCF-Datensatz roh (mit Längenfeldern) in den Puffer.
    fn read_bcf_raw(&mut self) -> io::Result<bool> {
        let mut l = [0u8; 8];
        if !self.src.read_exact_or_eof(&mut l)? {
            return Ok(false);
        }
        let ls = u32::from_le_bytes(l[0..4].try_into().unwrap()) as usize;
        let li = u32::from_le_bytes(l[4..8].try_into().unwrap()) as usize;
        if ls < 24 || ls + li > 1 << 30 {
            return Err(fehler(
                Code::C001,
                format!("Datensatzlänge {ls}+{li} ungültig"),
            ));
        }
        self.rec.clear();
        self.rec.extend_from_slice(&l);
        self.rec.resize(8 + ls + li, 0);
        self.src.read_exact(&mut self.rec[8..])?;
        Ok(true)
    }

    /// Nächster Datensatz als BCF (mit Längenfeldern). VCF wird dabei kodiert.
    pub fn read_bcf(&mut self, out: &mut Vec<u8>) -> io::Result<bool> {
        match self.kind {
            Kind::Bcf => {
                if !self.read_bcf_raw()? {
                    return Ok(false);
                }
                out.clear();
                out.extend_from_slice(&self.rec);
                Ok(true)
            }
            Kind::Vcf => {
                let mut line = std::mem::take(&mut self.buf);
                let ok = self.read_line(&mut line)?;
                if ok {
                    bcf::encode(&mut self.header, &line, out)?;
                }
                self.buf = line;
                Ok(ok)
            }
        }
    }

    /// Kontig, 0-basierter Start und Länge auf der Referenz des zuletzt per
    /// [`Reader::read_bcf`] gelesenen BCF-Datensatzes.
    pub fn bcf_locus(rec: &[u8]) -> (i32, i64, i64) {
        let s = &rec[8..];
        let tid = i32::from_le_bytes(s[0..4].try_into().unwrap());
        let pos = i32::from_le_bytes(s[4..8].try_into().unwrap()) as i64;
        let rlen = i32::from_le_bytes(s[8..12].try_into().unwrap()) as i64;
        (tid, pos, rlen)
    }
}

/// Ausgabeformat wie `bcftools view -O`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutFmt {
    /// VCF Text
    V,
    /// VCF BGZF
    Z,
    /// BCF BGZF
    B,
    /// BCF BGZF Stufe 0 (wie htslib "unkomprimiert")
    U,
}

enum Sink {
    Plain(Box<dyn Write + Send>),
    Bgzf(bgzf::MtWriter<Box<dyn Write + Send>>),
}

impl Write for Sink {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        match self {
            Sink::Plain(w) => w.write(b),
            Sink::Bgzf(w) => w.write(b),
        }
    }
    fn flush(&mut self) -> io::Result<()> {
        match self {
            Sink::Plain(w) => w.flush(),
            Sink::Bgzf(w) => w.flush(),
        }
    }
}

/// Schreibt VCF/VCF.gz/BCF.
pub struct Writer {
    sink: Option<Sink>,
    pub header: Header,
    fmt: OutFmt,
    buf: Vec<u8>,
}

impl Writer {
    pub fn new(
        inner: Box<dyn Write + Send>,
        header: Header,
        fmt: OutFmt,
        threads: usize,
        level: u32,
    ) -> io::Result<Writer> {
        let sink = match fmt {
            OutFmt::V => Sink::Plain(inner),
            OutFmt::U => Sink::Bgzf(bgzf::MtWriter::new(inner, threads.max(1), 0)),
            _ => Sink::Bgzf(bgzf::MtWriter::new(inner, threads.max(1), level)),
        };
        let mut w = Writer {
            sink: Some(sink),
            header,
            fmt,
            buf: Vec::new(),
        };
        w.write_header()?;
        Ok(w)
    }

    /// Wie [`Writer::new`], aber ohne Kopf (nur für VCF-Text sinnvoll, `view -H`).
    pub fn new_headless(
        inner: Box<dyn Write + Send>,
        header: Header,
        fmt: OutFmt,
        threads: usize,
        level: u32,
    ) -> io::Result<Writer> {
        let sink = match fmt {
            OutFmt::V => Sink::Plain(inner),
            OutFmt::U => Sink::Bgzf(bgzf::MtWriter::new(inner, threads.max(1), 0)),
            _ => Sink::Bgzf(bgzf::MtWriter::new(inner, threads.max(1), level)),
        };
        Ok(Writer {
            sink: Some(sink),
            header,
            fmt,
            buf: Vec::new(),
        })
    }

    pub fn create(
        path: impl AsRef<Path>,
        header: Header,
        fmt: OutFmt,
        threads: usize,
    ) -> io::Result<Writer> {
        let f = io::BufWriter::with_capacity(1 << 20, File::create(path)?);
        Self::new(Box::new(f), header, fmt, threads, bgzf::DEFAULT_LEVEL)
    }

    fn sink(&mut self) -> &mut Sink {
        self.sink.as_mut().unwrap()
    }

    fn write_header(&mut self) -> io::Result<()> {
        match self.fmt {
            OutFmt::V | OutFmt::Z => {
                let t = self.header.to_vcf_text();
                self.sink().write_all(t.as_bytes())
            }
            OutFmt::B | OutFmt::U => {
                let mut t = self.header.to_bcf_text().into_bytes();
                t.push(0);
                let mut h = Vec::with_capacity(t.len() + 9);
                h.extend_from_slice(b"BCF\x02\x02");
                h.extend_from_slice(&(t.len() as u32).to_le_bytes());
                h.extend_from_slice(&t);
                self.sink().write_all(&h)?;
                // htslib schließt nach dem Kopf den Block ab (bgzf_flush).
                if let Sink::Bgzf(w) = self.sink() {
                    w.flush_block()?;
                }
                Ok(())
            }
        }
    }

    /// Schreibt eine VCF-Zeile (ohne Zeilenende).
    pub fn write_line(&mut self, line: &[u8]) -> io::Result<()> {
        match self.fmt {
            OutFmt::V | OutFmt::Z => {
                let s = self.sink();
                s.write_all(line)?;
                s.write_all(b"\n")
            }
            OutFmt::B | OutFmt::U => {
                let mut b = std::mem::take(&mut self.buf);
                bcf::encode(&mut self.header, line, &mut b)?;
                self.sink().write_all(&b)?;
                self.buf = b;
                Ok(())
            }
        }
    }

    /// Schreibt eine VCF-Zeile so, wie htslib sie formatiert (über BCF kodiert und
    /// zurückgewandelt); so wird die Ausgabe byte-gleich zu bcftools-Befehlen.
    pub fn write_line_htslib(&mut self, line: &[u8]) -> io::Result<()> {
        let mut b = std::mem::take(&mut self.buf);
        bcf::encode(&mut self.header, line, &mut b)?;
        let r = self.write_bcf(&b);
        self.buf = b;
        r
    }

    /// Schreibt fertige Bytes (VCF-Zeilen mit Zeilenende oder BCF-Datensätze) direkt.
    pub fn write_raw(&mut self, b: &[u8]) -> io::Result<()> {
        self.sink().write_all(b)
    }

    pub fn format(&self) -> OutFmt {
        self.fmt
    }

    /// Schreibt einen BCF-Datensatz (mit Längenfeldern) aus demselben Kopf.
    pub fn write_bcf(&mut self, rec: &[u8]) -> io::Result<()> {
        match self.fmt {
            OutFmt::B | OutFmt::U => self.sink().write_all(rec),
            OutFmt::V | OutFmt::Z => {
                let ls = u32::from_le_bytes(rec[0..4].try_into().unwrap()) as usize;
                let mut b = Vec::new();
                bcf::decode(&self.header, &rec[8..8 + ls], &rec[8 + ls..], &mut b)?;
                b.push(b'\n');
                self.sink().write_all(&b)
            }
        }
    }

    pub fn finish(mut self) -> io::Result<()> {
        match self.sink.take().unwrap() {
            Sink::Plain(mut w) => w.flush(),
            Sink::Bgzf(w) => w.finish()?.flush(),
        }
    }
}

impl Drop for Writer {
    fn drop(&mut self) {
        if let Some(s) = self.sink.take() {
            match s {
                Sink::Plain(mut w) => {
                    let _ = w.flush();
                }
                Sink::Bgzf(w) => {
                    let _ = w.finish().and_then(|mut x| x.flush());
                }
            }
        }
    }
}

/// Wandelt VCF-Zeilen in BCF um und kodiert dabei auf `threads` Fäden.
/// Ergebnis byte-gleich zum Weg über [`Writer::write_line`]: Braucht ein Paket eine
/// fehlende Kopfzeile, wird es der Reihe nach mit dem Kopf des Schreibers neu kodiert.
pub fn vcf_to_bcf(r: &mut Reader, w: &mut Writer, threads: usize) -> io::Result<()> {
    use std::collections::BTreeMap;
    use std::sync::mpsc::sync_channel;
    use std::sync::{Arc, Mutex};
    const BATCH_BYTES: usize = 4 << 20;
    let threads = threads.max(1);
    let snapshot = Arc::new(w.header.clone());
    std::thread::scope(|sc| -> io::Result<()> {
        let (job_tx, job_rx) = sync_channel::<(u64, Vec<u8>)>(threads * 2);
        let job_rx = Arc::new(Mutex::new(job_rx));
        let (res_tx, res_rx) =
            sync_channel::<(u64, Vec<u8>, io::Result<Option<Vec<u8>>>)>(threads * 2);
        for _ in 0..threads {
            let job_rx = Arc::clone(&job_rx);
            let res_tx = res_tx.clone();
            let snap = Arc::clone(&snapshot);
            sc.spawn(move || {
                let mut h = (*snap).clone();
                let mut rec = Vec::new();
                loop {
                    let job = { job_rx.lock().unwrap().recv() };
                    let Ok((seq, lines)) = job else { return };
                    let (nd, nc) = (h.dict.len(), h.contigs.len());
                    let mut out = Vec::with_capacity(lines.len());
                    let mut res = Ok(Some(()));
                    for l in lines.split(|&c| c == b'\n') {
                        if l.is_empty() {
                            continue;
                        }
                        if let Err(e) = bcf::encode(&mut h, l, &mut rec) {
                            res = Err(e);
                            break;
                        }
                        if h.dict.len() != nd || h.contigs.len() != nc {
                            res = Ok(None);
                            break;
                        }
                        out.extend_from_slice(&rec);
                    }
                    if !matches!(res, Ok(Some(()))) {
                        h = (*snap).clone();
                    }
                    let r = res.map(|o| o.map(|_| out));
                    if res_tx.send((seq, lines, r)).is_err() {
                        return;
                    }
                }
            });
        }
        drop(res_tx);
        let writer = sc.spawn(move || -> io::Result<()> {
            let mut pending = BTreeMap::new();
            let mut next = 0u64;
            while let Ok((seq, lines, r)) = res_rx.recv() {
                pending.insert(seq, (lines, r));
                while let Some((lines, r)) = pending.remove(&next) {
                    match r? {
                        Some(bytes) => w.sink().write_all(&bytes)?,
                        None => {
                            for l in lines.split(|&c| c == b'\n') {
                                if !l.is_empty() {
                                    w.write_line(l)?;
                                }
                            }
                        }
                    }
                    next += 1;
                }
            }
            Ok(())
        });
        let mut seq = 0u64;
        let mut batch = Vec::with_capacity(BATCH_BYTES + (1 << 16));
        let mut line = Vec::new();
        let mut read_err = None;
        loop {
            match r.read_line(&mut line) {
                Ok(true) => {
                    batch.extend_from_slice(&line);
                    batch.push(b'\n');
                    if batch.len() >= BATCH_BYTES {
                        let b = std::mem::replace(
                            &mut batch,
                            Vec::with_capacity(BATCH_BYTES + (1 << 16)),
                        );
                        if job_tx.send((seq, b)).is_err() {
                            break;
                        }
                        seq += 1;
                    }
                }
                Ok(false) => break,
                Err(e) => {
                    read_err = Some(e);
                    break;
                }
            }
        }
        if read_err.is_none() && !batch.is_empty() {
            let _ = job_tx.send((seq, batch));
        }
        drop(job_tx);
        let wr = writer
            .join()
            .map_err(|_| io::Error::other("Schreibfaden abgestürzt"))?;
        if let Some(e) = read_err {
            return Err(e);
        }
        wr
    })
}

/// Wandelt BCF-Datensätze in VCF-Text um und dekodiert dabei auf `threads` Fäden.
/// Ausgabe byte-gleich zu [`Writer::write_bcf`] in Reihenfolge.
pub fn bcf_to_vcf(r: &mut Reader, w: &mut Writer, threads: usize) -> io::Result<()> {
    use std::collections::BTreeMap;
    use std::sync::mpsc::sync_channel;
    use std::sync::{Arc, Mutex};
    const BATCH_BYTES: usize = 2 << 20;
    let threads = threads.max(1);
    let hdr = Arc::new(r.header.clone());
    std::thread::scope(|sc| -> io::Result<()> {
        let (job_tx, job_rx) = sync_channel::<(u64, Vec<u8>)>(threads * 2);
        let job_rx = Arc::new(Mutex::new(job_rx));
        let (res_tx, res_rx) = sync_channel::<(u64, io::Result<Vec<u8>>)>(threads * 2);
        for _ in 0..threads {
            let job_rx = Arc::clone(&job_rx);
            let res_tx = res_tx.clone();
            let h = Arc::clone(&hdr);
            sc.spawn(move || loop {
                let job = { job_rx.lock().unwrap().recv() };
                let Ok((seq, recs)) = job else { return };
                let mut out = Vec::with_capacity(recs.len() * 3);
                let mut p = 0;
                let mut res = Ok(());
                while p + 8 <= recs.len() {
                    let ls = u32::from_le_bytes(recs[p..p + 4].try_into().unwrap()) as usize;
                    let li = u32::from_le_bytes(recs[p + 4..p + 8].try_into().unwrap()) as usize;
                    let sh = &recs[p + 8..p + 8 + ls];
                    let ind = &recs[p + 8 + ls..p + 8 + ls + li];
                    if let Err(e) = bcf::decode(&h, sh, ind, &mut out) {
                        res = Err(e);
                        break;
                    }
                    out.push(b'\n');
                    p += 8 + ls + li;
                }
                if res_tx.send((seq, res.map(|_| out))).is_err() {
                    return;
                }
            });
        }
        drop(res_tx);
        let writer = sc.spawn(move || -> io::Result<()> {
            let mut pending = BTreeMap::new();
            let mut next = 0u64;
            while let Ok((seq, r)) = res_rx.recv() {
                pending.insert(seq, r);
                while let Some(r) = pending.remove(&next) {
                    w.sink().write_all(&r?)?;
                    next += 1;
                }
            }
            Ok(())
        });
        let mut seq = 0u64;
        let mut batch = Vec::with_capacity(BATCH_BYTES + (1 << 16));
        let mut rec = Vec::new();
        let mut read_err = None;
        loop {
            match r.read_bcf(&mut rec) {
                Ok(true) => {
                    batch.extend_from_slice(&rec);
                    if batch.len() >= BATCH_BYTES {
                        let b = std::mem::replace(
                            &mut batch,
                            Vec::with_capacity(BATCH_BYTES + (1 << 16)),
                        );
                        if job_tx.send((seq, b)).is_err() {
                            break;
                        }
                        seq += 1;
                    }
                }
                Ok(false) => break,
                Err(e) => {
                    read_err = Some(e);
                    break;
                }
            }
        }
        if read_err.is_none() && !batch.is_empty() {
            let _ = job_tx.send((seq, batch));
        }
        drop(job_tx);
        let wr = writer
            .join()
            .map_err(|_| io::Error::other("Schreibfaden abgestürzt"))?;
        if let Some(e) = read_err {
            return Err(e);
        }
        wr
    })
}

/// Indizierte BCF-Datei: Bereiche abfragen (CSI).
pub struct IndexedBcf {
    rd: bgzf::Reader<BufReader<File>>,
    pub header: Header,
    pub index: Index,
    rec: Vec<u8>,
}

impl IndexedBcf {
    pub fn open(path: impl AsRef<Path>) -> io::Result<IndexedBcf> {
        let p = path.as_ref();
        let ip = format!("{}.csi", p.display());
        let index = Index::read(
            File::open(&ip).map_err(|_| fehler(Code::I001, format!("kein Index {ip}")))?,
        )?;
        let header = Reader::open(p, 1)?.header;
        let rd = bgzf::Reader::new(BufReader::with_capacity(1 << 16, File::open(p)?));
        Ok(IndexedBcf {
            rd,
            header,
            index,
            rec: Vec::new(),
        })
    }

    /// Ruft `f` mit jedem BCF-Datensatz (mit Längenfeldern) auf, der [beg, end) überlappt.
    pub fn query(
        &mut self,
        name: &str,
        beg: i64,
        end: i64,
        mut f: impl FnMut(&Header, &[u8]) -> io::Result<()>,
    ) -> io::Result<()> {
        let Some(tid) = self.header.contig_id(name) else {
            return Ok(());
        };
        for c in self.index.query(tid, beg, end) {
            self.rd.seek_virtual(c.beg)?;
            while self.rd.virtual_position() < c.end {
                let mut l = [0u8; 8];
                if self.rd.read(&mut l[..1])? == 0 {
                    break;
                }
                self.rd.read_exact(&mut l[1..])?;
                let ls = u32::from_le_bytes(l[0..4].try_into().unwrap()) as usize;
                let li = u32::from_le_bytes(l[4..8].try_into().unwrap()) as usize;
                if ls < 24 || ls + li > 1 << 30 {
                    return Err(fehler(Code::C001, "Datensatzlänge ungültig"));
                }
                self.rec.clear();
                self.rec.extend_from_slice(&l);
                self.rec.resize(8 + ls + li, 0);
                self.rd.read_exact(&mut self.rec[8..])?;
                let (t, pos, rlen) = Reader::bcf_locus(&self.rec);
                if t as usize != tid || pos >= end {
                    break;
                }
                if pos + rlen.max(1) > beg {
                    f(&self.header, &self.rec)?;
                }
            }
        }
        Ok(())
    }
}

/// Ebenenzahl für einen CSI-Index aus der längsten Referenz (wie bcftools index).
pub fn csi_levels(min_shift: u32, max_len: u64) -> u32 {
    let max_len = max_len + 256;
    let mut n = 0;
    let mut s = 1u64 << min_shift;
    while max_len > s {
        n += 1;
        s <<= 3;
    }
    n
}

/// Baut den CSI-Index einer BCF-Datei wie `bcftools index` (min_shift 14).
pub fn index_bcf(path: impl AsRef<Path>, threads: usize) -> io::Result<Index> {
    let mut r = Reader::open(path, threads)?;
    if r.kind != Kind::Bcf || !r.compressed {
        return Err(fehler(Code::I001, "kein BGZF-gepacktes BCF"));
    }
    let min_shift = 14;
    let max_len = r.header.contig_len.iter().copied().max().unwrap_or(0);
    let max_len = if max_len == 0 { 1u64 << 31 } else { max_len };
    let n_lvls = csi_levels(min_shift, max_len);
    let mut idx = Index::new(
        IdxFormat::Csi,
        r.header.contigs.len(),
        r.header_end,
        min_shift,
        n_lvls,
    );
    let mut rec = Vec::new();
    while r.read_bcf(&mut rec)? {
        let (tid, pos, rlen) = Reader::bcf_locus(&rec);
        idx.push(tid, pos, pos + rlen, r.virtual_position(), true)?;
    }
    idx.finish(r.virtual_position());
    Ok(idx)
}

#[cfg(test)]
mod tests {
    use super::*;

    const VCF: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"a\">\n##INFO=<ID=DB,Number=0,Type=Flag,Description=\"f\">\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n##FILTER=<ID=q10,Description=\"low\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"ad\">\n##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"gl\">\n##FORMAT=<ID=FT,Number=1,Type=String,Description=\"ft\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\nchr1\t10\t.\tA\tG\t.\t.\t.\tGT\t0|1\t1/1\nchr1\t20\trs1;rs2\tAC\tA,ACC\t30.5\tPASS\tDP=300;AF=0.5,0.125;DB\tGT:AD:GL:FT\t0/1:3,4,5:-1.5,0.1,0.333333,1e-08,2,3:PASS\t./.:.:.:q10\nchr1\t30\t.\tT\t<DEL>\t1000\tq10\tEND=100;DP=-5\tGT:AD\t1:.\t0|1|2:1,2\n";

    /// Erwarteter erster BCF-Datensatz aus bcftools 1.19 (`view -Ou`, entpackt).
    const BCF0: &str = "1e000000 07000000 00000000 09000000 01000000 0100807f 00000200 02000001 07 1741 1747 00 1106 21 0205 0404";

    #[test]
    fn vcf_bcf_rundreise() {
        let mut r = Reader::new(std::io::Cursor::new(VCF.as_bytes().to_vec()), 1).unwrap();
        let mut line = Vec::new();
        let mut lines = Vec::new();
        while r.read_line(&mut line).unwrap() {
            lines.push(line.clone());
        }
        assert_eq!(lines.len(), 3);
        let mut h = r.header.clone();
        let mut rec = Vec::new();
        for (i, l) in lines.iter().enumerate() {
            bcf::encode(&mut h, l, &mut rec).unwrap();
            if i == 0 {
                let want: String = BCF0.split_whitespace().collect();
                let got: String = rec.iter().map(|b| format!("{b:02x}")).collect();
                assert_eq!(got, want, "Zeile {i}");
            }
            let ls = u32::from_le_bytes(rec[0..4].try_into().unwrap()) as usize;
            let mut back = Vec::new();
            bcf::decode(&h, &rec[8..8 + ls], &rec[8 + ls..], &mut back).unwrap();
            assert_eq!(String::from_utf8_lossy(&back), String::from_utf8_lossy(l));
        }
    }
}
