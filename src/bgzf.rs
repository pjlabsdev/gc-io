//! BGZF lesen und schreiben (SAM/BAM-Spezifikation, Abschnitt 4.1).
//!
//! - [`Reader`]: ein Faden, mit virtuellen Offsets und Springen (`seek_virtual`).
//! - [`MtReader`]: Entpacken auf mehreren Fäden, gestreamt, mit virtuellen Offsets.
//! - [`Writer`] / [`MtWriter`]: Blöcke wie htslib (65280 Byte Nutzdaten), am Ende die
//!   28-Byte-Endmarke.
//!
//! Virtuelle Offsets folgen htslib `bgzf_tell`: Ist ein Block ganz gelesen, zeigt der
//! Offset auf den Anfang des nächsten Blocks (`next << 16`), nicht auf `(block, len)`.
//! Nur so werden Tabix- und CSI-Indizes datensatzgleich zu htslib.

use std::collections::BTreeMap;
use std::io::{self, BufRead, Read, Seek, SeekFrom, Write};
use std::sync::mpsc::{sync_channel, Receiver, SyncSender};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

use flate2::{Compress, Compression, Decompress, FlushCompress, FlushDecompress, Status};

use crate::fehler::{fehler, Code};

/// Größte Blocklänge (gepackt und entpackt).
pub const MAX_BLOCK: usize = 1 << 16;
/// Nutzdaten je Block beim Schreiben, wie htslib `BGZF_BLOCK_SIZE` (0xff00).
pub const BLOCK_DATA: usize = 0xff00;
/// Endmarke: leerer BGZF-Block.
pub const EOF_MARKER: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];
/// Standard-Kompressionsstufe (htslib bgzip: -1 = 6).
pub const DEFAULT_LEVEL: u32 = 6;

/// Liest einen rohen Block (Kopf bis ISIZE) nach `buf`. `Ok(false)` am sauberen Dateiende.
pub fn read_raw_block<R: Read>(r: &mut R, buf: &mut Vec<u8>) -> io::Result<bool> {
    buf.clear();
    buf.resize(12, 0);
    let mut got = 0;
    while got < 12 {
        match r.read(&mut buf[got..12]) {
            Ok(0) => break,
            Ok(n) => got += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    if got == 0 {
        buf.clear();
        return Ok(false);
    }
    // Kurze Eingaben, die nicht wie gzip beginnen (eine Zeile Text), sind kein BGZF (B001),
    // nicht abgeschnitten (B002).
    if got < 12 && buf[..got.min(3)] != [0x1f, 0x8b, 8][..got.min(3)] {
        return Err(fehler(Code::B001, "no BGZF magic (gzip with FEXTRA expected)"));
    }
    if got < 12 {
        return Err(fehler(Code::B002, "file ends inside a block header"));
    }
    if buf[0] != 0x1f || buf[1] != 0x8b || buf[2] != 8 || buf[3] & 4 == 0 {
        return Err(fehler(
            Code::B001,
            "no BGZF magic (gzip with FEXTRA expected)",
        ));
    }
    let xlen = u16::from_le_bytes([buf[10], buf[11]]) as usize;
    buf.resize(12 + xlen, 0);
    read_full(r, &mut buf[12..], "file ends inside the extra field")?;
    let bsize = bsize_from_extra(&buf[12..12 + xlen])
        .ok_or_else(|| fehler(Code::B001, "extra field BC missing"))?;
    if bsize < 12 + xlen + 8 || bsize > MAX_BLOCK {
        return Err(fehler(Code::B001, format!("block size {bsize} invalid")));
    }
    let head = buf.len();
    buf.resize(bsize, 0);
    read_full(r, &mut buf[head..], "file ends inside a block")?;
    Ok(true)
}

fn read_full<R: Read>(r: &mut R, mut out: &mut [u8], msg: &str) -> io::Result<()> {
    while !out.is_empty() {
        match r.read(out) {
            Ok(0) => return Err(fehler(Code::B002, msg)),
            Ok(n) => out = &mut out[n..],
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(())
}

fn bsize_from_extra(mut x: &[u8]) -> Option<usize> {
    while x.len() >= 4 {
        let slen = u16::from_le_bytes([x[2], x[3]]) as usize;
        if x[0] == b'B' && x[1] == b'C' && slen == 2 && x.len() >= 6 {
            return Some(u16::from_le_bytes([x[4], x[5]]) as usize + 1);
        }
        if x.len() < 4 + slen {
            return None;
        }
        x = &x[4 + slen..];
    }
    None
}

/// Entpacker für BGZF-Blöcke: eigener Deflate-Weg ([`crate::inflate`]), mit
/// `GCIO_INFLATE=0` der bisherige Weg über zlib-rs.
pub struct Entpacker {
    eigen: Option<crate::inflate::Inflater>,
    z: Decompress,
}

impl Default for Entpacker {
    fn default() -> Self {
        Self::new()
    }
}

impl Entpacker {
    pub fn new() -> Self {
        let eigen = (std::env::var("GCIO_INFLATE").as_deref() != Ok("0"))
            .then(crate::inflate::Inflater::new);
        Entpacker {
            eigen,
            z: Decompress::new(false),
        }
    }
}

/// Entpackt einen rohen Block nach `out` und prüft Länge und CRC32.
pub fn inflate_block(block: &[u8], out: &mut Vec<u8>, dec: &mut Entpacker) -> io::Result<()> {
    let xlen = u16::from_le_bytes([block[10], block[11]]) as usize;
    let n = block.len();
    let cdata = &block[12 + xlen..n - 8];
    let crc = u32::from_le_bytes(block[n - 8..n - 4].try_into().unwrap());
    let isize = u32::from_le_bytes(block[n - 4..].try_into().unwrap()) as usize;
    if isize > MAX_BLOCK {
        return Err(fehler(Code::B003, format!("ISIZE {isize} too large")));
    }
    if let Some(inf) = dec.eigen.as_mut() {
        // Kein Nullen nötig: der Entpacker schreibt genau `isize` Bytes oder meldet einen Fehler.
        if out.len() < isize {
            out.resize(isize, 0);
        } else {
            out.truncate(isize);
        }
        inf.inflate(cdata, out).map(|_| ()).map_err(|e| {
            out.clear();
            fehler(Code::B003, format!("deflate data invalid ({e:?})"))
        })?;
    } else {
        out.clear();
        out.resize(isize, 0);
        let z = &mut dec.z;
        z.reset(false);
        let st = z
            .decompress(cdata, out, FlushDecompress::Finish)
            .map_err(|e| fehler(Code::B003, e))?;
        if st != Status::StreamEnd || z.total_out() as usize != isize {
            return Err(fehler(
                Code::B003,
                format!("length {} instead of ISIZE {isize}", z.total_out()),
            ));
        }
    }
    if crate::crc::crc32(out) != crc {
        return Err(fehler(Code::B004, "CRC32 wrong"));
    }
    Ok(())
}

/// Packt `data` (höchstens [`BLOCK_DATA`] empfohlen, max. 65536) als BGZF-Block nach `out`.
pub fn deflate_block(
    data: &[u8],
    level: u32,
    comp: &mut Compress,
    out: &mut Vec<u8>,
) -> io::Result<()> {
    out.clear();
    out.resize(MAX_BLOCK, 0);
    out[..18].copy_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0, 0,
    ]);
    comp.reset();
    let _ = level;
    let st = comp
        .compress(data, &mut out[18..MAX_BLOCK - 8], FlushCompress::Finish)
        .map_err(|e| fehler(Code::B006, e))?;
    if st != Status::StreamEnd {
        return Err(fehler(Code::B006, "block does not fit in 64 KiB"));
    }
    let clen = comp.total_out() as usize;
    let total = 18 + clen + 8;
    out.truncate(total);
    let crc = crc32fast::hash(data);
    out[total - 8..total - 4].copy_from_slice(&crc.to_le_bytes());
    out[total - 4..].copy_from_slice(&(data.len() as u32).to_le_bytes());
    let bs = (total - 1) as u16;
    out[16..18].copy_from_slice(&bs.to_le_bytes());
    Ok(())
}

fn new_compress(level: u32) -> Compress {
    Compress::new(Compression::new(level.min(9)), false)
}

// ---------------------------------------------------------------- Leser (ein Faden)

/// BGZF-Leser auf einem Faden. Unterstützt `seek_virtual`, wenn `R: Seek`.
pub struct Reader<R> {
    inner: R,
    raw: Vec<u8>,
    data: Vec<u8>,
    pos: usize,
    block_coff: u64,
    next_coff: u64,
    dec: Entpacker,
    eof: bool,
    file_pos: u64,
    prev_empty: bool,
}

impl<R: Read> Reader<R> {
    pub fn new(inner: R) -> Self {
        Reader {
            inner,
            raw: Vec::with_capacity(MAX_BLOCK),
            data: Vec::with_capacity(MAX_BLOCK),
            pos: 0,
            block_coff: 0,
            next_coff: 0,
            dec: Entpacker::new(),
            eof: false,
            file_pos: 0,
            prev_empty: false,
        }
    }

    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Virtueller Offset wie htslib `bgzf_tell`.
    pub fn virtual_position(&self) -> u64 {
        if self.pos >= self.data.len() {
            self.next_coff << 16
        } else {
            (self.block_coff << 16) | self.pos as u64
        }
    }

    /// Bytes of the file read so far (after a seek: from its target on).
    pub(crate) fn file_position(&self) -> u64 {
        self.file_pos
    }

    /// Lädt den nächsten nicht-leeren Block. `false` am Dateiende.
    fn load(&mut self) -> io::Result<bool> {
        loop {
            if self.eof {
                return Ok(false);
            }
            if !read_raw_block(&mut self.inner, &mut self.raw)? {
                self.eof = true;
                self.data.clear();
                self.pos = 0;
                return Ok(false);
            }
            inflate_block(&self.raw, &mut self.data, &mut self.dec)?;
            let start = self.file_pos;
            self.file_pos += self.raw.len() as u64;
            self.pos = 0;
            if !self.data.is_empty() {
                self.prev_empty = false;
                self.block_coff = start;
                self.next_coff = self.file_pos;
                return Ok(true);
            }
            // Leerer Block (z. B. Endmarke): htslib bleibt am ersten leeren Block einer
            // Folge stehen (kg22 von 1000G endet mit drei Endmarken).
            if !self.prev_empty {
                self.next_coff = start;
            }
            self.prev_empty = true;
            continue;
        }
    }

    /// Liest bis einschließlich `delim` (ohne es anzuhängen). Gibt die Anzahl
    /// gelesener Bytes inkl. Trennzeichen zurück; 0 am Ende.
    pub fn read_until_into(&mut self, delim: u8, out: &mut Vec<u8>) -> io::Result<usize> {
        read_until_impl(self, delim, out)
    }
}

impl<R: Read + Seek> Reader<R> {
    /// Springt zu einem virtuellen Offset.
    pub fn seek_virtual(&mut self, vo: u64) -> io::Result<()> {
        let coff = vo >> 16;
        let uoff = (vo & 0xffff) as usize;
        let have = !self.data.is_empty() && coff == self.block_coff;
        if !have {
            self.inner.seek(SeekFrom::Start(coff))?;
            self.eof = false;
            self.next_coff = coff;
            self.file_pos = coff;
            self.prev_empty = false;
            self.data.clear();
            self.pos = 0;
            if !read_raw_block(&mut self.inner, &mut self.raw)? {
                self.eof = true;
                if uoff != 0 {
                    return Err(fehler(
                        Code::B005,
                        format!("Offset {vo:#x} hinter Dateiende"),
                    ));
                }
                return Ok(());
            }
            inflate_block(&self.raw, &mut self.data, &mut self.dec)?;
            self.block_coff = coff;
            self.file_pos = coff + self.raw.len() as u64;
            self.next_coff = if self.data.is_empty() {
                coff
            } else {
                self.file_pos
            };
        }
        if uoff > self.data.len() {
            return Err(fehler(
                Code::B005,
                format!("Offset {vo:#x} hinter Blockende"),
            ));
        }
        self.pos = uoff;
        Ok(())
    }
}

trait BlockSource {
    fn buf(&self) -> &[u8];
    fn consume_n(&mut self, n: usize);
    fn fill(&mut self) -> io::Result<bool>;
}

impl<R: Read> BlockSource for Reader<R> {
    fn buf(&self) -> &[u8] {
        &self.data[self.pos..]
    }
    fn consume_n(&mut self, n: usize) {
        self.pos += n;
    }
    fn fill(&mut self) -> io::Result<bool> {
        if self.pos < self.data.len() {
            return Ok(true);
        }
        self.load()
    }
}

fn read_until_impl<S: BlockSource>(s: &mut S, delim: u8, out: &mut Vec<u8>) -> io::Result<usize> {
    let mut total = 0;
    loop {
        if !s.fill()? {
            return Ok(total);
        }
        let b = s.buf();
        match memchr(delim, b) {
            Some(i) => {
                out.extend_from_slice(&b[..i]);
                s.consume_n(i + 1);
                return Ok(total + i + 1);
            }
            None => {
                let n = b.len();
                out.extend_from_slice(b);
                s.consume_n(n);
                total += n;
            }
        }
    }
}

#[inline]
fn memchr(c: u8, b: &[u8]) -> Option<usize> {
    memchr::memchr(c, b)
}

impl<R: Read> Read for Reader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if !self.fill()? {
            return Ok(0);
        }
        let b = &self.data[self.pos..];
        let n = b.len().min(out.len());
        out[..n].copy_from_slice(&b[..n]);
        self.pos += n;
        Ok(n)
    }
}

impl<R: Read> BufRead for Reader<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        self.fill()?;
        Ok(&self.data[self.pos..])
    }
    fn consume(&mut self, n: usize) {
        self.pos = (self.pos + n).min(self.data.len());
    }
}

// ---------------------------------------------------------------- Leser (mehrere Fäden)

struct Block {
    coff: u64,
    next: u64,
    data: Vec<u8>,
}

type Batch = io::Result<Vec<Block>>;

/// BGZF-Leser, der auf `threads` Fäden entpackt. Gestreamt (kein Springen).
pub struct MtReader {
    rx: Receiver<(u64, Batch)>,
    pending: BTreeMap<u64, Batch>,
    next_seq: u64,
    cur: Vec<Block>,
    ci: usize,
    pos: usize,
    last_next: u64,
    prev_empty: bool,
    recycle: SyncSender<Vec<u8>>,
    handles: Vec<JoinHandle<()>>,
    done: bool,
}

/// Blöcke je Arbeitspaket; 64 Blöcke ≈ 4 MiB entpackt, genug gegen Fadenwechsel-Kosten.
const BATCH_BLOCKS: usize = 64;

impl MtReader {
    /// `threads == 0`: alle Kerne.
    pub fn new<R: Read + Send + 'static>(mut inner: R, threads: usize) -> Self {
        let threads = if threads == 0 {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1)
        } else {
            threads
        };
        let (job_tx, job_rx) = sync_channel::<(u64, io::Result<Vec<(u64, Vec<u8>)>>)>(threads * 2);
        let job_rx = Arc::new(Mutex::new(job_rx));
        let (res_tx, res_rx) = sync_channel::<(u64, Batch)>(threads * 2);
        let (rec_tx, rec_rx) = sync_channel::<Vec<u8>>(threads * BATCH_BLOCKS * 4);
        let rec_rx = Arc::new(Mutex::new(rec_rx));
        let mut handles = Vec::new();
        // Lesefaden: rohe Blöcke einsammeln.
        handles.push(std::thread::spawn(move || {
            let mut coff = 0u64;
            let mut seq = 0u64;
            loop {
                let mut batch = Vec::with_capacity(BATCH_BLOCKS);
                let mut err = None;
                let mut end = false;
                while batch.len() < BATCH_BLOCKS {
                    let mut raw = Vec::with_capacity(MAX_BLOCK);
                    match read_raw_block(&mut inner, &mut raw) {
                        Ok(true) => {
                            let len = raw.len() as u64;
                            batch.push((coff, raw));
                            coff += len;
                        }
                        Ok(false) => {
                            end = true;
                            break;
                        }
                        Err(e) => {
                            err = Some(e);
                            break;
                        }
                    }
                }
                let msg = match err {
                    Some(e) => Err(e),
                    None => Ok(batch),
                };
                let stop = msg.is_err() || end;
                if job_tx.send((seq, msg)).is_err() || stop {
                    return;
                }
                seq += 1;
            }
        }));
        for _ in 0..threads {
            let job_rx = Arc::clone(&job_rx);
            let res_tx = res_tx.clone();
            let rec_rx = Arc::clone(&rec_rx);
            handles.push(std::thread::spawn(move || {
                let mut dec = Entpacker::new();
                loop {
                    let job = { job_rx.lock().unwrap().recv() };
                    let Ok((seq, job)) = job else { return };
                    let out: Batch = job.and_then(|raws| {
                        let mut v = Vec::with_capacity(raws.len());
                        for (coff, raw) in raws {
                            let mut data = rec_rx
                                .lock()
                                .unwrap()
                                .try_recv()
                                .unwrap_or_else(|_| Vec::with_capacity(MAX_BLOCK));
                            inflate_block(&raw, &mut data, &mut dec)?;
                            let next = if data.is_empty() {
                                coff
                            } else {
                                coff + raw.len() as u64
                            };
                            v.push(Block { coff, next, data });
                        }
                        Ok(v)
                    });
                    if res_tx.send((seq, out)).is_err() {
                        return;
                    }
                }
            }));
        }
        MtReader {
            rx: res_rx,
            pending: BTreeMap::new(),
            next_seq: 0,
            cur: Vec::new(),
            ci: 0,
            pos: 0,
            last_next: 0,
            prev_empty: false,
            recycle: rec_tx,
            handles,
            done: false,
        }
    }

    /// Virtueller Offset wie htslib `bgzf_tell`.
    pub fn virtual_position(&self) -> u64 {
        match self.cur.get(self.ci) {
            Some(b) if self.pos < b.data.len() => (b.coff << 16) | self.pos as u64,
            Some(b) if !b.data.is_empty() => b.next << 16,
            _ => self.last_next << 16,
        }
    }

    fn next_batch(&mut self) -> io::Result<bool> {
        for b in self.cur.drain(..) {
            let _ = self.recycle.try_send(b.data);
        }
        self.ci = 0;
        self.pos = 0;
        if self.done {
            return Ok(false);
        }
        loop {
            if let Some(b) = self.pending.remove(&self.next_seq) {
                self.next_seq += 1;
                match b {
                    Ok(v) => {
                        if v.is_empty() {
                            self.done = true;
                            return Ok(false);
                        }
                        self.cur = v;
                        return Ok(true);
                    }
                    Err(e) => {
                        self.done = true;
                        return Err(e);
                    }
                }
            }
            match self.rx.recv() {
                Ok((seq, b)) => {
                    self.pending.insert(seq, b);
                }
                Err(_) => {
                    self.done = true;
                    return Ok(false);
                }
            }
        }
    }

    pub fn read_until_into(&mut self, delim: u8, out: &mut Vec<u8>) -> io::Result<usize> {
        read_until_impl(self, delim, out)
    }
}

impl BlockSource for MtReader {
    fn buf(&self) -> &[u8] {
        &self.cur[self.ci].data[self.pos..]
    }
    fn consume_n(&mut self, n: usize) {
        self.pos += n;
    }
    fn fill(&mut self) -> io::Result<bool> {
        loop {
            if let Some(b) = self.cur.get(self.ci) {
                if self.pos < b.data.len() {
                    return Ok(true);
                }
                if !b.data.is_empty() {
                    self.last_next = b.next;
                    self.prev_empty = false;
                } else if !self.prev_empty {
                    self.last_next = b.coff;
                    self.prev_empty = true;
                }
                if self.ci + 1 < self.cur.len() {
                    self.ci += 1;
                    self.pos = 0;
                    continue;
                }
            }
            if !self.next_batch()? {
                return Ok(false);
            }
        }
    }
}

impl Read for MtReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if !self.fill()? {
            return Ok(0);
        }
        let b = &self.cur[self.ci].data[self.pos..];
        let n = b.len().min(out.len());
        out[..n].copy_from_slice(&b[..n]);
        self.pos += n;
        Ok(n)
    }
}

impl BufRead for MtReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if !self.fill()? {
            return Ok(&[]);
        }
        Ok(&self.cur[self.ci].data[self.pos..])
    }
    fn consume(&mut self, n: usize) {
        self.pos += n;
    }
}

impl Drop for MtReader {
    fn drop(&mut self) {
        // Kanäle schließen, dann warten: die Fäden enden beim nächsten Senden/Empfangen.
        let (_, dummy) = sync_channel(0);
        let rx = std::mem::replace(&mut self.rx, dummy);
        drop(rx);
        self.pending.clear();
        for h in self.handles.drain(..) {
            let _ = h.join();
        }
    }
}

// ---------------------------------------------------------------- Schreiber

/// BGZF-Schreiber auf einem Faden; kennt seinen virtuellen Offset.
pub struct Writer<W: Write> {
    inner: Option<W>,
    buf: Vec<u8>,
    out: Vec<u8>,
    comp: Compress,
    level: u32,
    coff: u64,
}

impl<W: Write> Writer<W> {
    pub fn new(inner: W) -> Self {
        Self::with_level(inner, DEFAULT_LEVEL)
    }

    pub fn with_level(inner: W, level: u32) -> Self {
        Writer {
            inner: Some(inner),
            buf: Vec::with_capacity(BLOCK_DATA),
            out: Vec::with_capacity(MAX_BLOCK),
            comp: new_compress(level),
            level,
            coff: 0,
        }
    }

    /// Virtueller Offset der nächsten geschriebenen Stelle.
    pub fn virtual_position(&self) -> u64 {
        (self.coff << 16) | self.buf.len() as u64
    }

    /// Schließt den laufenden Block ab (htslib `bgzf_flush`).
    pub fn flush_block(&mut self) -> io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        deflate_block(&self.buf, self.level, &mut self.comp, &mut self.out)?;
        self.inner.as_mut().unwrap().write_all(&self.out)?;
        self.coff += self.out.len() as u64;
        self.buf.clear();
        Ok(())
    }

    /// Schreibt den Rest und die Endmarke; gibt den inneren Schreiber zurück.
    pub fn finish(mut self) -> io::Result<W> {
        self.flush_block()?;
        let mut w = self.inner.take().unwrap();
        w.write_all(&EOF_MARKER)?;
        w.flush()?;
        Ok(w)
    }
}

impl<W: Write> Write for Writer<W> {
    fn write(&mut self, mut data: &[u8]) -> io::Result<usize> {
        let n = data.len();
        while !data.is_empty() {
            let room = BLOCK_DATA - self.buf.len();
            let k = room.min(data.len());
            self.buf.extend_from_slice(&data[..k]);
            data = &data[k..];
            if self.buf.len() == BLOCK_DATA {
                self.flush_block()?;
            }
        }
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.flush_block()?;
        self.inner.as_mut().unwrap().flush()
    }
}

impl<W: Write> Drop for Writer<W> {
    fn drop(&mut self) {
        if self.inner.is_some() {
            let _ = self.flush_block();
            if let Some(w) = self.inner.as_mut() {
                let _ = w.write_all(&EOF_MARKER);
                let _ = w.flush();
            }
        }
    }
}

/// BGZF-Schreiber, der auf mehreren Fäden packt. Ausgabe byte-gleich zu [`Writer`]
/// mit derselben Stufe (gleiche Blockgrenzen, gleicher Packer).
pub struct MtWriter<W: Write + Send + 'static> {
    buf: Vec<u8>,
    batch: Vec<Vec<u8>>,
    seq: u64,
    job_tx: Option<SyncSender<(u64, Vec<Vec<u8>>)>>,
    handles: Vec<JoinHandle<()>>,
    writer: Option<JoinHandle<io::Result<W>>>,
    err: Arc<Mutex<Option<io::Error>>>,
    flush_each: bool,
    block: usize,
}

impl<W: Write + Send + 'static> MtWriter<W> {
    pub fn new(inner: W, threads: usize, level: u32) -> Self {
        Self::with_block_size(inner, threads, level, BLOCK_DATA)
    }

    /// Wie [`MtWriter::new`], aber mit `block` Nutzdaten je Block statt [`BLOCK_DATA`]
    /// (höchstens 65.495, damit auch Stufe 0 in einen Block passt). Genome 4 schreibt mit
    /// 65.495 wie noodles-bgzf, damit seine BAMs byte-gleich zu früheren bleiben.
    pub fn with_block_size(inner: W, threads: usize, level: u32, block: usize) -> Self {
        assert!((1..=65_495).contains(&block), "BGZF block size {block} out of range");
        let threads = if threads == 0 {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1)
        } else {
            threads
        };
        let (job_tx, job_rx) = sync_channel::<(u64, Vec<Vec<u8>>)>(threads * 2);
        let job_rx = Arc::new(Mutex::new(job_rx));
        let (res_tx, res_rx) = sync_channel::<(u64, io::Result<Vec<Vec<u8>>>)>(threads * 2);
        let err = Arc::new(Mutex::new(None));
        let mut handles = Vec::new();
        for _ in 0..threads {
            let job_rx = Arc::clone(&job_rx);
            let res_tx = res_tx.clone();
            handles.push(std::thread::spawn(move || {
                let mut comp = new_compress(level);
                loop {
                    let job = { job_rx.lock().unwrap().recv() };
                    let Ok((seq, blocks)) = job else { return };
                    let mut outs = Vec::with_capacity(blocks.len());
                    let mut r = Ok(());
                    for b in &blocks {
                        let mut o = Vec::with_capacity(MAX_BLOCK);
                        if let Err(e) = deflate_block(b, level, &mut comp, &mut o) {
                            r = Err(e);
                            break;
                        }
                        outs.push(o);
                    }
                    if res_tx.send((seq, r.map(|_| outs))).is_err() {
                        return;
                    }
                }
            }));
        }
        drop(res_tx);
        let mut inner = inner;
        let writer = std::thread::spawn(move || -> io::Result<W> {
            let mut pending = BTreeMap::new();
            let mut next = 0u64;
            while let Ok((seq, r)) = res_rx.recv() {
                pending.insert(seq, r);
                while let Some(r) = pending.remove(&next) {
                    for b in r? {
                        inner.write_all(&b)?;
                    }
                    next += 1;
                }
            }
            if !pending.is_empty() {
                return Err(io::Error::other("BGZF writer: blocks missing"));
            }
            inner.write_all(&EOF_MARKER)?;
            inner.flush()?;
            Ok(inner)
        });
        MtWriter {
            buf: Vec::with_capacity(block),
            batch: Vec::new(),
            seq: 0,
            job_tx: Some(job_tx),
            handles,
            writer: Some(writer),
            err,
            flush_each: false,
            block,
        }
    }

    fn send_batch(&mut self) -> io::Result<()> {
        if self.batch.is_empty() {
            return Ok(());
        }
        let b = std::mem::take(&mut self.batch);
        if self.job_tx.as_ref().unwrap().send((self.seq, b)).is_err() {
            return Err(self
                .err
                .lock()
                .unwrap()
                .take()
                .unwrap_or_else(|| io::Error::other("BGZF compression threads ended")));
        }
        self.seq += 1;
        Ok(())
    }

    /// Schließt den laufenden Block ab.
    pub fn flush_block(&mut self) -> io::Result<()> {
        if !self.buf.is_empty() {
            let b = std::mem::replace(&mut self.buf, Vec::with_capacity(self.block));
            self.batch.push(b);
            if self.batch.len() >= BATCH_BLOCKS || self.flush_each {
                self.send_batch()?;
            }
        }
        Ok(())
    }

    pub fn finish(mut self) -> io::Result<W> {
        self.flush_block()?;
        self.send_batch()?;
        self.job_tx = None;
        for h in self.handles.drain(..) {
            let _ = h.join();
        }
        self.writer
            .take()
            .unwrap()
            .join()
            .map_err(|_| io::Error::other("BGZF writer thread crashed"))?
    }
}

impl<W: Write + Send + 'static> Write for MtWriter<W> {
    fn write(&mut self, mut data: &[u8]) -> io::Result<usize> {
        let n = data.len();
        while !data.is_empty() {
            let room = self.block - self.buf.len();
            let k = room.min(data.len());
            self.buf.extend_from_slice(&data[..k]);
            data = &data[k..];
            if self.buf.len() == self.block {
                self.flush_block()?;
            }
        }
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl<W: Write + Send + 'static> Drop for MtWriter<W> {
    fn drop(&mut self) {
        if self.writer.is_some() {
            let _ = self.flush_block();
            let _ = self.send_batch();
            self.job_tx = None;
            for h in self.handles.drain(..) {
                let _ = h.join();
            }
            if let Some(w) = self.writer.take() {
                let _ = w.join();
            }
        }
    }
}

/// Prüft, ob eine Datei mit der BGZF-Endmarke endet.
pub fn has_eof_marker<R: Read + Seek>(r: &mut R) -> io::Result<bool> {
    let len = r.seek(SeekFrom::End(0))?;
    if len < 28 {
        return Ok(false);
    }
    r.seek(SeekFrom::End(-28))?;
    let mut b = [0u8; 28];
    r.read_exact(&mut b)?;
    r.seek(SeekFrom::Start(0))?;
    Ok(b == EOF_MARKER)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(n: usize) -> Vec<u8> {
        let mut v = Vec::with_capacity(n);
        let mut x = 12345u32;
        for i in 0..n {
            x = x.wrapping_mul(1103515245).wrapping_add(12345);
            v.push(if i % 97 == 0 {
                b'\n'
            } else {
                b"ACGT"[(x >> 16) as usize & 3]
            });
        }
        v
    }

    #[test]
    fn rundreise_ein_und_mehrfaedig() {
        let data = sample(1_000_000);
        let mut w = Writer::new(Vec::new());
        w.write_all(&data).unwrap();
        let a = w.finish().unwrap();
        let mut mw = MtWriter::new(Vec::new(), 3, DEFAULT_LEVEL);
        mw.write_all(&data).unwrap();
        let b = mw.finish().unwrap();
        assert_eq!(a, b, "mehrfädig muss byte-gleich sein");
        assert!(a.ends_with(&EOF_MARKER));
        let mut r = Reader::new(&a[..]);
        let mut back = Vec::new();
        r.read_to_end(&mut back).unwrap();
        assert_eq!(back, data);
        let mut mr = MtReader::new(std::io::Cursor::new(a.clone()), 3);
        let mut back2 = Vec::new();
        mr.read_to_end(&mut back2).unwrap();
        assert_eq!(back2, data);
    }

    #[test]
    fn virtuelle_offsets_und_springen() {
        let data = sample(300_000);
        let mut w = Writer::new(Vec::new());
        w.write_all(&data).unwrap();
        let a = w.finish().unwrap();
        let mut r = Reader::new(std::io::Cursor::new(a.clone()));
        let mut mr = MtReader::new(std::io::Cursor::new(a), 2);
        let mut offs = Vec::new();
        let mut line = Vec::new();
        let mut line2 = Vec::new();
        loop {
            let vo = r.virtual_position();
            assert_eq!(vo, mr.virtual_position());
            line.clear();
            line2.clear();
            let n = r.read_until_into(b'\n', &mut line).unwrap();
            let n2 = mr.read_until_into(b'\n', &mut line2).unwrap();
            assert_eq!(n, n2);
            assert_eq!(line, line2);
            if n == 0 {
                break;
            }
            offs.push((vo, line.clone()));
        }
        for (vo, l) in offs.iter().rev().step_by(37) {
            r.seek_virtual(*vo).unwrap();
            line.clear();
            r.read_until_into(b'\n', &mut line).unwrap();
            assert_eq!(&line, l);
        }
    }

    #[test]
    fn kaputte_dateien_geben_codes() {
        let mut w = Writer::new(Vec::new());
        w.write_all(&sample(100_000)).unwrap();
        let a = w.finish().unwrap();
        // abgeschnitten
        let mut r = Reader::new(&a[..a.len() / 2]);
        let e = r.read_to_end(&mut Vec::new()).unwrap_err();
        assert!(e.to_string().starts_with("GCIO-B002"), "{e}");
        // CRC kaputt
        let mut b = a.clone();
        let bs = u16::from_le_bytes([b[16], b[17]]) as usize + 1;
        b[bs - 6] ^= 1;
        let e = Reader::new(&b[..])
            .read_to_end(&mut Vec::new())
            .unwrap_err();
        assert!(e.to_string().starts_with("GCIO-B004"), "{e}");
        // keine Magie
        let e = Reader::new(&b"hallo welt, das ist kein bgzf"[..])
            .read_to_end(&mut Vec::new())
            .unwrap_err();
        assert!(e.to_string().starts_with("GCIO-B001"), "{e}");
    }

    /// Eigene Blockgröße: jeder volle Block trägt genau `block` Bytes, der Inhalt bleibt gleich.
    #[test]
    fn mt_writer_block_size() {
        let data: Vec<u8> = (0..300_000u32).map(|i| (i * 7 % 251) as u8).collect();
        for block in [65_495usize, BLOCK_DATA, 1000] {
            let mut w = MtWriter::with_block_size(Vec::new(), 3, 6, block);
            w.write_all(&data).unwrap();
            let out = w.finish().unwrap();
            let mut r = Reader::new(&out[..]);
            let mut back = Vec::new();
            r.read_to_end(&mut back).unwrap();
            assert!(back == data, "block {block}");
            let mut src = &out[..];
            let mut raw = Vec::new();
            let mut sizes = Vec::new();
            while read_raw_block(&mut src, &mut raw).unwrap() {
                let n = raw.len();
                sizes.push(u32::from_le_bytes(raw[n - 4..].try_into().unwrap()) as usize);
            }
            let full = data.len() / block;
            assert!(sizes[..full].iter().all(|&x| x == block), "block {block}: {sizes:?}");
        }
    }
}
