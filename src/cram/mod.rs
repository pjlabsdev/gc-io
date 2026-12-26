//! CRAM lesen (Version 3.0; 3.1-Codecs folgen): Container, Slices, Kodierungen,
//! Rückbau der Sequenz aus der Referenz und MD/NM wie htslib 1.19.
//!
//! Die Datensätze kommen als rohe BAM-Datensätze (ohne `block_size`) heraus,
//! damit alles, was mit [`crate::bam`] arbeitet, auch CRAM lesen kann.

mod arith;
pub mod crai;
pub mod query;
mod codec;
mod fqz;
mod md5;
mod rans;
mod rans16;
mod tok3;

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufReader, Read};
use std::path::Path;
use std::sync::mpsc::{sync_channel, Receiver};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

use crate::bam::Header;
use crate::fasta::Fasta;
use crate::fehler::{fehler, Code};
use codec::{Blocks, Codec};

pub(crate) fn kaputt(was: &str) -> io::Error {
    fehler(Code::R001, format!("CRAM damaged: {was}"))
}

pub(crate) fn nicht_unterstuetzt(was: &str) -> io::Error {
    fehler(
        Code::R003,
        format!("CRAM: {was} is not supported yet"),
    )
}

/// ITF8: ganze Zahl mit 1–5 Bytes.
pub(crate) fn itf8(d: &[u8], p: &mut usize) -> io::Result<i32> {
    let g = |k: usize| {
        d.get(*p + k)
            .copied()
            .map(|b| b as u32)
            .ok_or_else(|| kaputt("ITF8 truncated"))
    };
    let b0 = g(0)?;
    let (v, n) = if b0 < 0x80 {
        (b0, 1)
    } else if b0 < 0xC0 {
        (((b0 & 0x3f) << 8) | g(1)?, 2)
    } else if b0 < 0xE0 {
        (((b0 & 0x1f) << 16) | (g(1)? << 8) | g(2)?, 3)
    } else if b0 < 0xF0 {
        (
            ((b0 & 0x0f) << 24) | (g(1)? << 16) | (g(2)? << 8) | g(3)?,
            4,
        )
    } else {
        (
            ((b0 & 0x0f) << 28) | (g(1)? << 20) | (g(2)? << 12) | (g(3)? << 4) | (g(4)? & 0x0f),
            5,
        )
    };
    *p += n;
    Ok(v as i32)
}

/// LTF8: ganze Zahl mit 1–9 Bytes.
pub(crate) fn ltf8(d: &[u8], p: &mut usize) -> io::Result<i64> {
    let b0 = *d.get(*p).ok_or_else(|| kaputt("LTF8 truncated"))? as u64;
    let n = (b0 as u8).leading_ones() as usize;
    if *p + n + 1 > d.len() {
        return Err(kaputt("LTF8 truncated"));
    }
    let mut v = if n >= 7 { 0 } else { b0 & (0x7f >> n) };
    for k in 1..=n.min(8) {
        v = (v << 8) | d[*p + k] as u64;
    }
    *p += n.min(8) + 1;
    Ok(v as i64)
}

// Inhaltstypen der Blöcke.
const FILE_HEADER: u8 = 0;
const COMPRESSION_HEADER: u8 = 1;
const MAPPED_SLICE: u8 = 2;
const EXTERNAL: u8 = 4;
const CORE: u8 = 5;

struct RawBlock<'a> {
    method: u8,
    ctype: u8,
    id: i32,
    raw_size: usize,
    data: &'a [u8],
}

fn read_block<'a>(d: &'a [u8], p: &mut usize, crc: bool) -> io::Result<RawBlock<'a>> {
    let st = *p;
    let method = *d.get(*p).ok_or_else(|| kaputt("block truncated"))?;
    let ctype = *d.get(*p + 1).ok_or_else(|| kaputt("block truncated"))?;
    *p += 2;
    let id = itf8(d, p)?;
    let comp = itf8(d, p)?;
    let raw = itf8(d, p)?;
    if comp < 0 || raw < 0 {
        return Err(kaputt("block size negative"));
    }
    let data = d
        .get(*p..*p + comp as usize)
        .ok_or_else(|| kaputt("block truncated"))?;
    *p += comp as usize;
    if crc {
        let c = d.get(*p..*p + 4).ok_or_else(|| kaputt("block CRC missing"))?;
        let want = u32::from_le_bytes(c.try_into().unwrap());
        if crc32fast::hash(&d[st..*p]) != want {
            return Err(kaputt("block CRC32 wrong"));
        }
        *p += 4;
    }
    Ok(RawBlock {
        method,
        ctype,
        id,
        raw_size: raw as usize,
        data,
    })
}

fn uncompress(b: &RawBlock) -> io::Result<Vec<u8>> {
    let out = match b.method {
        0 => b.data.to_vec(),
        1 => match crate::inflate::gunzip_bekannt(b.data, b.raw_size) {
            Some(o) if std::env::var("GCIO_INFLATE").as_deref() != Ok("0") => o,
            _ => {
                let mut o = Vec::with_capacity(b.raw_size);
                flate2::read::MultiGzDecoder::new(b.data)
                    .read_to_end(&mut o)
                    .map_err(|_| kaputt("gzip block cannot be decompressed"))?;
                o
            }
        },
        4 => rans::uncompress(b.data)?,
        2 => {
            let mut o = Vec::with_capacity(b.raw_size);
            bzip2_rs::DecoderReader::new(b.data)
                .read_to_end(&mut o)
                .map_err(|_| kaputt("bzip2 block cannot be decompressed"))?;
            o
        }
        3 => {
            let mut o = Vec::with_capacity(b.raw_size);
            lzma_rs::xz_decompress(&mut io::BufReader::new(b.data), &mut o)
                .map_err(|_| kaputt("lzma block cannot be decompressed"))?;
            o
        }
        5 => rans16::uncompress(b.data, None)?,
        6 => arith::uncompress(b.data, None)?,
        7 => fqz::uncompress(b.data)?,
        // Wie htslib: tok3 bestimmt die Länge selbst, keine Prüfung gegen raw_size.
        8 => return tok3::uncompress(b.data),
        m => return Err(kaputt(&format!("unknown block method {m}"))),
    };
    if out.len() != b.raw_size {
        return Err(kaputt("decompressed block length does not fit"));
    }
    Ok(out)
}

/// Kopf eines Containers.
#[derive(Clone, Debug, Default)]
pub struct ContainerHdr {
    pub length: usize,
    pub ref_id: i32,
    pub start: i64,
    pub span: i64,
    pub n_records: i32,
    pub record_counter: i64,
    pub bases: i64,
    pub n_blocks: i32,
    pub landmarks: Vec<i32>,
}

fn read_container_hdr<R: Read>(
    r: &mut R,
    major: u8,
) -> io::Result<Option<(ContainerHdr, Vec<u8>)>> {
    let mut len4 = [0u8; 4];
    let mut got = 0;
    while got < 4 {
        let n = r.read(&mut len4[got..])?;
        if n == 0 {
            if got == 0 {
                return Ok(None);
            }
            return Err(kaputt("container header truncated"));
        }
        got += n;
    }
    let length = i32::from_le_bytes(len4);
    if length < 0 {
        return Err(kaputt("container length negative"));
    }
    // Der Rest des Kopfes ist höchstens 5*5+9*2+5*N+4 Bytes; schrittweise lesen.
    let mut h = len4.to_vec();
    let mut need_more = |h: &mut Vec<u8>, n: usize| -> io::Result<()> {
        let s = h.len();
        h.resize(s + n, 0);
        r.read_exact(&mut h[s..])
            .map_err(|_| kaputt("container header truncated"))
    };
    // Felder einzeln lesen: dafür Bytes nachladen, bis die Zahl vollständig ist.
    let mut p = 4usize;
    let mut next_itf8 = |h: &mut Vec<u8>, p: &mut usize, long: bool| -> io::Result<i64> {
        loop {
            let mut q = *p;
            let r = if long {
                ltf8(h, &mut q)
            } else {
                itf8(h, &mut q).map(|v| v as i64)
            };
            match r {
                Ok(v) => {
                    *p = q;
                    return Ok(v);
                }
                Err(_) if h.len() < *p + 9 => need_more(h, 1)?,
                Err(e) => return Err(e),
            }
        }
    };
    let ref_id = next_itf8(&mut h, &mut p, false)? as i32;
    let start = next_itf8(&mut h, &mut p, false)?;
    let span = next_itf8(&mut h, &mut p, false)?;
    let n_records = next_itf8(&mut h, &mut p, false)? as i32;
    let record_counter = next_itf8(&mut h, &mut p, major >= 3)?;
    let bases = next_itf8(&mut h, &mut p, true)?;
    let n_blocks = next_itf8(&mut h, &mut p, false)? as i32;
    let n_land = next_itf8(&mut h, &mut p, false)?;
    if !(0..=1 << 20).contains(&n_land) {
        return Err(kaputt("number of landmarks invalid"));
    }
    let mut landmarks = Vec::with_capacity(n_land as usize);
    for _ in 0..n_land {
        landmarks.push(next_itf8(&mut h, &mut p, false)? as i32);
    }
    if major >= 3 {
        while h.len() < p + 4 {
            let n = p + 4 - h.len();
            need_more(&mut h, n)?;
        }
        let want = u32::from_le_bytes(h[p..p + 4].try_into().unwrap());
        if crc32fast::hash(&h[..p]) != want {
            return Err(kaputt("container header CRC32 wrong"));
        }
        p += 4;
    }
    // Zu viel gelesene Bytes gehören schon zum Inhalt.
    let mut body = h[p..].to_vec();
    let rest = length as usize - body.len().min(length as usize);
    let s = body.len();
    body.resize(s + rest, 0);
    r.read_exact(&mut body[s..])
        .map_err(|_| kaputt("container truncated"))?;
    let hdr = ContainerHdr {
        length: length as usize,
        ref_id,
        start,
        span,
        n_records,
        record_counter,
        bases,
        n_blocks,
        landmarks,
    };
    Ok(Some((hdr, body)))
}

// Datenreihen.
#[derive(Clone, Copy)]
#[repr(usize)]
enum Ds {
    BF,
    CF,
    RI,
    RL,
    AP,
    RG,
    RN,
    MF,
    NS,
    NP,
    TS,
    NF,
    TL,
    FN,
    FC,
    FP,
    DL,
    BA,
    QS,
    BS,
    IN,
    SC,
    HC,
    PD,
    RS,
    BB,
    QQ,
    MQ,
}
const N_DS: usize = 28;

fn ds_of(k: &[u8]) -> Option<Ds> {
    use Ds::*;
    Some(match k {
        b"BF" => BF,
        b"CF" => CF,
        b"RI" => RI,
        b"RL" => RL,
        b"AP" => AP,
        b"RG" => RG,
        b"RN" => RN,
        b"MF" => MF,
        b"NS" => NS,
        b"NP" => NP,
        b"TS" => TS,
        b"NF" => NF,
        b"TL" => TL,
        b"FN" => FN,
        b"FC" => FC,
        b"FP" => FP,
        b"DL" => DL,
        b"BA" => BA,
        b"QS" => QS,
        b"BS" => BS,
        b"IN" => IN,
        b"SC" => SC,
        b"HC" => HC,
        b"PD" => PD,
        b"RS" => RS,
        b"BB" => BB,
        b"QQ" => QQ,
        b"MQ" => MQ,
        _ => return None,
    })
}

/// Kompressionskopf eines Containers.
pub struct CompHdr {
    rn_included: bool,
    ap_delta: bool,
    no_ref: bool,
    qs_seq_orient: bool,
    sm: [[u8; 4]; 5],
    tl: Vec<Vec<[u8; 3]>>,
    ds: Vec<Option<Codec>>,
    tags: HashMap<i32, Codec, TagHash>,
}

impl CompHdr {
    fn parse(d: &[u8]) -> io::Result<CompHdr> {
        let mut p = 0usize;
        let mut h = CompHdr {
            rn_included: false,
            ap_delta: true,
            no_ref: false,
            qs_seq_orient: true,
            sm: [*b"CGTN", *b"AGTN", *b"ACTN", *b"ACGN", *b"ACGT"],
            tl: Vec::new(),
            ds: vec![None; N_DS],
            tags: HashMap::default(),
        };
        // Erhaltungskarte
        let size = itf8(d, &mut p)? as usize;
        let st = p;
        let n = itf8(d, &mut p)?;
        for _ in 0..n {
            let k = d
                .get(p..p + 2)
                .ok_or_else(|| kaputt("preservation map truncated"))?;
            p += 2;
            let b = |p: usize| {
                d.get(p)
                    .copied()
                    .ok_or_else(|| kaputt("preservation map truncated"))
            };
            match k {
                b"RN" => {
                    h.rn_included = b(p)? != 0;
                    p += 1
                }
                b"AP" => {
                    h.ap_delta = b(p)? != 0;
                    p += 1
                }
                b"RR" => {
                    h.no_ref = b(p)? == 0;
                    p += 1
                }
                b"QO" => {
                    h.qs_seq_orient = b(p)? != 0;
                    p += 1
                }
                b"MI" | b"UI" | b"PI" => p += 1,
                b"SM" => {
                    let c = d.get(p..p + 5).ok_or_else(|| kaputt("SM truncated"))?;
                    let alt: [&[u8; 4]; 5] = [b"CGTN", b"AGTN", b"ACTN", b"ACGN", b"ACGT"];
                    for r in 0..5 {
                        for (k, &base) in alt[r].iter().enumerate() {
                            let code = (c[r] >> (6 - 2 * k)) & 3;
                            h.sm[r][code as usize] = base;
                        }
                    }
                    p += 5;
                }
                b"TD" => {
                    let sz = itf8(d, &mut p)? as usize;
                    let t = d.get(p..p + sz).ok_or_else(|| kaputt("TD truncated"))?;
                    p += sz;
                    if sz > 0 {
                        let t = if t.last() == Some(&0) {
                            &t[..sz - 1]
                        } else {
                            t
                        };
                        for l in t.split(|&c| c == 0) {
                            h.tl.push(
                                l.chunks(3)
                                    .filter(|c| c.len() == 3)
                                    .map(|c| [c[0], c[1], c[2]])
                                    .collect(),
                            );
                        }
                    }
                }
                _ => p += 1,
            }
        }
        if p - st != size {
            return Err(kaputt("preservation map has wrong length"));
        }
        // Kodierungen der Datenreihen
        let size = itf8(d, &mut p)? as usize;
        let st = p;
        let n = itf8(d, &mut p)?;
        for _ in 0..n {
            let k = d
                .get(p..p + 2)
                .ok_or_else(|| kaputt("data series map truncated"))?;
            p += 2;
            let enc = itf8(d, &mut p)?;
            let sz = itf8(d, &mut p)? as usize;
            let par = d
                .get(p..p + sz)
                .ok_or_else(|| kaputt("data series map truncated"))?;
            p += sz;
            if enc == 0 {
                continue;
            }
            if let Some(ds) = ds_of(k) {
                h.ds[ds as usize] = Some(Codec::parse(enc, par)?);
            }
        }
        if p - st != size {
            return Err(kaputt("data series map has wrong length"));
        }
        // Kodierungen der Tags
        let size = itf8(d, &mut p)? as usize;
        let st = p;
        let n = itf8(d, &mut p)?;
        for _ in 0..n {
            let key = itf8(d, &mut p)?;
            let enc = itf8(d, &mut p)?;
            let sz = itf8(d, &mut p)? as usize;
            let par = d
                .get(p..p + sz)
                .ok_or_else(|| kaputt("tag map truncated"))?;
            p += sz;
            h.tags.insert(key, Codec::parse(enc, par)?);
        }
        if p - st != size {
            return Err(kaputt("tag map has wrong length"));
        }
        Ok(h)
    }

    #[inline]
    fn c(&self, d: Ds) -> io::Result<&Codec> {
        self.ds[d as usize]
            .as_ref()
            .ok_or_else(|| kaputt("encoding of a data series missing"))
    }
}

/// Was der Decoder neben den Daten braucht: Referenzen, Lesegruppen, Namenspräfix.
pub struct Ctx {
    pub header: Header,
    rg: Vec<Vec<u8>>,
    unknown_rg: i32,
    prefix: Vec<u8>,
    major: u8,
}

/// Referenzausschnitt (1-basiert, `start..=end`), groß geschrieben wie htslib.
struct RefWin {
    seq: Vec<u8>,
    start: i64,
    end: i64,
}

impl RefWin {
    #[inline]
    fn at(&self, p0: i64) -> u8 {
        self.seq[(p0 - self.start + 1) as usize]
    }
    #[inline]
    fn slice(&self, p0: i64, n: usize) -> &[u8] {
        let s = (p0 - self.start + 1) as usize;
        &self.seq[s..s + n]
    }
}

/// Holt Referenzbasen; `None` heißt: keine Referenz verfügbar.
pub trait RefSource {
    fn fetch(&mut self, name: &str, beg0: i64, end0: i64) -> io::Result<Option<Vec<u8>>>;
}

impl RefSource for Fasta {
    fn fetch(&mut self, name: &str, beg0: i64, end0: i64) -> io::Result<Option<Vec<u8>>> {
        let Some(id) = self.id(name) else {
            return Ok(None);
        };
        let mut v = Fasta::fetch(self, id, beg0.max(0) as u64, end0.max(0) as u64)?;
        for c in v.iter_mut() {
            *c &= !0x20;
        }
        Ok(Some(v))
    }
}

/// Keine Referenz (nur für Dateien ohne Referenzbezug).
pub struct NoRef;
impl RefSource for NoRef {
    fn fetch(&mut self, _: &str, _: i64, _: i64) -> io::Result<Option<Vec<u8>>> {
        Ok(None)
    }
}

const SEQ_NT16: [u8; 256] = {
    let mut t = [15u8; 256];
    t[b'=' as usize] = 0;
    let s = b"ACMGRSVTWYHKDBN";
    let mut i = 0;
    while i < 15 {
        t[s[i] as usize] = i as u8 + 1;
        t[(s[i] + 32) as usize] = i as u8 + 1;
        i += 1;
    }
    t[b'0' as usize] = 1;
    t[b'1' as usize] = 2;
    t[b'2' as usize] = 4;
    t[b'3' as usize] = 8;
    t
};

const L1: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

const CF_QUAL: u32 = 1;
const CF_DETACHED: u32 = 2;
const CF_DOWNSTREAM: u32 = 4;
const CF_NO_SEQ: u32 = 8;
const CF_EXPLICIT_TLEN: u32 = 16;
const BAM_FPAIRED: u32 = 1;
const BAM_FUNMAP: u32 = 4;
const BAM_FMUNMAP: u32 = 8;
const BAM_FREVERSE: u32 = 16;
const BAM_FMREVERSE: u32 = 32;
const BAM_FREAD1: u32 = 64;

#[derive(Clone, Default)]
struct Rec {
    flags: u32,
    cf: u32,
    ref_id: i32,
    len: i32,
    apos: i64,
    rg: i32,
    name: (usize, usize),
    mate_flags: i32,
    mate_line: i32,
    mate_ref_id: i32,
    mate_pos: i64,
    tlen: i64,
    explicit_tlen: i64,
    aux: (usize, usize),
    seq: usize,
    cigar: (usize, usize),
    mqual: i32,
    aend: i64,
}

/// Puffer eines Slice (alle Datensätze hintereinander).
#[derive(Default)]
struct Bufs {
    names: Vec<u8>,
    seqs: Vec<u8>,
    quals: Vec<u8>,
    aux: Vec<u8>,
    cigar: Vec<u32>,
    tmp: Vec<u8>,
}

impl Bufs {
    fn leeren(&mut self) {
        self.names.clear();
        self.seqs.clear();
        self.quals.clear();
        self.aux.clear();
        self.cigar.clear();
        self.tmp.clear();
    }
}

/// Schlüssel der Tag-Tabelle sind drei Bytes als i32: ein Multiplizieren reicht als Hash
/// (SipHash kostete ~2 % der CRAM-Zeit, ein Nachschlagen je Tag und Datensatz).
#[derive(Default, Clone, Copy)]
struct TagHasher(u64);

impl std::hash::Hasher for TagHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, b: &[u8]) {
        for &x in b {
            self.0 = (self.0 ^ x as u64).wrapping_mul(0x100_0000_01b3);
        }
    }
    fn write_i32(&mut self, v: i32) {
        self.0 = (v as u32 as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    }
}

type TagHash = std::hash::BuildHasherDefault<TagHasher>;

thread_local! {
    static BUFS: std::cell::RefCell<Bufs> = std::cell::RefCell::new(Bufs::default());
}

#[inline]
fn push_uint(v: &mut Vec<u8>, mut x: u32) {
    let mut t = [0u8; 10];
    let mut i = 10;
    loop {
        i -= 1;
        t[i] = b'0' + (x % 10) as u8;
        x /= 10;
        if x == 0 {
            break;
        }
    }
    v.extend_from_slice(&t[i..]);
}

const LIMIT_SEQ: u64 = 1 << 31;

/// Decodiert einen Container und hängt seine Datensätze als BAM-Datensätze
/// (mit `block_size`) an `out` an.
pub fn decode_container(
    ctx: &Ctx,
    ch: &ContainerHdr,
    body: &[u8],
    refs: &mut dyn RefSource,
    out: &mut Vec<u8>,
) -> io::Result<usize> {
    if ch.n_records == 0 && ch.landmarks.is_empty() {
        return Ok(0);
    }
    let mut p = 0usize;
    let crc = ctx.major >= 3;
    let b = read_block(body, &mut p, crc)?;
    if b.ctype != COMPRESSION_HEADER {
        return Err(kaputt("compression header missing"));
    }
    let comp = CompHdr::parse(&uncompress(&b)?)?;
    let mut n = 0usize;
    for (k, &lm) in ch.landmarks.iter().enumerate() {
        let mut q = lm as usize;
        if q >= body.len() {
            return Err(kaputt("landmark past the end of the container"));
        }
        let end = ch
            .landmarks
            .get(k + 1)
            .map(|&x| x as usize)
            .unwrap_or(body.len());
        n += decode_slice(ctx, &comp, &body[..end], &mut q, refs, out)?;
    }
    Ok(n)
}

struct SliceHdr {
    ctype: u8,
    ref_id: i32,
    start: i64,
    span: i64,
    n_records: i32,
    record_counter: i64,
    n_blocks: i32,
    ref_base_id: i32,
    md5: [u8; 16],
}

fn parse_slice_hdr(b: &RawBlock, major: u8) -> io::Result<SliceHdr> {
    let d = uncompress(b)?;
    let mut p = 0usize;
    let mapped = b.ctype == MAPPED_SLICE;
    let (mut ref_id, mut start, mut span) = (0, 0, 0);
    if mapped {
        ref_id = itf8(&d, &mut p)?;
        start = itf8(&d, &mut p)? as i64;
        span = itf8(&d, &mut p)? as i64;
        if start < 0 || span < 0 {
            return Err(kaputt("slice start or span negative"));
        }
    }
    let n_records = itf8(&d, &mut p)?;
    let record_counter = if major >= 3 {
        ltf8(&d, &mut p)?
    } else {
        itf8(&d, &mut p)? as i64
    };
    let n_blocks = itf8(&d, &mut p)?;
    let n_ids = itf8(&d, &mut p)?;
    if !(1..10000).contains(&n_ids) {
        return Err(kaputt("number of content IDs invalid"));
    }
    for _ in 0..n_ids {
        itf8(&d, &mut p)?;
    }
    let ref_base_id = if mapped { itf8(&d, &mut p)? } else { -1 };
    let mut md5 = [0u8; 16];
    if major != 1 {
        md5.copy_from_slice(d.get(p..p + 16).ok_or_else(|| kaputt("slice MD5 missing"))?);
    }
    Ok(SliceHdr {
        ctype: b.ctype,
        ref_id,
        start,
        span,
        n_records,
        record_counter,
        n_blocks,
        ref_base_id,
        md5,
    })
}

fn decode_slice(
    ctx: &Ctx,
    comp: &CompHdr,
    body: &[u8],
    p: &mut usize,
    refs: &mut dyn RefSource,
    out: &mut Vec<u8>,
) -> io::Result<usize> {
    let crc = ctx.major >= 3;
    let hb = read_block(body, p, crc)?;
    if hb.ctype != MAPPED_SLICE && hb.ctype != 3 {
        return Err(kaputt("slice header expected"));
    }
    let sh = parse_slice_hdr(&hb, ctx.major)?;
    let _ = sh.ctype;
    let mut core = None;
    let mut ext = Vec::new();
    for _ in 0..sh.n_blocks {
        let b = read_block(body, p, crc)?;
        let d = uncompress(&b)?;
        match b.ctype {
            CORE => core = Some(d),
            EXTERNAL => ext.push((b.id, d, 0usize)),
            _ => {}
        }
    }
    let core = core.unwrap_or_default();
    let mut bl = Blocks::new(core, ext);
    let nrec = sh.n_records.max(0) as usize;
    let hrefs = &ctx.header.refs;

    // Referenz des Slice
    let embed = sh.ref_base_id >= 0;
    let mut win: Option<RefWin> = None;
    if sh.ref_id >= 0 {
        if (sh.ref_id as usize) >= hrefs.len() {
            return Err(kaputt("slice refers to an unknown reference"));
        }
        let ref_len = hrefs[sh.ref_id as usize].1 as i64;
        if embed {
            let e = bl
                .block(sh.ref_base_id)
                .ok_or_else(|| kaputt("embedded reference missing"))?;
            if (sh.span as usize) > e.len() {
                return Err(kaputt("embedded reference too short"));
            }
            win = Some(RefWin {
                seq: e.to_vec(),
                start: sh.start,
                end: sh.start + sh.span - 1,
            });
        } else if !comp.no_ref {
            let start = sh.start.max(0);
            let end = (sh.start + sh.span - 1).min(ref_len);
            let name = &hrefs[sh.ref_id as usize].0;
            let s = refs
                .fetch(name, start - 1, end)?
                .ok_or_else(|| fehler(Code::F001, format!("reference {name} not in the FASTA")))?;
            win = Some(RefWin { seq: s, start, end });
        }
        if let Some(w) = &win {
            if sh.md5 != [0u8; 16] && !comp.no_ref {
                let st = (sh.start - w.start).max(0) as usize;
                let mut len = (sh.span).min(w.end - w.start + 1) as usize;
                if st + len > w.seq.len() {
                    len = w.seq.len().saturating_sub(st);
                }
                if md5::md5(&w.seq[st..st + len]) != sh.md5 {
                    let name = &hrefs[sh.ref_id as usize].0;
                    return Err(fehler(
                        Code::R002,
                        format!(
                            "MD5 of the reference does not match at {}:{}-{}",
                            name, w.start, w.end
                        ),
                    ));
                }
            }
        }
    }

    // Puffer je Faden wiederverwenden (vorher je Slice neu und schrittweise vergrößert).
    let mut bufs = BUFS.with(|b| std::mem::take(&mut *b.borrow_mut()));
    bufs.leeren();
    let mut recs: Vec<Rec> = Vec::with_capacity(nrec);
    let mut last_apos = sh.start;
    // Ganze Chromosomen für Slices mit mehreren Referenzen (ref_id -2).
    let mut multi: HashMap<i32, RefWin> = HashMap::new();
    for rec in 0..nrec {
        let mut cr = Rec::default();
        let bf = bl.int(comp.c(Ds::BF)?)?;
        if !(0..0x1000).contains(&bf) {
            return Err(kaputt("BAM flags invalid"));
        }
        cr.flags = bf as u32;
        cr.cf = bl.int(comp.c(Ds::CF)?)? as u32;
        let cf = cr.cf;
        if sh.ref_id == -2 {
            cr.ref_id = bl.int(comp.c(Ds::RI)?)?;
            if cr.ref_id >= 0 && !comp.no_ref && !multi.contains_key(&cr.ref_id) {
                let (name, l) = hrefs
                    .get(cr.ref_id as usize)
                    .ok_or_else(|| kaputt("unknown reference ID"))?;
                let s = refs.fetch(name, 0, *l as i64)?.ok_or_else(|| {
                    fehler(Code::F001, format!("reference {name} not in the FASTA"))
                })?;
                multi.insert(
                    cr.ref_id,
                    RefWin {
                        seq: s,
                        start: 1,
                        end: *l as i64,
                    },
                );
            }
        } else {
            cr.ref_id = sh.ref_id;
        }
        if cr.ref_id < -1 || cr.ref_id >= hrefs.len() as i32 {
            return Err(kaputt("unknown reference ID"));
        }
        cr.len = bl.int(comp.c(Ds::RL)?)?;
        if cr.len < 0 {
            return Err(kaputt("negative read length"));
        }
        let ap = bl.int(comp.c(Ds::AP)?)? as i64;
        cr.apos = if comp.ap_delta { ap + last_apos } else { ap };
        last_apos = cr.apos;
        cr.rg = bl.int(comp.c(Ds::RG)?)?;
        if cr.rg == ctx.unknown_rg {
            cr.rg = -1;
        }
        if comp.rn_included {
            let s = bufs.names.len();
            bl.array(comp.c(Ds::RN)?, &mut bufs.names)?;
            cr.name = (s, bufs.names.len());
        }
        cr.mate_line = -1;
        cr.mate_ref_id = -1;
        cr.explicit_tlen = i64::MIN;
        if cf & CF_DETACHED != 0 {
            cr.mate_flags = bl.int(comp.c(Ds::MF)?)?;
            if !comp.rn_included {
                let s = bufs.names.len();
                bl.array(comp.c(Ds::RN)?, &mut bufs.names)?;
                cr.name = (s, bufs.names.len());
            }
            cr.mate_ref_id = bl.int(comp.c(Ds::NS)?)?;
            cr.mate_pos = bl.int(comp.c(Ds::NP)?)? as i64;
            cr.tlen = bl.int(comp.c(Ds::TS)?)? as i64;
        } else if cf & CF_DOWNSTREAM != 0 {
            cr.mate_line = bl.int(comp.c(Ds::NF)?)? + rec as i32 + 1;
            cr.tlen = i64::MIN;
            if cf & CF_EXPLICIT_TLEN != 0 {
                cr.explicit_tlen = bl.int(comp.c(Ds::TS)?)? as i64;
            }
        } else if cf & CF_EXPLICIT_TLEN != 0 {
            cr.explicit_tlen = bl.int(comp.c(Ds::TS)?)? as i64;
            cr.tlen = i64::MIN;
        } else {
            cr.tlen = i64::MIN;
        }

        // Tags
        let (mut has_md, mut has_nm) = (false, false);
        let tl = bl.int(comp.c(Ds::TL)?)?;
        let keys = comp
            .tl
            .get(tl as usize)
            .filter(|_| tl >= 0)
            .ok_or_else(|| kaputt("TL points nowhere"))?;
        let aux_st = bufs.aux.len();
        for key in keys {
            if &key[..2] == b"MD" {
                has_md = true;
            }
            if &key[..2] == b"NM" {
                has_nm = true;
            }
            let id = ((key[0] as i32) << 16) | ((key[1] as i32) << 8) | key[2] as i32;
            let c = comp
                .tags
                .get(&id)
                .ok_or_else(|| kaputt("tag without encoding"))?;
            let s = bufs.aux.len();
            bufs.aux.extend_from_slice(key);
            let n = bl.array(c, &mut bufs.aux)?;
            if key == b"cFC" && n == 1 {
                let v = bufs.aux[s + 3];
                bufs.aux.truncate(s);
                if v & 1 != 0 {
                    has_md = true;
                }
                if v & 2 != 0 {
                    has_nm = true;
                }
            }
        }

        cr.seq = bufs.seqs.len();
        let len = cr.len as usize;
        if (bufs.seqs.len() + len) as u64 > LIMIT_SEQ {
            return Err(kaputt("slice too large"));
        }
        let w: Option<&RefWin> = if sh.ref_id == -2 {
            multi.get(&cr.ref_id)
        } else {
            win.as_ref()
        };
        bufs.seqs
            .resize(cr.seq + len, if w.is_none() { b'=' } else { 0 });
        bufs.quals.resize(cr.seq + len, 0);

        if cr.flags & BAM_FUNMAP == 0 {
            if cr.apos <= 0 {
                return Err(kaputt("read with position <= 0 without unmapped flag"));
            }
            decode_seq(ctx, comp, &mut bl, &mut cr, w, &mut bufs, has_md, has_nm)?;
        } else {
            cr.cigar = (bufs.cigar.len(), bufs.cigar.len());
            cr.aend = cr.apos;
            cr.mqual = 0;
            if len > 0 {
                bufs.tmp.clear();
                bl.bytes_n(comp.c(Ds::BA)?, len, &mut bufs.tmp)?;
                bufs.seqs[cr.seq..cr.seq + len].copy_from_slice(&bufs.tmp);
            }
            if cf & CF_QUAL != 0 {
                bufs.tmp.clear();
                bl.bytes_n(comp.c(Ds::QS)?, len, &mut bufs.tmp)?;
                bufs.quals[cr.seq..cr.seq + len].copy_from_slice(&bufs.tmp);
            } else {
                bufs.quals[cr.seq..cr.seq + len].fill(255);
            }
        }
        if !comp.qs_seq_orient && cr.flags & BAM_FREVERSE != 0 {
            bufs.quals[cr.seq..cr.seq + len].reverse();
        }
        cr.aux = (aux_st, bufs.aux.len());
        recs.push(cr);
    }

    xref(&mut recs)?;

    // BAM-Datensätze schreiben
    for (i, cr) in recs.iter().enumerate() {
        write_bam(ctx, &sh, &recs, i, cr, &bufs, out)?;
    }
    BUFS.with(|b| *b.borrow_mut() = bufs);
    Ok(nrec)
}

#[allow(
    clippy::too_many_arguments,
    clippy::unnecessary_unwrap,
    unused_assignments
)]
fn decode_seq(
    ctx: &Ctx,
    comp: &CompHdr,
    bl: &mut Blocks,
    cr: &mut Rec,
    w: Option<&RefWin>,
    bufs: &mut Bufs,
    has_md: bool,
    has_nm: bool,
) -> io::Result<()> {
    let len = cr.len as usize;
    let s0 = cr.seq;
    let hlen = |id: i32| ctx.header.refs[id as usize].1 as i64;
    let mut decode_md = w.is_some() && cr.ref_id >= 0 && !has_md;
    let mut decode_nm = w.is_some() && cr.ref_id >= 0 && !has_nm;
    let cf = cr.cf;
    if cf & CF_QUAL == 0 {
        bufs.quals[s0..s0 + len].fill(255);
    }
    if cf & CF_NO_SEQ != 0 {
        decode_md = false;
        decode_nm = false;
    }
    let aux = &mut bufs.aux;
    if decode_md {
        aux.extend_from_slice(b"MDZ");
    }
    if let Some(w) = w {
        if cr.ref_id >= 0 && cr.apos < w.start {
            return Err(kaputt("read starts before the reference of the slice"));
        }
    }
    let fn_ = bl.int(comp.c(Ds::FN)?)?;
    let mut ref_pos = cr.apos - 1;
    let mut seq_pos: i64 = 1;
    let mut prev_pos: i64 = 0;
    let cig_st = bufs.cigar.len();
    let cigar = &mut bufs.cigar;
    let mut cig_op: u32 = 0; // M
    let mut cig_len: u32 = 0;
    let mut nm: u32 = 0;
    let mut md_dist: i64 = 0;
    let rl = cr.len as i64;
    let seq = &mut bufs.seqs;
    let qual = &mut bufs.quals;
    let tmp = &mut bufs.tmp;
    let reflen = if cr.ref_id >= 0 { hlen(cr.ref_id) } else { 0 };
    let qual_init = |qual: &mut Vec<u8>| {
        if cf & CF_QUAL == 0 && len > 0 && qual[s0] == 255 {
            qual[s0..s0 + len].fill(30);
        }
    };
    macro_rules! flush_if {
        ($op:expr) => {
            if cig_len != 0 && cig_op != $op {
                cigar.push((cig_len << 4) | cig_op);
                cig_len = 0;
            }
        };
    }
    macro_rules! md_uint {
        () => {
            if md_dist >= 0 && decode_md {
                push_uint(aux, md_dist as u32);
            }
        };
    }
    macro_rules! beyond {
        () => {
            return Err(kaputt("CIGAR runs past the reference of the slice"))
        };
    }
    // Byte in seq[pos-1] schreiben, falls im Lesebereich.
    let put = |seq: &mut Vec<u8>, pos: i64, c: u8| {
        if pos >= 1 && pos <= rl {
            seq[s0 + pos as usize - 1] = c;
        }
    };
    for _ in 0..fn_ {
        let op = bl.byte(comp.c(Ds::FC)?)?;
        let mut pos = bl.int(comp.c(Ds::FP)?)? as i64;
        pos += prev_pos;
        if pos <= 0 {
            return Err(kaputt("feature before the start of the read"));
        }
        if pos > seq_pos {
            if pos > rl + 1 {
                return Err(kaputt("feature past the end of the read"));
            }
            if let Some(w) = w.filter(|_| cr.ref_id >= 0) {
                let frag = (pos - seq_pos) as usize;
                if ref_pos + pos - seq_pos > reflen {
                    let rlen = reflen - ref_pos;
                    if rlen > 0 {
                        if ref_pos + rlen > w.end {
                            beyond!();
                        }
                        let r = w.slice(ref_pos, rlen as usize);
                        seq[s0 + seq_pos as usize - 1..s0 + seq_pos as usize - 1 + rlen as usize]
                            .copy_from_slice(r);
                        if frag as i64 - rlen > 0 {
                            let a = s0 + seq_pos as usize - 1 + rlen as usize;
                            seq[a..a + frag - rlen as usize].fill(b'N');
                        }
                    } else {
                        let a = s0 + seq_pos as usize - 1;
                        seq[a..s0 + len].fill(b'N');
                    }
                    if md_dist >= 0 {
                        md_dist += pos - seq_pos;
                    }
                } else {
                    if ref_pos + pos - seq_pos > w.end {
                        beyond!();
                    }
                    let r = w.slice(ref_pos, frag);
                    let a = s0 + seq_pos as usize - 1;
                    if (decode_md || decode_nm) && memchr::memchr(b'N', r).is_some() {
                        for (k, &base) in r.iter().enumerate() {
                            if base == b'N' {
                                if decode_md {
                                    push_uint(aux, md_dist as u32);
                                    aux.push(b'N');
                                    md_dist = 0;
                                }
                                nm += 1;
                            } else {
                                md_dist += 1;
                            }
                            seq[a + k] = base;
                        }
                    } else {
                        if decode_md || decode_nm {
                            md_dist += frag as i64;
                        }
                        seq[a..a + frag].copy_from_slice(r);
                    }
                }
            }
            flush_if!(0);
            cig_op = 0;
            cig_len += (pos - seq_pos) as u32;
            ref_pos += pos - seq_pos;
            seq_pos = pos;
        }
        prev_pos = pos;
        match op {
            b'S' => {
                if cig_len != 0 {
                    cigar.push((cig_len << 4) | cig_op);
                    cig_len = 0;
                }
                tmp.clear();
                let n = bl.array(comp.c(Ds::SC)?, tmp)?;
                for (k, &c) in tmp.iter().enumerate() {
                    put(seq, pos + k as i64, c);
                }
                cigar.push(((n as u32) << 4) | 4);
                cig_op = 4;
                seq_pos += n as i64;
            }
            b'X' => {
                flush_if!(0);
                let base = bl.byte(comp.c(Ds::BS)?)?;
                if cr.ref_id < 0 || ref_pos >= reflen || w.is_none() {
                    put(seq, pos, comp.sm[4][(base & 3) as usize]);
                    if decode_md || decode_nm {
                        if md_dist >= 0 && decode_md {
                            push_uint(aux, md_dist as u32);
                        }
                        md_dist = -1;
                        nm = nm.wrapping_sub(1);
                    }
                } else {
                    let w = w.unwrap();
                    let ref_call = if ref_pos < w.end { w.at(ref_pos) } else { b'N' };
                    let rb = L1[ref_call as usize] as usize;
                    put(seq, pos, comp.sm[rb][(base & 3) as usize]);
                    if decode_md {
                        push_uint(aux, md_dist as u32);
                        aux.push(ref_call);
                        md_dist = 0;
                    }
                }
                cig_op = 0;
                nm = nm.wrapping_add(1);
                cig_len += 1;
                seq_pos += 1;
                ref_pos += 1;
            }
            b'D' => {
                flush_if!(2);
                let i32v = bl.int(comp.c(Ds::DL)?)? as i64;
                if decode_md || decode_nm {
                    let w = w.unwrap();
                    if ref_pos + i32v > w.end {
                        beyond!();
                    }
                    md_uint!();
                    if ref_pos + i32v <= reflen {
                        if decode_md {
                            aux.push(b'^');
                            aux.extend_from_slice(w.slice(ref_pos, i32v as usize));
                            md_dist = 0;
                        }
                        nm = nm.wrapping_add(i32v as u32);
                    } else {
                        if reflen >= ref_pos {
                            if decode_md {
                                aux.push(b'^');
                                aux.extend_from_slice(
                                    w.slice(ref_pos, (reflen - ref_pos) as usize),
                                );
                                push_uint(aux, 0);
                            }
                            nm = nm.wrapping_add((reflen - ref_pos) as u32);
                        }
                        md_dist = -1;
                    }
                }
                cig_op = 2;
                cig_len = cig_len.wrapping_add(i32v as u32);
                ref_pos += i32v;
            }
            b'I' => {
                flush_if!(1);
                tmp.clear();
                let n = bl.array(comp.c(Ds::IN)?, tmp)?;
                for (k, &c) in tmp.iter().enumerate() {
                    put(seq, pos + k as i64, c);
                }
                cig_op = 1;
                cig_len += n as u32;
                seq_pos += n as i64;
                nm = nm.wrapping_add(n as u32);
            }
            b'i' => {
                flush_if!(1);
                let c = bl.byte(comp.c(Ds::BA)?)?;
                if len > 0 {
                    put(seq, pos, c);
                }
                cig_op = 1;
                cig_len += 1;
                seq_pos += 1;
                nm = nm.wrapping_add(1);
            }
            b'b' => {
                flush_if!(0);
                tmp.clear();
                let n = bl.array(comp.c(Ds::BB)?, tmp)?;
                for (k, &c) in tmp.iter().enumerate() {
                    put(seq, pos + k as i64, c);
                }
                if decode_md || decode_nm {
                    md_uint!();
                    let mut x = 0usize;
                    while x < n {
                        if x > 0 && decode_md {
                            push_uint(aux, 0);
                        }
                        if ref_pos + x as i64 >= reflen || w.is_none() {
                            md_dist = -1;
                            break;
                        } else if decode_md {
                            let w = w.unwrap();
                            if ref_pos + x as i64 > w.end {
                                beyond!();
                            }
                            aux.push(w.at(ref_pos + x as i64));
                        }
                        x += 1;
                    }
                    nm = nm.wrapping_add(x as u32);
                    md_dist = 0;
                }
                cig_op = 0;
                cig_len += n as u32;
                seq_pos += n as i64;
                ref_pos += n as i64;
            }
            b'q' => {
                flush_if!(0);
                qual_init(qual);
                tmp.clear();
                bl.array(comp.c(Ds::QQ)?, tmp)?;
                for (k, &c) in tmp.iter().enumerate() {
                    let q = pos + k as i64;
                    if q >= 1 && q <= rl {
                        qual[s0 + q as usize - 1] = c;
                    }
                }
                cig_op = 0;
            }
            b'B' => {
                flush_if!(0);
                let c = bl.byte(comp.c(Ds::BA)?)?;
                if len > 0 {
                    put(seq, pos, c);
                }
                if decode_md || decode_nm {
                    md_uint!();
                    if ref_pos >= reflen || w.is_none() {
                        md_dist = -1;
                    } else {
                        if decode_md {
                            let w = w.unwrap();
                            if ref_pos > w.end {
                                beyond!();
                            }
                            aux.push(w.at(ref_pos));
                        }
                        nm = nm.wrapping_add(1);
                        md_dist = 0;
                    }
                }
                qual_init(qual);
                let q = bl.byte(comp.c(Ds::QS)?)?;
                if pos >= 1 && pos <= rl {
                    qual[s0 + pos as usize - 1] = q;
                }
                cig_op = 0;
                cig_len += 1;
                seq_pos += 1;
                ref_pos += 1;
            }
            b'Q' => {
                qual_init(qual);
                let q = bl.byte(comp.c(Ds::QS)?)?;
                if pos >= 1 && pos <= rl {
                    qual[s0 + pos as usize - 1] = q;
                }
            }
            b'H' => {
                flush_if!(5);
                let v = bl.int(comp.c(Ds::HC)?)?;
                cig_op = 5;
                cig_len = cig_len.wrapping_add(v as u32);
            }
            b'P' => {
                flush_if!(6);
                let v = bl.int(comp.c(Ds::PD)?)?;
                cig_op = 6;
                cig_len = cig_len.wrapping_add(v as u32);
            }
            b'N' => {
                flush_if!(3);
                let v = bl.int(comp.c(Ds::RS)?)?;
                cig_op = 3;
                cig_len = cig_len.wrapping_add(v as u32);
                ref_pos += v as i64;
            }
            _ => return Err(kaputt(&format!("unknown feature '{}'", op as char))),
        }
    }

    // Restliche Basen als Treffer
    if rl >= seq_pos {
        if let Some(w) = w.filter(|_| cr.ref_id >= 0) {
            let rest = (rl - seq_pos + 1) as usize;
            let a = s0 + seq_pos as usize - 1;
            if ref_pos + rl - seq_pos + 1 > reflen {
                let rlen = reflen - ref_pos;
                if rlen > 0 {
                    if seq_pos - 1 + rlen < rl {
                        if ref_pos + rlen > w.end {
                            beyond!();
                        }
                        seq[a..a + rlen as usize].copy_from_slice(w.slice(ref_pos, rlen as usize));
                    }
                    if rest as i64 - rlen > 0 {
                        seq[a + rlen as usize..s0 + len].fill(b'N');
                    }
                } else if rest > 0 {
                    seq[a..s0 + len].fill(b'N');
                }
                if md_dist >= 0 {
                    md_dist += rest as i64;
                }
            } else {
                if rest > 0 {
                    if ref_pos + rest as i64 > w.end {
                        beyond!();
                    }
                    let r = w.slice(ref_pos, rest);
                    if decode_md || decode_nm {
                        match memchr::memchr(b'N', r) {
                            None => md_dist += rest as i64,
                            Some(k0) => {
                                md_dist += k0 as i64;
                                for &base in &r[k0..] {
                                    if base == b'N' {
                                        if decode_md {
                                            push_uint(aux, md_dist as u32);
                                            aux.push(b'N');
                                            md_dist = 0;
                                        }
                                        nm += 1;
                                    } else {
                                        md_dist += 1;
                                    }
                                }
                            }
                        }
                    }
                    seq[a..a + rest].copy_from_slice(r);
                }
                ref_pos += rest as i64;
            }
        } else if cr.ref_id >= 0 {
            ref_pos += rl - seq_pos + 1;
        }
        flush_if!(0);
        cig_op = 0;
        cig_len += (rl - seq_pos + 1) as u32;
    }

    if decode_md && md_dist >= 0 {
        push_uint(aux, md_dist as u32);
    }
    if cig_len != 0 {
        cigar.push((cig_len << 4) | cig_op);
    }
    cr.cigar = (cig_st, cigar.len());
    cr.aend = if ref_pos > cr.apos { ref_pos } else { cr.apos };
    cr.mqual = bl.int(comp.c(Ds::MQ)?)?;
    if cf & CF_QUAL != 0 {
        tmp.clear();
        bl.bytes_n(comp.c(Ds::QS)?, len, tmp)?;
        qual[s0..s0 + len].copy_from_slice(tmp);
    }
    if cf & CF_NO_SEQ != 0 {
        cr.len = 0;
    }
    if decode_md {
        aux.push(0);
    }
    if decode_nm {
        aux.extend_from_slice(b"NM");
        if nm <= u8::MAX as u32 {
            aux.push(b'C');
            aux.push(nm as u8);
        } else if nm <= u16::MAX as u32 {
            aux.push(b'S');
            aux.extend_from_slice(&(nm as u16).to_le_bytes());
        } else {
            aux.push(b'I');
            aux.extend_from_slice(&nm.to_le_bytes());
        }
    }
    Ok(())
}

/// Paare innerhalb des Slice verknüpfen und TLEN berechnen (wie htslib).
fn xref(recs: &mut [Rec]) -> io::Result<()> {
    let n = recs.len();
    for rec in 0..n {
        if recs[rec].mate_line >= 0 {
            let ml = recs[rec].mate_line as usize;
            if ml < n {
                if recs[rec].tlen == i64::MIN {
                    let id1 = rec;
                    let mut id2 = rec;
                    let mut aleft = recs[rec].apos;
                    let mut aright = recs[rec].aend;
                    let mut refid = recs[rec].ref_id;
                    let mut left_cnt = 0;
                    loop {
                        if aleft > recs[id2].apos {
                            aleft = recs[id2].apos;
                            left_cnt = 1;
                        } else if aleft == recs[id2].apos {
                            left_cnt += 1;
                        }
                        if aright < recs[id2].aend {
                            aright = recs[id2].aend;
                        }
                        if recs[id2].mate_line == -1 {
                            recs[id2].mate_line = rec as i32;
                            break;
                        }
                        let nx = recs[id2].mate_line;
                        if nx <= id2 as i32 || nx >= n as i32 {
                            return Err(kaputt("mate reference invalid"));
                        }
                        id2 = nx as usize;
                        if recs[id2].ref_id != refid {
                            refid = -1;
                        }
                        if id2 == id1 {
                            break;
                        }
                    }
                    let mut id2 = rec;
                    if refid != -1 {
                        let tlen = aright - aleft + 1;
                        loop {
                            let r = &mut recs[id2];
                            r.tlen = if r.apos == aleft
                                && (left_cnt == 1 || r.flags & BAM_FREAD1 != 0)
                            {
                                tlen
                            } else {
                                -tlen
                            };
                            id2 = r.mate_line as usize;
                            if id2 == id1 {
                                break;
                            }
                        }
                    } else {
                        loop {
                            recs[id2].tlen = 0;
                            id2 = recs[id2].mate_line as usize;
                            if id2 == id1 {
                                break;
                            }
                        }
                    }
                }
                let ml = recs[rec].mate_line as usize;
                let (mpos, mref, mflags) = (recs[ml].apos, recs[ml].ref_id, recs[ml].flags);
                let r = &mut recs[rec];
                r.mate_pos = mpos;
                r.mate_ref_id = mref;
                r.flags |= BAM_FPAIRED;
                if mflags & BAM_FUNMAP != 0 {
                    r.flags |= BAM_FMUNMAP;
                    r.tlen = 0;
                }
                if r.flags & BAM_FUNMAP != 0 {
                    r.tlen = 0;
                }
                if mflags & BAM_FREVERSE != 0 {
                    r.flags |= BAM_FMREVERSE;
                }
            }
        } else {
            let r = &mut recs[rec];
            if r.mate_flags & 1 != 0 {
                r.flags |= BAM_FPAIRED | BAM_FMREVERSE;
            }
            if r.mate_flags & 2 != 0 {
                r.flags |= BAM_FMUNMAP;
            }
            if r.flags & BAM_FPAIRED == 0 {
                r.mate_ref_id = -1;
            }
        }
        if recs[rec].tlen == i64::MIN {
            recs[rec].tlen = 0;
        }
    }
    for r in recs.iter_mut() {
        if r.explicit_tlen != i64::MIN {
            r.tlen = r.explicit_tlen;
        }
    }
    Ok(())
}

fn write_bam(
    ctx: &Ctx,
    sh: &SliceHdr,
    recs: &[Rec],
    rec: usize,
    cr: &Rec,
    b: &Bufs,
    out: &mut Vec<u8>,
) -> io::Result<()> {
    // Name
    let mut name_a: Vec<u8>;
    let name: &[u8] = if cr.name.1 > cr.name.0 {
        &b.names[cr.name.0..cr.name.1]
    } else {
        let ml = cr.mate_line;
        if ml >= 0
            && (ml as usize) < recs.len()
            && recs[ml as usize].name.1 > recs[ml as usize].name.0
        {
            let m = &recs[ml as usize];
            name_a = b.names[m.name.0..m.name.1].to_vec();
        } else {
            name_a = ctx.prefix.clone();
            name_a.push(b':');
            let k = if ml >= 0 && (ml as usize) < rec {
                ml as i64
            } else {
                rec as i64
            };
            name_a.extend_from_slice((sh.record_counter + k + 1).to_string().as_bytes());
        }
        &name_a
    };
    let name: &[u8] = if name.is_empty() { b"*" } else { name };
    if name.len() > 254 {
        return Err(kaputt("read name too long"));
    }
    if cr.rg < -1 || cr.rg >= ctx.rg.len() as i32 {
        return Err(kaputt("read group unknown"));
    }
    let cig = &b.cigar[cr.cigar.0..cr.cigar.1];
    let l_seq = cr.len.max(0) as usize;
    let pos = cr.apos - 1;
    let mut rlen: i64 = 0;
    if cr.flags & BAM_FUNMAP == 0 {
        for &c in cig {
            if matches!(c & 15, 0 | 2 | 3 | 7 | 8) {
                rlen += (c >> 4) as i64;
            }
        }
    }
    if rlen == 0 {
        rlen = 1;
    }
    let bin = crate::index::reg2bin(pos, pos + rlen, 14, 5) as u16;
    let st = out.len();
    out.extend_from_slice(&[0u8; 4]);
    out.extend_from_slice(&cr.ref_id.to_le_bytes());
    out.extend_from_slice(&(pos as i32).to_le_bytes());
    out.push((name.len() + 1) as u8);
    out.push(cr.mqual as u8);
    out.extend_from_slice(&bin.to_le_bytes());
    out.extend_from_slice(&(cig.len() as u16).to_le_bytes());
    out.extend_from_slice(&(cr.flags as u16).to_le_bytes());
    out.extend_from_slice(&(l_seq as i32).to_le_bytes());
    out.extend_from_slice(&cr.mate_ref_id.to_le_bytes());
    out.extend_from_slice(&((cr.mate_pos - 1) as i32).to_le_bytes());
    out.extend_from_slice(&(cr.tlen as i32).to_le_bytes());
    out.extend_from_slice(name);
    out.push(0);
    for &c in cig {
        out.extend_from_slice(&c.to_le_bytes());
    }
    let s = &b.seqs[cr.seq..cr.seq + l_seq];
    let mut it = s.chunks_exact(2);
    for p in &mut it {
        out.push((SEQ_NT16[p[0] as usize] << 4) | SEQ_NT16[p[1] as usize]);
    }
    if let [c] = it.remainder() {
        out.push(SEQ_NT16[*c as usize] << 4);
    }
    out.extend_from_slice(&b.quals[cr.seq..cr.seq + l_seq]);
    out.extend_from_slice(&b.aux[cr.aux.0..cr.aux.1]);
    if cr.rg >= 0 {
        out.extend_from_slice(b"RGZ");
        out.extend_from_slice(&ctx.rg[cr.rg as usize]);
        out.push(0);
    }
    let bs = (out.len() - st - 4) as u32;
    out[st..st + 4].copy_from_slice(&bs.to_le_bytes());
    Ok(())
}

/// SAM-Kopftext in Referenzliste und Lesegruppen zerlegen.
type RefsUndRg = (Vec<(String, u32)>, Vec<Vec<u8>>);

fn parse_sam_header(text: &[u8]) -> io::Result<RefsUndRg> {
    let mut refs = Vec::new();
    let mut rg = Vec::new();
    for line in text.split(|&c| c == b'\n') {
        let mut f = line.split(|&c| c == b'\t');
        match f.next() {
            Some(b"@SQ") => {
                let (mut sn, mut ln) = (None, None);
                for x in f {
                    if let Some(v) = x.strip_prefix(b"SN:") {
                        sn = Some(String::from_utf8_lossy(v).into_owned());
                    } else if let Some(v) = x.strip_prefix(b"LN:") {
                        ln = std::str::from_utf8(v)
                            .ok()
                            .and_then(|s| s.parse::<u32>().ok());
                    }
                }
                match (sn, ln) {
                    (Some(s), Some(l)) => refs.push((s, l)),
                    _ => return Err(kaputt("@SQ without SN or LN")),
                }
            }
            Some(b"@RG") => {
                for x in f {
                    if let Some(v) = x.strip_prefix(b"ID:") {
                        rg.push(v.to_vec());
                    }
                }
            }
            _ => {}
        }
    }
    Ok((refs, rg))
}

/// CRAM-Leser: liest Container nacheinander und liefert BAM-Datensätze.
pub struct Reader<R: Read> {
    r: R,
    pub ctx: Ctx,
    refs: Box<dyn RefSource + Send>,
    buf: Vec<u8>,
    pos: usize,
    eof: bool,
}

impl Reader<BufReader<File>> {
    /// Öffnet `path`; `reference` ist die FASTA (mit .fai), falls vorhanden.
    pub fn open(path: impl AsRef<Path>, reference: Option<&Path>) -> io::Result<Self> {
        let p = path.as_ref();
        let f = BufReader::with_capacity(1 << 20, File::open(p)?);
        let refs: Box<dyn RefSource + Send> = match reference {
            Some(r) => Box::new(Fasta::open(r)?),
            None => Box::new(NoRef),
        };
        let prefix = p
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default();
        Reader::new(f, refs, prefix.into_bytes())
    }
}

impl<R: Read> Reader<R> {
    pub fn new(mut r: R, refs: Box<dyn RefSource + Send>, prefix: Vec<u8>) -> io::Result<Self> {
        let mut def = [0u8; 26];
        r.read_exact(&mut def)
            .map_err(|_| kaputt("file header truncated"))?;
        if &def[..4] != b"CRAM" {
            return Err(fehler(
                Code::R001,
                "not a CRAM file (magic missing)".to_string(),
            ));
        }
        let (major, minor) = (def[4], def[5]);
        if major != 3 {
            return Err(nicht_unterstuetzt(&format!("CRAM version {major}.{minor}")));
        }
        let (_ch, body) =
            read_container_hdr(&mut r, major)?.ok_or_else(|| kaputt("header container missing"))?;
        let mut p = 0usize;
        let b = read_block(&body, &mut p, true)?;
        if b.ctype != FILE_HEADER {
            return Err(kaputt("first block is not a file header"));
        }
        let d = uncompress(&b)?;
        if d.len() < 4 {
            return Err(kaputt("file header too short"));
        }
        let l = i32::from_le_bytes(d[..4].try_into().unwrap());
        if l < 0 || 4 + l as usize > d.len() {
            return Err(kaputt("length of the SAM header invalid"));
        }
        let text = d[4..4 + l as usize].to_vec();
        let text = match memchr::memchr(0, &text) {
            Some(z) => text[..z].to_vec(),
            None => text,
        };
        let (hrefs, rg) = parse_sam_header(&text)?;
        let unknown_rg = if rg.last().map(|x| x == b"UNKNOWN").unwrap_or(false) {
            rg.len() as i32 - 1
        } else {
            -1
        };
        let header = Header { text, refs: hrefs };
        let ctx = Ctx {
            header,
            rg,
            unknown_rg,
            prefix,
            major,
        };
        Ok(Reader {
            r,
            ctx,
            refs,
            buf: Vec::new(),
            pos: 0,
            eof: false,
        })
    }

    pub fn header(&self) -> &Header {
        &self.ctx.header
    }

    /// Nächster Container roh (Kopf und Inhalt); `None` am Dateiende.
    pub fn next_container(&mut self) -> io::Result<Option<(ContainerHdr, Vec<u8>)>> {
        read_container_hdr(&mut self.r, self.ctx.major)
    }

    /// Nächster BAM-Datensatz (ohne `block_size`) nach `out`; `false` am Ende.
    pub fn read_record(&mut self, out: &mut Vec<u8>) -> io::Result<bool> {
        while self.pos >= self.buf.len() {
            if self.eof {
                return Ok(false);
            }
            self.buf.clear();
            self.pos = 0;
            match read_container_hdr(&mut self.r, self.ctx.major)? {
                None => self.eof = true,
                Some((ch, body)) => {
                    decode_container(&self.ctx, &ch, &body, self.refs.as_mut(), &mut self.buf)?;
                }
            }
        }
        let bs = u32::from_le_bytes(self.buf[self.pos..self.pos + 4].try_into().unwrap()) as usize;
        out.clear();
        out.extend_from_slice(&self.buf[self.pos + 4..self.pos + 4 + bs]);
        self.pos += 4 + bs;
        Ok(true)
    }
}

/// Nacharbeit je Container im Arbeitsfaden (z. B. SAM-Text formatieren).
pub type Post = Arc<dyn Fn(&Header, &[u8], &mut Vec<u8>) + Send + Sync>;

type Ergebnis = io::Result<(Vec<u8>, Vec<u8>)>;

/// Mehrfädiger CRAM-Leser: ein Faden liest Container, `threads` Fäden decodieren.
/// Die Reihenfolge der Datensätze bleibt die der Datei.
pub struct MtReader {
    pub ctx: Arc<Ctx>,
    rx: Receiver<(u64, Ergebnis)>,
    pending: BTreeMap<u64, Ergebnis>,
    next: u64,
    buf: Vec<u8>,
    pos: usize,
    done: bool,
    handles: Vec<JoinHandle<()>>,
    /// Zurückgegebene Puffer für die Arbeitsfäden (siehe [`MtReader::recycle`]).
    pool: Arc<Mutex<Vec<Vec<u8>>>>,
}

impl MtReader {
    /// Gibt einen von [`MtReader::next_batch`] gelieferten Puffer zur Wiederverwendung
    /// zurück (optional; spart frischen Speicher je Container).
    pub fn recycle(&self, v: Vec<u8>) {
        let mut p = self.pool.lock().unwrap();
        if p.len() < 16 && v.capacity() > 0 {
            p.push(v);
        }
    }

    pub fn open(
        path: impl AsRef<Path>,
        reference: Option<&Path>,
        threads: usize,
        post: Option<Post>,
    ) -> io::Result<MtReader> {
        let p = path.as_ref();
        let f = BufReader::with_capacity(1 << 20, File::open(p)?);
        let prefix = p
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default();
        let single = Reader::new(f, Box::new(NoRef), prefix.into_bytes())?;
        let threads = if threads == 0 {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1)
        } else {
            threads
        };
        let ctx = Arc::new(single.ctx);
        let mut r = single.r;
        let major = ctx.major;
        let (job_tx, job_rx) =
            sync_channel::<(u64, io::Result<(ContainerHdr, Vec<u8>)>)>(threads * 2);
        let job_rx = Arc::new(Mutex::new(job_rx));
        let (res_tx, res_rx) = sync_channel::<(u64, Ergebnis)>(threads * 2);
        let mut handles = Vec::new();
        let pool: Arc<Mutex<Vec<Vec<u8>>>> = Arc::new(Mutex::new(Vec::new()));
        handles.push(std::thread::spawn(move || {
            let mut seq = 0u64;
            loop {
                match read_container_hdr(&mut r, major) {
                    Ok(None) => break,
                    Ok(Some(c)) => {
                        if job_tx.send((seq, Ok(c))).is_err() {
                            break;
                        }
                    }
                    Err(e) => {
                        let _ = job_tx.send((seq, Err(e)));
                        break;
                    }
                }
                seq += 1;
            }
        }));
        for _ in 0..threads {
            let job_rx = Arc::clone(&job_rx);
            let res_tx = res_tx.clone();
            let ctx = Arc::clone(&ctx);
            let post = post.clone();
            let mut refs: Box<dyn RefSource + Send> = match reference {
                Some(r) => Box::new(Fasta::open(r)?),
                None => Box::new(NoRef),
            };
            // Puffer aus dem Rücklauf nehmen, sonst mit der Größe des letzten Containers
            // anlegen: spart schrittweises Wachsen und frische Speicherseiten.
            let (mut cap_bam, mut cap_extra) = (0usize, 0usize);
            let pool = Arc::clone(&pool);
            handles.push(std::thread::spawn(move || loop {
                let job = job_rx.lock().unwrap().recv();
                let Ok((seq, job)) = job else { break };
                let res = job.and_then(|(ch, body)| {
                    let nimm = |cap: usize| {
                        let mut v = pool.lock().unwrap().pop().unwrap_or_default();
                        v.clear();
                        v.reserve(cap + cap / 8);
                        v
                    };
                    let mut bam = nimm(cap_bam);
                    decode_container(&ctx, &ch, &body, refs.as_mut(), &mut bam)?;
                    cap_bam = bam.len();
                    let mut extra = Vec::new();
                    if let Some(f) = &post {
                        extra = nimm(cap_extra);
                        f(&ctx.header, &bam, &mut extra);
                        cap_extra = extra.len();
                    }
                    Ok((bam, extra))
                });
                if res_tx.send((seq, res)).is_err() {
                    break;
                }
            }));
        }
        drop(res_tx);
        Ok(MtReader {
            ctx,
            rx: res_rx,
            pending: BTreeMap::new(),
            next: 0,
            buf: Vec::new(),
            pos: 0,
            done: false,
            handles,
            pool,
        })
    }

    pub fn header(&self) -> &Header {
        &self.ctx.header
    }

    /// Nächster Container: (BAM-Datensätze mit `block_size`, Ausgabe der Nacharbeit).
    pub fn next_batch(&mut self) -> io::Result<Option<(Vec<u8>, Vec<u8>)>> {
        if self.done {
            return Ok(None);
        }
        loop {
            if let Some(r) = self.pending.remove(&self.next) {
                self.next += 1;
                return r.map(Some).inspect_err(|_| self.done = true);
            }
            match self.rx.recv() {
                Ok((seq, r)) => {
                    self.pending.insert(seq, r);
                }
                Err(_) => {
                    self.done = true;
                    for h in self.handles.drain(..) {
                        let _ = h.join();
                    }
                    return Ok(None);
                }
            }
        }
    }

    /// Nächster BAM-Datensatz (ohne `block_size`) nach `out`; `false` am Ende.
    pub fn read_record(&mut self, out: &mut Vec<u8>) -> io::Result<bool> {
        while self.pos >= self.buf.len() {
            match self.next_batch()? {
                None => return Ok(false),
                Some((b, extra)) => {
                    let alt = std::mem::replace(&mut self.buf, b);
                    self.recycle(alt);
                    self.recycle(extra);
                    self.pos = 0;
                }
            }
        }
        let bs = u32::from_le_bytes(self.buf[self.pos..self.pos + 4].try_into().unwrap()) as usize;
        out.clear();
        out.extend_from_slice(&self.buf[self.pos + 4..self.pos + 4 + bs]);
        self.pos += 4 + bs;
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itf8_ltf8() {
        let cases: [(&[u8], i32); 5] = [
            (&[0x05], 5),
            (&[0x80, 0xff], 255),
            (&[0xC1, 0x00, 0x00], 65536),
            (&[0xE1, 0, 0, 0], 1 << 24),
            (&[0xFF, 0xFF, 0xFF, 0xFF, 0x0F], -1),
        ];
        for (b, v) in cases {
            let mut p = 0;
            assert_eq!(itf8(b, &mut p).unwrap(), v);
            assert_eq!(p, b.len());
        }
        let mut p = 0;
        assert_eq!(ltf8(&[0xFF, 0, 0, 0, 0, 0, 0, 1, 0], &mut p).unwrap(), 256);
        assert_eq!(p, 9);
        let mut p = 0;
        assert_eq!(ltf8(&[0x81, 0x00], &mut p).unwrap(), 256);
        assert!(itf8(&[0xC1, 0x00], &mut 0).is_err());
    }

    /// Alle komprimierten Blöcke der Testdateien (Methode, Rohgröße, Daten).
    fn bloecke() -> Vec<(u8, usize, Vec<u8>)> {
        let mut v = Vec::new();
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cram");
        for n in ["v30", "v31", "fast", "small", "archive", "arith"] {
            let d = std::fs::read(dir.join(format!("{n}.cram"))).unwrap();
            let mut r = &d[26..];
            while let Some((_, body)) = read_container_hdr(&mut r, 3).unwrap() {
                let mut p = 0;
                while p < body.len() {
                    let b = read_block(&body, &mut p, true).unwrap();
                    if b.method != 0 {
                        v.push((b.method, b.raw_size, b.data.to_vec()));
                    }
                }
            }
        }
        v
    }

    /// Entpacker aller Methoden mit verfälschten Daten: Fehler ja, Absturz nie.
    #[test]
    fn entpacker_robust_gegen_kaputte_bloecke() {
        let bl = bloecke();
        let mut methoden = [0usize; 9];
        let mut x: u64 = 0x2545_F491_4F6C_DD1D;
        for (m, raw, data) in &bl {
            methoden[*m as usize] += 1;
            let ok = uncompress(&RawBlock {
                method: *m,
                ctype: 4,
                id: 0,
                raw_size: *raw,
                data,
            })
            .unwrap_or_else(|e| panic!("Methode {m}: {e}"));
            if *m != 8 {
                assert_eq!(ok.len(), *raw);
            }
            // GCIO_FUZZ_N: mehr Durchläufe für lange Prüfungen (Vorgabe 200).
            let runden: usize = std::env::var("GCIO_FUZZ_N")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(200);
            for k in 0..runden {
                let mut e = data.clone();
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                if e.is_empty() {
                    break;
                }
                let pos = (x as usize) % e.len();
                match k % 4 {
                    0 => e[pos] ^= 1 << (x >> 61),
                    1 => e[pos] = (x >> 32) as u8,
                    2 => e.truncate(pos),
                    _ => {
                        let q = ((x >> 20) as usize) % e.len();
                        e[pos] = 0xff;
                        e[q] = 0;
                    }
                }
                let _ = uncompress(&RawBlock {
                    method: *m,
                    ctype: 4,
                    id: 0,
                    raw_size: *raw,
                    data: &e,
                });
            }
        }
        // Jede Methode außer roh kommt in den Testdaten vor (bis auf lzma 3).
        for m in [1, 2, 4, 5, 6, 7, 8] {
            assert!(methoden[m] > 0, "Methode {m} fehlt in den Testdaten");
        }
    }
}
