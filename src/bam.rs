//! BAM roh lesen und schreiben, BAI/CSI bauen, Bereiche abfragen.
//!
//! Datensätze werden nicht dekodiert: [`Reader::read_record`] liefert die Bytes ab
//! `refID` (ohne `block_size`), [`Record`] liest Felder direkt daraus. So können
//! Durchläufe (Genome4 fq2bam, bam-bericht) ohne Umweg über Strukturen arbeiten.

use std::fs::File;
use std::io::{self, BufReader, Read, Seek, Write};
use std::path::Path;

use crate::bgzf;
use crate::fehler::{fehler, Code};
use crate::index::{Format, Index};

/// Kopf einer BAM: Text Byte für Byte und die Referenzliste.
#[derive(Clone, Debug, Default)]
pub struct Header {
    pub text: Vec<u8>,
    pub refs: Vec<(String, u32)>,
}

impl Header {
    pub fn ref_id(&self, name: &str) -> Option<usize> {
        self.refs.iter().position(|(n, _)| n == name)
    }

    pub fn to_bytes(&self) -> Vec<u8> {
        let mut o = Vec::with_capacity(self.text.len() + 64);
        o.extend_from_slice(b"BAM\x01");
        o.extend_from_slice(&(self.text.len() as i32).to_le_bytes());
        o.extend_from_slice(&self.text);
        o.extend_from_slice(&(self.refs.len() as i32).to_le_bytes());
        for (n, l) in &self.refs {
            o.extend_from_slice(&((n.len() + 1) as i32).to_le_bytes());
            o.extend_from_slice(n.as_bytes());
            o.push(0);
            o.extend_from_slice(&l.to_le_bytes());
        }
        o
    }
}

fn read_header<R: Read>(r: &mut R) -> io::Result<Header> {
    let mut m = [0u8; 4];
    r.read_exact(&mut m)?;
    if &m != b"BAM\x01" {
        return Err(fehler(Code::A001, "no BAM magic"));
    }
    let lt = read_i32(r)?;
    if !(0..1 << 30).contains(&lt) {
        return Err(fehler(Code::A001, "header text length invalid"));
    }
    let mut text = vec![0u8; lt as usize];
    r.read_exact(&mut text)?;
    let n = read_i32(r)?;
    if !(0..1 << 24).contains(&n) {
        return Err(fehler(Code::A001, "reference count invalid"));
    }
    let mut refs = Vec::with_capacity(n as usize);
    for _ in 0..n {
        let l = read_i32(r)?;
        if !(1..1 << 16).contains(&l) {
            return Err(fehler(Code::A001, "reference name invalid"));
        }
        let mut nm = vec![0u8; l as usize];
        r.read_exact(&mut nm)?;
        nm.pop();
        let len = read_i32(r)? as u32;
        refs.push((String::from_utf8_lossy(&nm).into_owned(), len));
    }
    Ok(Header { text, refs })
}

fn read_i32<R: Read>(r: &mut R) -> io::Result<i32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(i32::from_le_bytes(b))
}

/// Liest einen Datensatz (ohne `block_size`) nach `out`. `false` am Ende.
fn read_raw<R: Read>(r: &mut R, out: &mut Vec<u8>) -> io::Result<bool> {
    let mut b = [0u8; 4];
    let mut got = 0;
    while got < 4 {
        let n = r.read(&mut b[got..])?;
        if n == 0 {
            if got == 0 {
                return Ok(false);
            }
            return Err(fehler(Code::A001, "record truncated"));
        }
        got += n;
    }
    let bs = i32::from_le_bytes(b);
    if !(32..1 << 28).contains(&bs) {
        return Err(fehler(Code::A001, format!("block_size {bs} invalid")));
    }
    out.clear();
    out.resize(bs as usize, 0);
    // Only the bare end of the input means a cut record. A read error of the disk or a damaged
    // block keeps its own message: "record truncated" hid them all.
    r.read_exact(out).map_err(|e| {
        if e.kind() == io::ErrorKind::UnexpectedEof && !e.to_string().starts_with("GCIO-") {
            fehler(Code::A001, "record truncated")
        } else {
            e
        }
    })?;
    let l_name = out[8] as usize;
    let n_cigar = u16::from_le_bytes([out[12], out[13]]) as usize;
    let l_seq = i32::from_le_bytes(out[16..20].try_into().unwrap());
    if l_seq < 0
        || 32 + l_name + 4 * n_cigar + (l_seq as usize).div_ceil(2) + l_seq as usize > out.len()
    {
        return Err(fehler(Code::A001, "field lengths do not fit block_size"));
    }
    Ok(true)
}

/// Sicht auf einen rohen Datensatz.
#[derive(Clone, Copy)]
pub struct Record<'a>(pub &'a [u8]);

impl<'a> Record<'a> {
    #[inline]
    fn i32_at(&self, o: usize) -> i32 {
        i32::from_le_bytes(self.0[o..o + 4].try_into().unwrap())
    }
    pub fn ref_id(&self) -> i32 {
        self.i32_at(0)
    }
    /// 0-basiert
    pub fn pos(&self) -> i64 {
        self.i32_at(4) as i64
    }
    pub fn l_read_name(&self) -> usize {
        self.0[8] as usize
    }
    pub fn mapq(&self) -> u8 {
        self.0[9]
    }
    pub fn bin(&self) -> u16 {
        u16::from_le_bytes([self.0[10], self.0[11]])
    }
    pub fn n_cigar(&self) -> usize {
        u16::from_le_bytes([self.0[12], self.0[13]]) as usize
    }
    pub fn flag(&self) -> u16 {
        u16::from_le_bytes([self.0[14], self.0[15]])
    }
    pub fn l_seq(&self) -> usize {
        self.i32_at(16) as usize
    }
    pub fn mate_ref_id(&self) -> i32 {
        self.i32_at(20)
    }
    pub fn mate_pos(&self) -> i64 {
        self.i32_at(24) as i64
    }
    pub fn tlen(&self) -> i32 {
        self.i32_at(28)
    }
    pub fn read_name(&self) -> &'a [u8] {
        let l = self.l_read_name();
        &self.0[32..32 + l.saturating_sub(1)]
    }
    /// CIGAR als (Länge << 4 | Op).
    pub fn cigar(&self) -> impl Iterator<Item = u32> + 'a {
        let s = 32 + self.l_read_name();
        let n = self.n_cigar();
        let b = self.0;
        (0..n).map(move |i| u32::from_le_bytes(b[s + 4 * i..s + 4 * i + 4].try_into().unwrap()))
    }
    /// Länge auf der Referenz (M, D, N, =, X).
    pub fn ref_len(&self) -> i64 {
        self.cigar()
            .filter(|c| matches!(c & 0xf, 0 | 2 | 3 | 7 | 8))
            .map(|c| (c >> 4) as i64)
            .sum()
    }
    /// Ende wie htslib `bam_endpos` (unkartiert oder ohne Referenzlänge: pos + 1).
    pub fn end_pos(&self) -> i64 {
        let rl = if self.flag() & 4 != 0 {
            0
        } else {
            self.ref_len()
        };
        self.pos() + if rl == 0 { 1 } else { rl }
    }
    fn seq_off(&self) -> usize {
        32 + self.l_read_name() + 4 * self.n_cigar()
    }
    /// Sequenz 4-Bit gepackt.
    pub fn seq_packed(&self) -> &'a [u8] {
        let s = self.seq_off();
        &self.0[s..s + self.l_seq().div_ceil(2)]
    }
    pub fn qual(&self) -> &'a [u8] {
        let s = self.seq_off() + self.l_seq().div_ceil(2);
        &self.0[s..s + self.l_seq()]
    }
    pub fn aux(&self) -> &'a [u8] {
        let s = self.seq_off() + self.l_seq().div_ceil(2) + self.l_seq();
        &self.0[s..]
    }
    /// Sequenz als Buchstaben.
    pub fn seq(&self) -> Vec<u8> {
        const T: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
        let p = self.seq_packed();
        (0..self.l_seq())
            .map(|i| T[((p[i / 2] >> (if i % 2 == 0 { 4 } else { 0 })) & 0xf) as usize])
            .collect()
    }
}

/// Liest eine BAM gestreamt (mehrfädig entpackt).
pub struct Reader {
    r: bgzf::MtReader,
    pub header: Header,
    /// Virtueller Offset nach dem Kopf.
    pub header_end: u64,
}

impl Reader {
    pub fn open(path: impl AsRef<Path>, threads: usize) -> io::Result<Reader> {
        Self::new(
            BufReader::with_capacity(1 << 20, File::open(path)?),
            threads,
        )
    }

    pub fn new<R: Read + Send + 'static>(inner: R, threads: usize) -> io::Result<Reader> {
        let mut r = bgzf::MtReader::new(inner, threads);
        let header = read_header(&mut r)?;
        let header_end = r.virtual_position();
        Ok(Reader {
            r,
            header,
            header_end,
        })
    }

    /// Nächster Datensatz (Bytes ab refID). `false` am Ende.
    pub fn read_record(&mut self, out: &mut Vec<u8>) -> io::Result<bool> {
        read_raw(&mut self.r, out)
    }

    pub fn virtual_position(&self) -> u64 {
        self.r.virtual_position()
    }
}

/// Schreibt eine BAM (mehrfädig gepackt).
pub struct Writer<W: Write + Send + 'static> {
    w: Option<bgzf::MtWriter<W>>,
}

impl<W: Write + Send + 'static> Writer<W> {
    pub fn new(inner: W, header: &Header, threads: usize, level: u32) -> io::Result<Self> {
        let mut w = bgzf::MtWriter::new(inner, threads, level);
        w.write_all(&header.to_bytes())?;
        // samtools schließt den Kopf mit einem eigenen Block ab.
        w.flush_block()?;
        Ok(Writer { w: Some(w) })
    }

    /// Schreibt einen Datensatz (Bytes ab refID).
    pub fn write_record(&mut self, rec: &[u8]) -> io::Result<()> {
        let w = self.w.as_mut().unwrap();
        w.write_all(&(rec.len() as i32).to_le_bytes())?;
        w.write_all(rec)
    }

    pub fn finish(mut self) -> io::Result<W> {
        self.w.take().unwrap().finish()
    }
}

impl Writer<io::BufWriter<File>> {
    pub fn create(path: impl AsRef<Path>, header: &Header, threads: usize) -> io::Result<Self> {
        Self::new(
            io::BufWriter::with_capacity(1 << 20, File::create(path)?),
            header,
            threads,
            bgzf::DEFAULT_LEVEL,
        )
    }
}

/// Baut BAI (`min_shift == 0`) oder CSI wie `samtools index`.
pub fn build_index(path: impl AsRef<Path>, min_shift: u32, threads: usize) -> io::Result<Index> {
    let mut r = Reader::open(path, threads)?;
    let (fmt, ms, nl) = if min_shift == 0 {
        (Format::Bai, 14, 5)
    } else {
        let max = r.header.refs.iter().map(|x| x.1 as u64).max().unwrap_or(0);
        (
            Format::Csi,
            min_shift,
            crate::vcf::csi_levels(min_shift, max),
        )
    };
    let mut idx = Index::new(fmt, r.header.refs.len(), r.header_end, ms, nl);
    let mut rec = Vec::new();
    while r.read_record(&mut rec)? {
        let b = Record(&rec);
        idx.push(
            b.ref_id(),
            b.pos(),
            b.end_pos(),
            r.virtual_position(),
            b.flag() & 4 == 0,
        )?;
    }
    idx.finish(r.virtual_position());
    Ok(idx)
}

/// Indizierte BAM: Bereiche abfragen.
pub struct IndexedReader<R> {
    rd: bgzf::Reader<R>,
    pub header: Header,
    pub index: Index,
    rec: Vec<u8>,
}

impl IndexedReader<BufReader<File>> {
    /// Öffnet `x.bam` mit `x.bam.bai`, `x.bai` oder `x.bam.csi`.
    pub fn open(path: impl AsRef<Path>) -> io::Result<Self> {
        let p = path.as_ref();
        let s = p.to_string_lossy();
        let cands = [
            format!("{s}.bai"),
            format!("{}.bai", s.trim_end_matches(".bam")),
            format!("{s}.csi"),
        ];
        let ip = cands
            .iter()
            .find(|c| Path::new(c).exists())
            .ok_or_else(|| fehler(Code::I001, format!("no index for {s}")))?;
        let index = Index::read(File::open(ip)?)?;
        Self::with_index(BufReader::with_capacity(1 << 16, File::open(p)?), index)
    }
}

impl<R: Read + Seek> IndexedReader<R> {
    pub fn with_index(inner: R, index: Index) -> io::Result<Self> {
        let mut rd = bgzf::Reader::new(inner);
        let header = read_header(&mut rd)?;
        Ok(IndexedReader {
            rd,
            header,
            index,
            rec: Vec::new(),
        })
    }

    /// Ruft `f` für jeden Datensatz auf, der [beg, end) auf `tid` überlappt.
    pub fn query(
        &mut self,
        tid: usize,
        beg: i64,
        end: i64,
        mut f: impl FnMut(Record) -> io::Result<()>,
    ) -> io::Result<()> {
        for c in self.index.query(tid, beg, end) {
            self.rd.seek_virtual(c.beg)?;
            while self.rd.virtual_position() < c.end {
                if !read_raw(&mut self.rd, &mut self.rec)? {
                    // cut exactly between two blocks: fewer reads must not pass as all of them
                    if c.end > self.rd.file_position() << 16 {
                        return Err(fehler(
                            Code::B002,
                            "file ends before the place named by the index",
                        ));
                    }
                    break;
                }
                let b = Record(&self.rec);
                if b.ref_id() != tid as i32 || b.pos() >= end {
                    break;
                }
                if b.end_pos() > beg {
                    f(b)?;
                }
            }
        }
        Ok(())
    }
}

const SEQ_PAIRS: [[u8; 2]; 256] = {
    const T: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    let mut t = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [T[i >> 4], T[i & 15]];
        i += 1;
    }
    t
};

/// Ganze Zahl als Dezimaltext anhängen (ohne `fmt`).
#[inline]
pub(crate) fn push_int(out: &mut Vec<u8>, v: i64) {
    let mut t = [0u8; 20];
    let mut i = 20;
    let mut x = v.unsigned_abs();
    loop {
        i -= 1;
        t[i] = b'0' + (x % 10) as u8;
        x /= 10;
        if x == 0 {
            break;
        }
    }
    if v < 0 {
        out.push(b'-');
    }
    out.extend_from_slice(&t[i..]);
}

/// Formatiert einen Datensatz als SAM-Zeile wie `samtools view` (ohne Zeilenende).
pub fn to_sam(h: &Header, b: Record, out: &mut Vec<u8>) {
    use std::io::Write as _;
    let name = |t: i32| -> &str {
        if t < 0 {
            "*"
        } else {
            h.refs.get(t as usize).map(|x| x.0.as_str()).unwrap_or("*")
        }
    };
    let rn = b.read_name();
    out.extend_from_slice(if rn.is_empty() { b"*" } else { rn });
    out.push(b'\t');
    push_int(out, b.flag() as i64);
    out.push(b'\t');
    out.extend_from_slice(name(b.ref_id()).as_bytes());
    out.push(b'\t');
    push_int(out, b.pos() + 1);
    out.push(b'\t');
    push_int(out, b.mapq() as i64);
    out.push(b'\t');
    if b.n_cigar() == 0 {
        out.push(b'*');
    } else {
        for c in b.cigar() {
            push_int(out, (c >> 4) as i64);
            out.push(b"MIDNSHP=X???????"[(c & 0xf) as usize]);
        }
    }
    out.push(b'\t');
    let mr = b.mate_ref_id();
    if mr < 0 {
        out.push(b'*');
    } else if mr == b.ref_id() {
        out.push(b'=');
    } else {
        out.extend_from_slice(name(mr).as_bytes());
    }
    out.push(b'\t');
    push_int(out, b.mate_pos() + 1);
    out.push(b'\t');
    push_int(out, b.tlen() as i64);
    out.push(b'\t');
    let n = b.l_seq();
    if n == 0 {
        out.push(b'*');
    } else {
        let p = b.seq_packed();
        let st = out.len();
        out.resize(st + n, 0);
        let o = &mut out[st..];
        for (k, &byte) in p[..n / 2].iter().enumerate() {
            let t = &SEQ_PAIRS[byte as usize];
            o[2 * k] = t[0];
            o[2 * k + 1] = t[1];
        }
        if n % 2 == 1 {
            o[n - 1] = SEQ_PAIRS[p[n / 2] as usize][0];
        }
    }
    out.push(b'\t');
    let q = b.qual();
    if q.is_empty() || q[0] == 0xff {
        out.push(b'*');
    } else {
        let st = out.len();
        out.extend_from_slice(q);
        for x in &mut out[st..] {
            *x = x.wrapping_add(33);
        }
    }
    let a = b.aux();
    let mut p = 0;
    while p + 3 <= a.len() {
        out.push(b'\t');
        out.extend_from_slice(&a[p..p + 2]);
        out.push(b':');
        let t = a[p + 2];
        p += 3;
        let rd_i = |p: usize, t: u8| -> (i64, usize) {
            match t {
                b'c' => (a[p] as i8 as i64, 1),
                b'C' => (a[p] as i64, 1),
                b's' => (i16::from_le_bytes([a[p], a[p + 1]]) as i64, 2),
                b'S' => (u16::from_le_bytes([a[p], a[p + 1]]) as i64, 2),
                b'i' => (
                    i32::from_le_bytes(a[p..p + 4].try_into().unwrap()) as i64,
                    4,
                ),
                b'I' => (
                    u32::from_le_bytes(a[p..p + 4].try_into().unwrap()) as i64,
                    4,
                ),
                _ => (0, 0),
            }
        };
        match t {
            b'A' => {
                out.extend_from_slice(b"A:");
                out.push(a[p]);
                p += 1;
            }
            b'c' | b'C' | b's' | b'S' | b'i' | b'I' => {
                let (v, n) = rd_i(p, t);
                out.extend_from_slice(b"i:");
                push_int(out, v);
                p += n;
            }
            b'f' => {
                let v = f32::from_le_bytes(a[p..p + 4].try_into().unwrap());
                out.extend_from_slice(b"f:");
                crate::vcf::bcf::fmt_g(out, v);
                p += 4;
            }
            b'Z' | b'H' => {
                out.push(t);
                out.push(b':');
                let e = a[p..]
                    .iter()
                    .position(|&c| c == 0)
                    .map(|x| p + x)
                    .unwrap_or(a.len());
                out.extend_from_slice(&a[p..e]);
                p = e + 1;
            }
            b'B' => {
                let st = a[p];
                let n = u32::from_le_bytes(a[p + 1..p + 5].try_into().unwrap()) as usize;
                p += 5;
                let _ = write!(out, "B:{}", st as char);
                for _ in 0..n {
                    out.push(b',');
                    if st == b'f' {
                        let v = f32::from_le_bytes(a[p..p + 4].try_into().unwrap());
                        crate::vcf::bcf::fmt_g(out, v);
                        p += 4;
                    } else {
                        let (v, k) = rd_i(p, st);
                        push_int(out, v);
                        p += k;
                    }
                }
            }
            _ => break,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(tid: i32, pos: i32, flag: u16, cigar: &[u32], seq: &[u8]) -> Vec<u8> {
        let mut o = Vec::new();
        let name = b"r1\0";
        o.extend_from_slice(&tid.to_le_bytes());
        o.extend_from_slice(&pos.to_le_bytes());
        o.push(name.len() as u8);
        o.push(60);
        o.extend_from_slice(&0u16.to_le_bytes());
        o.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        o.extend_from_slice(&flag.to_le_bytes());
        o.extend_from_slice(&(seq.len() as i32).to_le_bytes());
        o.extend_from_slice(&(-1i32).to_le_bytes());
        o.extend_from_slice(&(-1i32).to_le_bytes());
        o.extend_from_slice(&0i32.to_le_bytes());
        o.extend_from_slice(name);
        for c in cigar {
            o.extend_from_slice(&c.to_le_bytes());
        }
        let code = |c: u8| b"=ACMGRSVTWYHKDBN".iter().position(|&x| x == c).unwrap() as u8;
        for ch in seq.chunks(2) {
            o.push(code(ch[0]) << 4 | ch.get(1).map(|&c| code(c)).unwrap_or(0));
        }
        o.extend(std::iter::repeat_n(30u8, seq.len()));
        o
    }

    #[test]
    fn rundreise_und_felder() {
        let h = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n".to_vec(),
            refs: vec![("chr1".into(), 1000)],
        };
        let r1 = rec(0, 10, 0, &[(5 << 4), (2 << 4) | 2], b"ACGTA");
        let r2 = rec(-1, -1, 4, &[], b"NNN");
        let mut w = Writer::new(Vec::new(), &h, 2, 6).unwrap();
        w.write_record(&r1).unwrap();
        w.write_record(&r2).unwrap();
        let bytes = w.finish().unwrap();
        let mut r = Reader::new(std::io::Cursor::new(bytes), 2).unwrap();
        assert_eq!(r.header.refs, h.refs);
        let mut b = Vec::new();
        assert!(r.read_record(&mut b).unwrap());
        assert_eq!(b, r1);
        let x = Record(&b);
        assert_eq!((x.pos(), x.end_pos(), x.read_name()), (10, 17, &b"r1"[..]));
        assert_eq!(x.seq(), b"ACGTA");
        assert!(r.read_record(&mut b).unwrap());
        assert_eq!(b, r2);
        assert!(!r.read_record(&mut b).unwrap());
    }

    #[test]
    fn kaputte_bam() {
        let e = Reader::new(std::io::Cursor::new(vec![0u8; 40]), 1)
            .err()
            .unwrap();
        assert!(e.to_string().starts_with("GCIO-B001"), "{e}");
    }

    /// A file in memory whose reads fail from byte `bad` on.
    struct Failing(io::Cursor<Vec<u8>>, u64);
    impl Read for Failing {
        fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
            let left = self.1.saturating_sub(self.0.position()) as usize;
            if left == 0 {
                return Err(io::Error::other("disk gone"));
            }
            let n = out.len().min(left);
            self.0.read(&mut out[..n])
        }
    }
    impl Seek for Failing {
        fn seek(&mut self, p: io::SeekFrom) -> io::Result<u64> {
            self.0.seek(p)
        }
    }

    #[test]
    fn read_errors_keep_their_cause() {
        let h = Header {
            text: b"@HD\tVN:1.6\tSO:coordinate\n".to_vec(),
            refs: vec![("chr1".into(), 100_000)],
        };
        let mut w = Writer::new(Vec::new(), &h, 1, 6).unwrap();
        // records of varying content, so that the file has many blocks and records across them
        let mut x = 1u32;
        for i in 0..6000 {
            let s: Vec<u8> = (0..101)
                .map(|_| {
                    x = x.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    b"ACGT"[(x >> 30) as usize]
                })
                .collect();
            w.write_record(&rec(0, i * 10, 0, &[101 << 4], &s)).unwrap();
        }
        let bytes = w.finish().unwrap();
        let p = std::env::temp_dir().join(format!("gcio_cause_{}.bam", std::process::id()));
        std::fs::write(&p, &bytes).unwrap();
        let index = || build_index(&p, 0, 1).unwrap();
        let run = |r: Failing| {
            let mut n = 0;
            let mut rd = IndexedReader::with_index(r, index()).unwrap();
            rd.query(0, 0, 100_000, |_| {
                n += 1;
                Ok(())
            })
            .map(|_| n)
            .map_err(|e| e.to_string())
        };
        assert_eq!(run(Failing(io::Cursor::new(bytes.clone()), u64::MAX)), Ok(6000));
        // starts of the blocks
        let mut at = vec![0usize];
        while *at.last().unwrap() < bytes.len() {
            let a = *at.last().unwrap();
            at.push(a + u16::from_le_bytes([bytes[a + 16], bytes[a + 17]]) as usize + 1);
        }
        let mid = at[at.len() / 2];
        for bad in [mid, mid + 100] {
            assert_eq!(run(Failing(io::Cursor::new(bytes.clone()), bad as u64)), Err("disk gone".into()));
        }
        // cut inside a block, and exactly between two blocks
        assert!(run(Failing(io::Cursor::new(bytes[..mid + 100].to_vec()), u64::MAX)).unwrap_err().starts_with("GCIO-B002"));
        for k in 2..at.len() - 2 {
            let e = run(Failing(io::Cursor::new(bytes[..at[k]].to_vec()), u64::MAX)).unwrap_err();
            assert!(e.starts_with("GCIO-A001: record truncated") || e.starts_with("GCIO-B002"), "{e}");
        }
        // a damaged block
        let mut broken = bytes.clone();
        broken[mid + 200] ^= 0xff;
        let e = run(Failing(io::Cursor::new(broken), u64::MAX)).unwrap_err();
        assert!(e.starts_with("GCIO-B003") || e.starts_with("GCIO-B004"), "{e}");
        std::fs::remove_file(&p).unwrap();
    }
}
