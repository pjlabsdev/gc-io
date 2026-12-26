//! Region queries on a CRAM with its CRAI, like `samtools view x.cram chr:beg-end` (htslib 1.19).
//!
//! The CRAI names every slice with the reference stretch it covers. A query decodes only the
//! slices whose stretch overlaps the region, in file order, and passes on the reads that overlap
//! it by the same rule as a BAM query (`pos < end` and `end_pos > beg`, with `end_pos = pos + 1`
//! for reads without reference length), which is the rule of htslib's CRAM iterator.

use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use super::crai::Entry;
use super::{
    decode_slice, fehler, kaputt, read_block, read_container_hdr, uncompress, CompHdr, Fasta,
    NoRef, RefSource, COMPRESSION_HEADER,
};
use crate::bam::{Header, Record};
use crate::fehler::Code;

/// Reads a CRAI (gzip or plain text) into its lines.
pub fn read_crai(r: impl Read) -> io::Result<Vec<Entry>> {
    let mut raw = Vec::new();
    BufReader::new(r).read_to_end(&mut raw)?;
    let text = if raw.starts_with(&[0x1f, 0x8b]) {
        let mut t = Vec::new();
        flate2::read::MultiGzDecoder::new(&raw[..])
            .read_to_end(&mut t)
            .map_err(|e| fehler(Code::I001, format!("CRAI cannot be decompressed: {e}")))?;
        t
    } else {
        raw
    };
    let bad = |l: &str| fehler(Code::I001, format!("CRAI line invalid: {l}"));
    let mut out = Vec::new();
    for l in String::from_utf8_lossy(&text).lines() {
        if l.is_empty() {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != 6 {
            return Err(bad(l));
        }
        let n = |i: usize| f[i].trim().parse::<i64>().map_err(|_| bad(l));
        out.push(Entry {
            ref_id: n(0)? as i32,
            start: n(1)?,
            span: n(2)?,
            container: n(3)? as u64,
            landmark: n(4)? as i32,
            size: n(5)?,
        });
    }
    Ok(out)
}

/// A CRAM opened with its index, for region queries.
pub struct IndexedReader {
    rd: super::Reader<BufReader<File>>,
    index: Vec<Entry>,
    recs: Vec<u8>,
}

impl IndexedReader {
    /// Opens `x.cram` with `x.cram.crai` (or `x.crai`). `reference` is the FASTA the CRAM was
    /// written with; it is needed when the reads use reference bases.
    pub fn open(path: impl AsRef<Path>, reference: Option<&Path>) -> io::Result<Self> {
        let p = path.as_ref();
        let s = p.to_string_lossy();
        let cands = [format!("{s}.crai"), format!("{}.crai", s.trim_end_matches(".cram"))];
        let ip = cands
            .iter()
            .find(|c| Path::new(c).exists())
            .ok_or_else(|| fehler(Code::I001, format!("no index for {s} (build it with `gc-io index`)")))?;
        let index = read_crai(File::open(ip)?)?;
        Self::with_index(p, reference, index)
    }

    /// Like [`IndexedReader::open`] with the CRAI lines given.
    pub fn with_index(path: &Path, reference: Option<&Path>, index: Vec<Entry>) -> io::Result<Self> {
        let refs: Box<dyn RefSource + Send> = match reference {
            Some(r) => Box::new(Fasta::open(r)?),
            None => Box::new(NoRef),
        };
        let prefix = path
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default();
        let f = BufReader::with_capacity(1 << 20, File::open(path)?);
        let rd = super::Reader::new(f, refs, prefix.into_bytes())?;
        Ok(IndexedReader {
            rd,
            index,
            recs: Vec::new(),
        })
    }

    pub fn header(&self) -> &Header {
        self.rd.header()
    }

    /// Calls `f` for every read that overlaps [beg, end) on `tid` (0-based, half open), in file
    /// order.
    pub fn query(
        &mut self,
        tid: usize,
        beg: i64,
        end: i64,
        mut f: impl FnMut(Record) -> io::Result<()>,
    ) -> io::Result<()> {
        // slices whose stretch overlaps (CRAI start is 1-based, span in bases)
        let mut want: Vec<(u64, i32)> = self
            .index
            .iter()
            .filter(|e| {
                e.ref_id == tid as i32 && e.start <= end && e.start + e.span.max(1) - 1 > beg
            })
            .map(|e| (e.container, e.landmark))
            .collect();
        want.sort_unstable();
        want.dedup();
        let crc = self.rd.ctx.major >= 3;
        let mut k = 0;
        while k < want.len() {
            let cpos = want[k].0;
            self.rd.r.seek(SeekFrom::Start(cpos))?;
            let (ch, body) = read_container_hdr(&mut self.rd.r, self.rd.ctx.major)?
                .ok_or_else(|| fehler(Code::R001, "file ends before the container named by the index"))?;
            let mut p = 0usize;
            let b = read_block(&body, &mut p, crc)?;
            if b.ctype != COMPRESSION_HEADER {
                return Err(kaputt("compression header missing"));
            }
            let comp = CompHdr::parse(&uncompress(&b)?)?;
            while k < want.len() && want[k].0 == cpos {
                let lm = want[k].1;
                k += 1;
                let Some(j) = ch.landmarks.iter().position(|&x| x == lm) else {
                    return Err(fehler(Code::I001, "index names a slice the container does not have"));
                };
                let end_b = ch
                    .landmarks
                    .get(j + 1)
                    .map(|&x| x as usize)
                    .unwrap_or(body.len());
                if lm as usize >= end_b || end_b > body.len() {
                    return Err(kaputt("landmark past the end of the container"));
                }
                self.recs.clear();
                let mut q = lm as usize;
                decode_slice(
                    &self.rd.ctx,
                    &comp,
                    &body[..end_b],
                    &mut q,
                    self.rd.refs.as_mut(),
                    &mut self.recs,
                )?;
                let mut p = 0usize;
                while p + 4 <= self.recs.len() {
                    let bs = u32::from_le_bytes(self.recs[p..p + 4].try_into().unwrap()) as usize;
                    let r = Record(&self.recs[p + 4..p + 4 + bs]);
                    p += 4 + bs;
                    if r.ref_id() == tid as i32 && r.pos() < end && r.end_pos() > beg {
                        f(r)?;
                    }
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names(r: &mut IndexedReader, tid: usize, beg: i64, end: i64) -> Vec<String> {
        let mut v = Vec::new();
        r.query(tid, beg, end, |b| {
            v.push(String::from_utf8_lossy(b.read_name()).into_owned());
            Ok(())
        })
        .unwrap();
        v
    }

    /// Same reads as `samtools view multiref.cram c1:100-500` and `c2:1100-1200` (1.19), also
    /// from slices that hold several references.
    #[test]
    fn regions_as_samtools() {
        let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cram/multiref.cram");
        let idx = super::super::crai::entries(&p, None).unwrap();
        let mut r = IndexedReader::with_index(&p, None, idx).unwrap();
        let want: Vec<String> = (0..=10).map(|k| format!("r1_{k}")).collect();
        assert_eq!(names(&mut r, 0, 99, 500), want);
        assert_eq!(names(&mut r, 1, 1099, 1200), ["r2_9", "r2_10", "r2_11", "r2_12"]);
        assert_eq!(names(&mut r, 2, 0, 5000).len(), 40);
        assert!(names(&mut r, 0, 3999, 5000).is_empty());
    }

    /// A CRAI written by gc-io (gzip) and as plain text read back the same.
    #[test]
    fn crai_round_trip() {
        let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cram/multiref.cram");
        let mut gz = Vec::new();
        super::super::crai::write(&p, None, &mut gz).unwrap();
        let e = super::super::crai::entries(&p, None).unwrap();
        assert_eq!(read_crai(&gz[..]).unwrap(), e);
        let text: String = e.iter().map(Entry::line).collect();
        assert_eq!(read_crai(text.as_bytes()).unwrap(), e);
        let err = read_crai(&b"1\t2\t3\n"[..]).unwrap_err();
        assert!(err.to_string().starts_with("GCIO-I001"), "{err}");
    }
}
