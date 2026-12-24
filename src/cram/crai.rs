//! CRAI: the index of a CRAM file, built as `samtools index` (htslib 1.19 `cram_index_build`).
//!
//! One line per slice: reference id, start, span, byte offset of the container, offset of the
//! slice inside the container (its landmark) and the size of the slice in bytes. A slice with
//! reads on several references (reference id -2) gets one line per reference, from its decoded
//! reads. The lines are compressed as one gzip stream (htslib writes them with mode "wg").

use std::fs::File;
use std::io::{self, BufReader, Read, Write};
use std::path::Path;

use super::{
    decode_slice, fehler, kaputt, parse_slice_hdr, read_block, uncompress, CompHdr, Fasta, NoRef,
    RefSource, COMPRESSION_HEADER, MAPPED_SLICE,
};
use crate::fehler::Code;

/// One line of a CRAI.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Entry {
    /// Reference id (-1 for unplaced reads).
    pub ref_id: i32,
    /// First position, 1-based (0 for unplaced reads).
    pub start: i64,
    /// Number of reference bases covered.
    pub span: i64,
    /// Byte offset of the container in the file.
    pub container: u64,
    /// Offset of the slice from the end of the container header.
    pub landmark: i32,
    /// Size of the slice (header block and all its blocks) in bytes.
    pub size: i64,
}

impl Entry {
    /// The line as samtools writes it (with newline).
    pub fn line(&self) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\n",
            self.ref_id, self.start, self.span, self.container, self.landmark, self.size
        )
    }
}

/// Counts the bytes handed out, so that container offsets are known.
struct Zaehler<R> {
    r: R,
    n: u64,
}

impl<R: Read> Read for Zaehler<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.r.read(buf)?;
        self.n += n as u64;
        Ok(n)
    }
}

fn unsortiert() -> io::Error {
    fehler(Code::I002, "CRAM file is not sorted by chromosome / position".to_string())
}

/// All CRAI lines of `path`. `reference` is needed only when a slice holds reads on several
/// references and those reads need reference bases to be decoded.
pub fn entries(path: impl AsRef<Path>, reference: Option<&Path>) -> io::Result<Vec<Entry>> {
    let p = path.as_ref();
    let f = Zaehler {
        r: BufReader::with_capacity(1 << 20, File::open(p)?),
        n: 0,
    };
    let refs: Box<dyn RefSource + Send> = match reference {
        Some(r) => Box::new(Fasta::open(r)?),
        None => Box::new(NoRef),
    };
    let mut rd = super::Reader::new(f, refs, Vec::new())?;
    let crc = rd.ctx.major >= 3;
    let mut out = Vec::new();
    let mut recs = Vec::new();
    let (mut last_ref, mut last_start) = (-9i64, -9i64);
    loop {
        let cpos = rd.r.n;
        let Some((ch, body)) = rd.next_container()? else {
            break;
        };
        if ch.landmarks.is_empty() {
            continue;
        }
        let mut p = 0usize;
        let b = read_block(&body, &mut p, crc)?;
        if b.ctype != COMPRESSION_HEADER {
            return Err(kaputt("compression header missing"));
        }
        let comp = CompHdr::parse(&uncompress(&b)?)?;
        if ch.ref_id as i64 == last_ref && ch.start < last_start {
            return Err(unsortiert());
        }
        (last_ref, last_start) = (ch.ref_id as i64, ch.start);
        for (k, &lm) in ch.landmarks.iter().enumerate() {
            let st = lm as usize;
            if st >= body.len() {
                return Err(kaputt("landmark past the end of the container"));
            }
            let end = ch
                .landmarks
                .get(k + 1)
                .map(|&x| x as usize)
                .unwrap_or(body.len());
            // Size: slice header block and its blocks, as htslib reads them.
            let mut q = st;
            let hb = read_block(&body[..end], &mut q, crc)?;
            if hb.ctype != MAPPED_SLICE && hb.ctype != 3 {
                return Err(kaputt("slice header expected"));
            }
            let sh = parse_slice_hdr(&hb, rd.ctx.major)?;
            for _ in 0..sh.n_blocks {
                read_block(&body[..end], &mut q, crc)?;
            }
            let size = (q - st) as i64;
            if sh.ref_id != -2 {
                out.push(Entry {
                    ref_id: sh.ref_id,
                    start: sh.start,
                    span: sh.span,
                    container: cpos,
                    landmark: lm,
                    size,
                });
                continue;
            }
            recs.clear();
            let mut q = st;
            decode_slice(&rd.ctx, &comp, &body[..end], &mut q, rd.refs.as_mut(), &mut recs)?;
            multiref(&recs, cpos, lm, size, &mut out)?;
        }
    }
    Ok(out)
}

/// Lines of a slice with reads on several references (`cram_index_build_multiref`).
fn multiref(recs: &[u8], cpos: u64, lm: i32, size: i64, out: &mut Vec<Entry>) -> io::Result<()> {
    let (mut cur, mut cur_start, mut cur_end) = (-2i32, 0i64, i64::from(i32::MIN));
    let (mut last_ref, mut last_pos) = (-9i32, -9i64);
    let mut p = 0usize;
    while p + 4 <= recs.len() {
        let bs = u32::from_le_bytes(recs[p..p + 4].try_into().unwrap()) as usize;
        let r = recs
            .get(p + 4..p + 4 + bs)
            .filter(|r| r.len() >= 32)
            .ok_or_else(|| kaputt("decoded record truncated"))?;
        p += 4 + bs;
        let ref_id = i32::from_le_bytes(r[0..4].try_into().unwrap());
        let apos = i64::from(i32::from_le_bytes(r[4..8].try_into().unwrap())) + 1;
        let l_name = r[8] as usize;
        let n_cigar = u16::from_le_bytes(r[12..14].try_into().unwrap()) as usize;
        let flag = u16::from_le_bytes(r[14..16].try_into().unwrap());
        let mut len = 0i64;
        if flag & 4 == 0 {
            let c = r
                .get(32 + l_name..32 + l_name + 4 * n_cigar)
                .ok_or_else(|| kaputt("decoded record truncated"))?;
            for op in c.chunks_exact(4) {
                let v = u32::from_le_bytes(op.try_into().unwrap());
                if matches!(v & 15, 0 | 2 | 3 | 7 | 8) {
                    len += i64::from(v >> 4);
                }
            }
        }
        // htslib: aend = max(apos - 1 + span, apos)
        let aend = (apos - 1 + len).max(apos);
        if ref_id == last_ref && apos < last_pos {
            return Err(unsortiert());
        }
        (last_ref, last_pos) = (ref_id, apos);
        if ref_id == cur {
            cur_end = cur_end.max(aend);
            continue;
        }
        if cur != -2 {
            out.push(Entry {
                ref_id: cur,
                start: cur_start,
                span: cur_end - cur_start + 1,
                container: cpos,
                landmark: lm,
                size,
            });
        }
        (cur, cur_start, cur_end) = (ref_id, apos, aend);
    }
    if cur != -2 {
        out.push(Entry {
            ref_id: cur,
            start: cur_start,
            span: cur_end - cur_start + 1,
            container: cpos,
            landmark: lm,
            size,
        });
    }
    Ok(())
}

/// Writes the CRAI of `path` to `out` (gzip, level 6, as htslib with zlib).
pub fn write(path: impl AsRef<Path>, reference: Option<&Path>, out: impl Write) -> io::Result<()> {
    let e = entries(path, reference)?;
    let mut text = Vec::with_capacity(e.len() * 40);
    for x in &e {
        text.extend_from_slice(x.line().as_bytes());
    }
    let mut out = out;
    out.write_all(&gzip_wie_htslib(&text))?;
    out.flush()
}

/// gzip as htslib writes with mode "wg" and zlib: blocks of 0xff00 bytes, each deflated with
/// Z_PARTIAL_FLUSH, then an empty Z_FINISH; header with OS 3 (Unix), no time.
fn gzip_wie_htslib(text: &[u8]) -> Vec<u8> {
    use flate2::{Compress, Compression, FlushCompress};
    let mut z = Compress::new(Compression::new(6), false);
    let mut out = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3];
    let mut run = |inp: &[u8], flush: FlushCompress, out: &mut Vec<u8>| {
        let mut done = 0usize;
        loop {
            out.reserve(inp.len() + 1024);
            let before = z.total_in();
            z.compress_vec(&inp[done..], out, flush).expect("deflate");
            done += (z.total_in() - before) as usize;
            if done == inp.len() && out.len() < out.capacity() {
                break;
            }
        }
    };
    for c in text.chunks(crate::bgzf::BLOCK_DATA) {
        run(c, FlushCompress::Partial, &mut out);
    }
    run(&[], FlushCompress::Finish, &mut out);
    out.extend_from_slice(&crc32fast::hash(text).to_le_bytes());
    out.extend_from_slice(&(text.len() as u32).to_le_bytes());
    out
}

/// Builds `PATH.crai` next to the CRAM (written under a temporary name first).
pub fn build(path: impl AsRef<Path>, reference: Option<&Path>) -> io::Result<std::path::PathBuf> {
    let p = path.as_ref();
    let mut name = p.as_os_str().to_owned();
    name.push(".crai");
    let out = std::path::PathBuf::from(name);
    let mut tmp = out.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = std::path::PathBuf::from(tmp);
    {
        let f = io::BufWriter::new(File::create(&tmp)?);
        if let Err(e) = write(p, reference, f) {
            std::fs::remove_file(&tmp).ok();
            return Err(e);
        }
    }
    std::fs::rename(&tmp, &out)?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn data(n: &str) -> std::path::PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cram").join(n)
    }

    fn text(e: &[Entry]) -> String {
        e.iter().map(Entry::line).collect()
    }

    /// Lines as `samtools index` 1.19 writes them, one slice.
    #[test]
    fn one_slice_as_samtools() {
        let e = entries(data("v31.cram"), None).unwrap();
        assert_eq!(text(&e), "0\t97\t44480\t626\t433\t25281\n");
        let e = entries(data("v30.cram"), None).unwrap();
        assert_eq!(text(&e), "0\t97\t44480\t626\t433\t26090\n");
    }

    /// Slices with reads on several references and unplaced reads (samtools 1.19 with
    /// `multi_seq_per_slice=1`): one line per reference, from the decoded reads.
    #[test]
    fn multiref_slices_as_samtools() {
        let e = entries(data("multiref.cram"), None).unwrap();
        assert_eq!(
            text(&e),
            "0\t154\t3775\t176\t193\t1397\n1\t248\t899\t176\t193\t1397\n\
             1\t1123\t2853\t1789\t193\t1367\n2\t121\t1439\t1789\t193\t1367\n\
             2\t1658\t2229\t3372\t192\t1004\n-1\t0\t1\t3372\t192\t1004\n"
        );
    }

    /// The written index decompresses to the same lines.
    #[test]
    fn written_index_is_gzip_of_the_lines() {
        let mut out = Vec::new();
        write(data("multiref.cram"), None, &mut out).unwrap();
        let mut back = String::new();
        flate2::read::GzDecoder::new(&out[..]).read_to_string(&mut back).unwrap();
        assert_eq!(back, text(&entries(data("multiref.cram"), None).unwrap()));
        assert_eq!(&out[..4], &[0x1f, 0x8b, 8, 0]);
    }

    /// A container out of order is refused as unsorted (I002), as htslib does.
    #[test]
    fn unsorted_multiref_is_refused() {
        let mut recs = Vec::new();
        for pos in [100i32, 50] {
            let mut r = vec![0u8; 32];
            r[4..8].copy_from_slice(&pos.to_le_bytes());
            r[8] = 1;
            r[14..16].copy_from_slice(&4u16.to_le_bytes());
            r.push(0);
            recs.extend_from_slice(&(r.len() as u32).to_le_bytes());
            recs.extend_from_slice(&r);
        }
        let e = multiref(&recs, 0, 0, 0, &mut Vec::new()).unwrap_err();
        assert!(e.to_string().starts_with("GCIO-I002"), "{e}");
    }
}
