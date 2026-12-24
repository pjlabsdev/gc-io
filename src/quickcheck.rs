//! Quick check whether a file is complete, as `samtools quickcheck` (htslib 1.19): the type is
//! recognised, the header can be read and a BGZF or CRAM file ends with its end-of-file marker.
//! A file cut off during writing or copying lacks that marker. Only the start and the last bytes
//! are read, so the check takes milliseconds also for a 100 GB BAM.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::path::Path;

use crate::fehler::{fehler, Code};

/// What kind of file passed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Bam,
    Cram,
    Sam,
    VcfGz,
    Bcf,
}

/// Result of a check that passed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Check {
    pub format: Format,
    /// Number of references (`@SQ`) in the header of a BAM, CRAM or SAM; 0 for VCF and BCF.
    /// samtools quickcheck refuses a file without references unless `-u` is given.
    pub targets: usize,
}

/// CRAM 3.x end-of-file container (htslib `cram_check_EOF`; byte 8 is compared `& 0x0f`).
const CRAM3_EOF: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];
/// CRAM 2.1 end-of-file container.
const CRAM21_EOF: [u8; 30] = [
    0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
];

fn tail(f: &mut File, n: usize) -> io::Result<Option<Vec<u8>>> {
    let len = f.metadata()?.len();
    if len < n as u64 {
        return Ok(None);
    }
    f.seek(SeekFrom::Start(len - n as u64))?;
    let mut b = vec![0u8; n];
    f.read_exact(&mut b)?;
    Ok(Some(b))
}

fn sq_lines(text: &[u8]) -> usize {
    text.split(|&b| b == b'\n')
        .filter(|l| l.starts_with(b"@SQ\t"))
        .count()
}

/// Checks `path`. An error carries a stable code: B002 when a BGZF file (BAM, VCF.gz, BCF) lacks
/// its end-of-file block, R001 when a CRAM lacks its end-of-file container, Q001 when the type is
/// not recognised, and the code of the format when the header cannot be read.
pub fn check(path: impl AsRef<Path>) -> io::Result<Check> {
    let p = path.as_ref();
    let mut f = File::open(p)?;
    let mut magic = [0u8; 18];
    let n = read_up_to(&mut f, &mut magic)?;
    let m = &magic[..n];
    if m.starts_with(b"CRAM") {
        let major = *m.get(4).unwrap_or(&0);
        let minor = *m.get(5).unwrap_or(&0);
        let eof_ok = match (major, minor) {
            (0..=1, _) | (2, 0) => true, // no end-of-file container before CRAM 2.1
            (2, 1) => tail(&mut f, 30)?.is_some_and(|mut b| {
                b[8] &= 0x0f;
                b == CRAM21_EOF
            }),
            _ => tail(&mut f, 38)?.is_some_and(|mut b| {
                b[8] &= 0x0f;
                b == CRAM3_EOF
            }),
        };
        let r = crate::cram::Reader::open(p, None)?;
        let targets = r.header().refs.len();
        if !eof_ok {
            return Err(fehler(
                Code::R001,
                "CRAM ends without its end-of-file container (file truncated)".to_string(),
            ));
        }
        return Ok(Check {
            format: Format::Cram,
            targets,
        });
    }
    let bgzf = m.len() >= 16 && m[..4] == [0x1f, 0x8b, 8, 4] && &m[12..14] == b"BC";
    if bgzf {
        // End-of-file block first: a truncated file can fail anywhere after it.
        if tail(&mut f, 28)?.as_deref() != Some(&crate::bgzf::EOF_MARKER[..]) {
            return Err(fehler(
                Code::B002,
                "BGZF file ends without its end-of-file block (file truncated)".to_string(),
            ));
        }
        let mut r = crate::bgzf::Reader::new(io::BufReader::new(File::open(p)?));
        let mut start = [0u8; 16];
        let k = read_up_to(&mut r, &mut start)?;
        let start = &start[..k];
        let (format, targets) = if start.starts_with(b"BAM\x01") {
            let b = crate::bam::Reader::open(p, 1)?;
            (Format::Bam, b.header.refs.len())
        } else if start.starts_with(b"BCF\x02") {
            (Format::Bcf, 0)
        } else if start.starts_with(b"##fileformat=VCF") {
            (Format::VcfGz, 0)
        } else {
            return Err(fehler(
                Code::Q001,
                "BGZF file holds neither BAM, BCF nor VCF".to_string(),
            ));
        };
        return Ok(Check { format, targets });
    }
    if m.first() == Some(&b'@') || sam_line(p)? {
        let mut text = Vec::new();
        File::open(p)?.read_to_end(&mut text)?;
        let end = text
            .split(|&b| b == b'\n')
            .take_while(|l| l.first() == Some(&b'@'))
            .map(|l| l.len() + 1)
            .sum::<usize>()
            .min(text.len());
        return Ok(Check {
            format: Format::Sam,
            targets: sq_lines(&text[..end]),
        });
    }
    Err(fehler(
        Code::Q001,
        "not a BAM, CRAM, SAM, VCF.gz or BCF file".to_string(),
    ))
}

/// First line looks like a SAM record (at least 11 tab-separated fields).
fn sam_line(p: &Path) -> io::Result<bool> {
    let mut b = vec![0u8; 1 << 16];
    let n = read_up_to(&mut File::open(p)?, &mut b)?;
    let line = b[..n].split(|&c| c == b'\n').next().unwrap_or(&[]);
    Ok(line.iter().filter(|&&c| c == b'\t').count() >= 10 && !line.contains(&0))
}

fn read_up_to(r: &mut impl Read, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str, data: &[u8]) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("gcio-qc-{}-{name}", std::process::id()));
        std::fs::write(&p, data).unwrap();
        p
    }

    fn bam_bytes() -> Vec<u8> {
        let mut raw = b"BAM\x01".to_vec();
        let text = b"@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100\n";
        raw.extend_from_slice(&(text.len() as u32).to_le_bytes());
        raw.extend_from_slice(text);
        raw.extend_from_slice(&1u32.to_le_bytes());
        raw.extend_from_slice(&3u32.to_le_bytes());
        raw.extend_from_slice(b"c1\0");
        raw.extend_from_slice(&100u32.to_le_bytes());
        let mut w = crate::bgzf::Writer::new(Vec::new());
        std::io::Write::write_all(&mut w, &raw).unwrap();
        w.finish().unwrap()
    }

    #[test]
    fn complete_and_truncated_bam() {
        let b = bam_bytes();
        let ok = tmp("ok.bam", &b);
        assert_eq!(
            check(&ok).unwrap(),
            Check {
                format: Format::Bam,
                targets: 1
            }
        );
        let cut = tmp("cut.bam", &b[..b.len() - 28]);
        let e = check(&cut).unwrap_err();
        assert!(e.to_string().starts_with("GCIO-B002"), "{e}");
        std::fs::remove_file(ok).ok();
        std::fs::remove_file(cut).ok();
    }

    #[test]
    fn complete_and_truncated_cram() {
        let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cram/v31.cram");
        assert_eq!(check(&d).unwrap().format, Format::Cram);
        let b = std::fs::read(&d).unwrap();
        let cut = tmp("cut.cram", &b[..b.len() - 38]);
        let e = check(&cut).unwrap_err();
        assert!(e.to_string().starts_with("GCIO-R001"), "{e}");
        std::fs::remove_file(cut).ok();
    }

    #[test]
    fn vcf_sam_and_unknown() {
        let mut w = crate::bgzf::Writer::new(Vec::new());
        std::io::Write::write_all(&mut w, b"##fileformat=VCFv4.2\n#CHROM\tPOS\n").unwrap();
        let v = tmp("v.vcf.gz", &w.finish().unwrap());
        assert_eq!(check(&v).unwrap().format, Format::VcfGz);
        let s = tmp("s.sam", b"@HD\tVN:1.6\n@SQ\tSN:a\tLN:9\n@SQ\tSN:b\tLN:9\nr\t4\t*\n");
        assert_eq!(
            check(&s).unwrap(),
            Check {
                format: Format::Sam,
                targets: 2
            }
        );
        let h = tmp("h.sam", b"r\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n");
        assert_eq!(
            check(&h).unwrap(),
            Check {
                format: Format::Sam,
                targets: 0
            }
        );
        std::fs::remove_file(h).ok();
        let u = tmp("u.txt", b"hello");
        let e = check(&u).unwrap_err();
        assert!(e.to_string().starts_with("GCIO-Q001"), "{e}");
        for p in [v, s, u] {
            std::fs::remove_file(p).ok();
        }
    }
}
