//! CRAM 3.0/3.1 lesen: gleiche SAM-Zeilen wie samtools 1.19 (Testdaten ohne Referenz, no_ref=1).
//! Methoden je Datei: v30 rANS4x8, v31 rANSNx16+tok3, fast rANSNx16, small fqzcomp+bzip2+tok3,
//! archive arith+fqzcomp+tok3-arith, arith arith-o1PR+tok3-arith.

use std::io::Cursor;
use std::path::PathBuf;

use gc_io::{bam, cram};

const DATEIEN: [&str; 6] = ["v30", "v31", "fast", "small", "archive", "arith"];

fn daten(n: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/cram")
        .join(n)
}

fn als_sam(d: &[u8]) -> std::io::Result<Vec<u8>> {
    let mut r = cram::Reader::new(Cursor::new(d), Box::new(cram::NoRef), Vec::new())?;
    let h = r.header().clone();
    let mut rec = Vec::new();
    let mut out = Vec::new();
    while r.read_record(&mut rec)? {
        bam::to_sam(&h, bam::Record(&rec), &mut out);
        out.push(b'\n');
    }
    Ok(out)
}

#[test]
fn alle_varianten_wie_samtools() {
    let erwartet = std::fs::read(daten("erwartet.sam")).unwrap();
    for n in DATEIEN {
        let d = std::fs::read(daten(&format!("{n}.cram"))).unwrap();
        let sam = als_sam(&d).unwrap_or_else(|e| panic!("{n}: {e}"));
        assert!(sam == erwartet, "{n}: SAM weicht von samtools ab");
    }
}

/// Kaputte Dateien: verfälschte und abgeschnittene Bytes dürfen nie zum Absturz führen.
#[test]
fn kaputte_dateien_ohne_absturz() {
    for n in DATEIEN {
        let d = std::fs::read(daten(&format!("{n}.cram"))).unwrap();
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        for k in 0..300 {
            let mut e = d.clone();
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            // Kopf (bis ~2 KB) und Datenteil gleichermaßen treffen.
            let pos = (x as usize) % e.len();
            e[pos] ^= 1 << (k % 8);
            if k % 5 == 0 {
                e.truncate(pos.max(26));
            }
            let _ = als_sam(&e);
        }
    }
}
