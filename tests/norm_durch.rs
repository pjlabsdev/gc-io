//! `norm` mit VCF-Ausgabe reicht Zeilen in htslib-Form unverändert durch. Gleiches Ergebnis
//! wie über den BCF-Weg (der immer kodiert und dekodiert), auch bei Zeilen, die htslib
//! umschreibt (QUAL 50.0, Ganzzahlen mit führender Null, fehlende Probenfelder, ...).

use std::io::{self, Cursor, Write};
use std::sync::{Arc, Mutex};

use gc_io::vcf::{norm, OutFmt, Reader, Writer};

#[derive(Clone, Default)]
struct Puffer(Arc<Mutex<Vec<u8>>>);

impl Write for Puffer {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(b);
        Ok(b.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

const VCF: &str = "##fileformat=VCFv4.2\n##contig=<ID=1>\n\
##FILTER=<ID=q10,Description=\"\">\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"\">\n\
##INFO=<ID=AF,Number=A,Type=Float,Description=\"\">\n\
##INFO=<ID=DB,Number=0,Type=Flag,Description=\"\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">\n\
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Float,Description=\"\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n\
1\t10\t.\tA\tC\t50\tPASS\tDP=3;AF=0.5;DB\tGT:AD\t0/1:3,4\t1|1:.\n\
1\t20\t.\tA\tC\t50.0\tPASS\tDP=03\tGT:AD\t0/1:3,4\t0/0:5,0\n\
1\t30\t.\tA\tC,G\t1e-8\tq10\tAF=0.10,0.2\tGT:AD:GQ\t0/2:1,2,3:99.0\t1/2\n\
1\t40\tx\tA\tC\t.\t.\tDB\tGT\t0/1\t./.\n\
1\t50\t.\tA\tC\t7\tPASS\t.\tGT:GQ\t0/1:30\t0/1:.\r\n\
1\t60\t.\tA\tC\t7\tPASS\t.\tGT:GQ\t00/1:30\t0|1:2.5\n";

fn lauf(fmt: OutFmt) -> Vec<u8> {
    let mut r = Reader::new(Cursor::new(VCF.as_bytes().to_vec()), 1).unwrap();
    let buf = Puffer::default();
    let mut w = Writer::new(Box::new(buf.clone()), r.header.clone(), fmt, 1, 6).unwrap();
    norm::run(&mut r, &mut w, None, true, 2).unwrap();
    w.finish().unwrap();
    let b = buf.0.lock().unwrap().clone();
    b
}

#[test]
fn durchreichen_wie_bcf_weg() {
    let vcf = lauf(OutFmt::V);
    let bcf = lauf(OutFmt::U);
    let mut r = Reader::new(Cursor::new(bcf), 1).unwrap();
    let mut l = Vec::new();
    let mut aus_bcf = Vec::new();
    while r.read_line(&mut l).unwrap() {
        aus_bcf.extend_from_slice(&l);
        aus_bcf.push(b'\n');
    }
    let text = String::from_utf8(vcf).unwrap();
    let daten: String = text
        .lines()
        .filter(|z| !z.starts_with('#'))
        .map(|z| format!("{z}\n"))
        .collect();
    assert_eq!(daten, String::from_utf8(aus_bcf).unwrap());
    // Umgeschriebene Formen kommen nicht unverändert durch.
    assert!(daten.contains("1\t20\t.\tA\tC\t50\tPASS\tDP=3\t"));
    assert!(daten.contains("\t1e-08\t"));
}
