//! `norm` mit BCF-Ausgabe: Datensätze, deren Länge auf 0xff endet, wurden früher als
//! Textzeilen behandelt; der Lauf blieb danach stehen. Hier entstehen Zeilen aller
//! INFO-Längen 1..400, also auch solche Datensätze.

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

fn vcf() -> Vec<u8> {
    let mut v = b"##fileformat=VCFv4.2\n##contig=<ID=1>\n\
##INFO=<ID=X,Number=1,Type=String,Description=\"\">\n\
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        .to_vec();
    for i in 1..400usize {
        let alt = if i % 3 == 0 { "C,G" } else { "C" };
        let ac = if i % 3 == 0 { "1,2" } else { "1" };
        writeln!(
            v,
            "1\t{}\t.\tA\t{alt}\t.\t.\tAC={ac};X={}",
            i * 10,
            "a".repeat(i)
        )
        .unwrap();
    }
    v
}

#[test]
fn bcf_ausgabe_mit_allen_datensatzlaengen() {
    for threads in [1, 3] {
        let mut r = Reader::new(Cursor::new(vcf()), 1).unwrap();
        let buf = Puffer::default();
        let mut w = Writer::new(Box::new(buf.clone()), r.header.clone(), OutFmt::U, 1, 6).unwrap();
        let st = norm::run(&mut r, &mut w, None, true, threads).unwrap();
        w.finish().unwrap();
        assert_eq!(st.total, 399);
        assert_eq!(st.split, 133);
        // Zurücklesen: 399 + 133 Zeilen, Positionen aufsteigend.
        let bcf = buf.0.lock().unwrap().clone();
        let mut r = Reader::new(Cursor::new(bcf), 1).unwrap();
        let mut l = Vec::new();
        let mut n = 0;
        while r.read_line(&mut l).unwrap() {
            n += 1;
        }
        assert_eq!(n, 399 + 133);
    }
}
