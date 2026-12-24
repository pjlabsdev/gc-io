//! Stabile Fehlercodes. Jeder Code steht mit Was, Ursache und Abhilfe in
//! `docs/manual/errors.md`; ein Test prüft das.
//!
//! Alle Fehler laufen als `std::io::Error` (Art `InvalidData` oder
//! `UnexpectedEof`), damit die Leser die Standard-Traits `Read` und `BufRead`
//! erfüllen. Die Meldung beginnt immer mit dem Code, z. B. `GCIO-B002: ...`.

use std::io;

/// Ein stabiler Fehlercode. Die Nummern werden nie umgewidmet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Code {
    /// BGZF: Blockkopf beschädigt (falsche Magie, fehlendes BC-Feld, Größe außerhalb).
    B001,
    /// BGZF: Datei endet mitten in einem Block.
    B002,
    /// BGZF: Entpacken fehlgeschlagen oder Länge passt nicht zu ISIZE.
    B003,
    /// BGZF: CRC32 des Blocks stimmt nicht.
    B004,
    /// BGZF: Virtueller Offset zeigt hinter das Blockende.
    B005,
    /// BGZF: Block lässt sich nicht in 64 KiB packen.
    B006,
    /// Index: Datei ist kein TBI/CSI/BAI oder ist beschädigt.
    I001,
    /// Index: Einträge nicht sortiert oder Chromosom nicht zusammenhängend.
    I002,
    /// Index: Region nicht lesbar (z. B. unbekanntes Chromosom, Start > Ende).
    I003,
    /// VCF: Kopf fehlt oder ist beschädigt.
    V001,
    /// VCF: Datenzeile hat zu wenige Spalten oder eine ungültige Position.
    V002,
    /// VCF: Anzahl Werte passt nicht zu Number=A/R/G (beim Aufteilen mehrallelischer Stellen).
    V003,
    /// BCF: Magie, Kopf oder Datensatz beschädigt.
    C001,
    /// BCF: Feld oder Typ nicht im Kopf deklariert.
    C002,
    /// BAM: Magie, Kopf oder Datensatz beschädigt.
    A001,
    /// FASTA/FAI: Referenz fehlt oder Index passt nicht.
    F001,
    /// CRAM: Datei beschädigt.
    R001,
    /// CRAM: MD5 der Referenz passt nicht zum Slice (falsche Referenz-FASTA).
    R002,
    /// CRAM: Version, Kodierung oder Blockmethode noch nicht unterstützt.
    R003,
    /// Quickcheck: file type not recognised (not BAM, CRAM, SAM, VCF.gz or BCF).
    Q001,
}

impl Code {
    pub const ALLE: [Code; 20] = [
        Code::B001,
        Code::B002,
        Code::B003,
        Code::B004,
        Code::B005,
        Code::B006,
        Code::I001,
        Code::I002,
        Code::I003,
        Code::V001,
        Code::V002,
        Code::V003,
        Code::C001,
        Code::C002,
        Code::A001,
        Code::F001,
        Code::R001,
        Code::R002,
        Code::R003,
        Code::Q001,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Code::B001 => "GCIO-B001",
            Code::B002 => "GCIO-B002",
            Code::B003 => "GCIO-B003",
            Code::B004 => "GCIO-B004",
            Code::B005 => "GCIO-B005",
            Code::B006 => "GCIO-B006",
            Code::I001 => "GCIO-I001",
            Code::I002 => "GCIO-I002",
            Code::I003 => "GCIO-I003",
            Code::V001 => "GCIO-V001",
            Code::V002 => "GCIO-V002",
            Code::V003 => "GCIO-V003",
            Code::C001 => "GCIO-C001",
            Code::C002 => "GCIO-C002",
            Code::A001 => "GCIO-A001",
            Code::F001 => "GCIO-F001",
            Code::R001 => "GCIO-R001",
            Code::R002 => "GCIO-R002",
            Code::R003 => "GCIO-R003",
            Code::Q001 => "GCIO-Q001",
        }
    }

    /// What happened, the cause and what to do, in English (as in `docs/manual/errors.md`).
    pub fn info(self) -> (&'static str, &'static str, &'static str) {
        match self {
            Code::B001 => ("BGZF block header damaged", "The file is not BGZF (for example plain gzip or text), or its header is destroyed", "Compress it again with `gc-io bgzip`; decompress plain gzip first"),
            Code::B002 => ("BGZF file ends inside a block", "The file is truncated (write aborted, incomplete copy)", "Create or copy the file again"),
            Code::B003 => ("Block cannot be decompressed", "Compressed data damaged or ISIZE wrong", "Create the file again; check the disk"),
            Code::B004 => ("CRC32 of a block wrong", "Bit error on the disk or during transfer", "Copy the file again; check the disk"),
            Code::B005 => ("Virtual offset points nowhere", "The index does not belong to the file (file changed after indexing)", "Build the index again"),
            Code::B006 => ("Block does not fit in 64 KiB", "Internal error while compressing", "Report it with the diagnostic package (`gc-io diag PREFIX`) to PJ Labs"),
            Code::I001 => ("Index damaged or missing", "The file is not TBI/CSI/BAI, is truncated, or the index file is missing", "Build the index again (`gc-io index`, `gc-io tabix`)"),
            Code::I002 => ("Input not sorted", "Positions decrease within a chromosome, or a chromosome comes in two parts", "Sort the input by position"),
            Code::I003 => ("Region invalid", "Unknown chromosome or start after end", "Check how the region is written (`chr1:100-200`)"),
            Code::V001 => ("VCF header missing or damaged", "No `#CHROM` line or a broken meta line", "Check the header of the file"),
            Code::V002 => ("VCF data line invalid", "Too few columns, position not a number", "Check the line named in the message"),
            Code::V003 => ("Number of values does not fit the header", "When splitting multiallelic sites (`norm -m-`) an INFO or FORMAT field with Number=A, R or G does not have as many values as the line has alleles (bcftools stops here as well)", "Check the field in the named line or write the file again with the program that made it"),
            Code::C001 => ("BCF damaged", "Wrong magic, truncated record", "Create the file again"),
            Code::C002 => ("BCF field not declared", "INFO/FORMAT/FILTER or contig missing in the header", "Add the missing header line"),
            Code::A001 => ("BAM damaged", "Wrong magic, truncated record", "Create the file again"),
            Code::F001 => ("Reference does not fit", "FASTA missing, FAI missing or not matching", "Run `gc-io faidx`, check the reference"),
            Code::R001 => ("CRAM damaged", "File truncated, CRC32 wrong or content contradictory", "Create or copy the file again"),
            Code::R002 => ("Reference does not fit the CRAM", "The FASTA is another version than the one used for writing (MD5 of a slice differs)", "Use the reference the CRAM was written with (compare `@SQ M5` in the header)"),
            Code::R003 => ("CRAM variant not supported", "Version or encoding not yet read (for example CRAM 2.x/4.0); all block methods of CRAM 3.0 and 3.1 are read", "Report version and method to PJ Labs; until then convert to BAM with another program"),
            Code::Q001 => ("File type not recognised", "The file is not BAM, CRAM, SAM, VCF.gz or BCF (for example plain gzip, FASTQ or an empty file)", "Check that the right file was given"),
        }
    }

    /// The code at the start of a message (`GCIO-B002: ...`), if there is one.
    pub fn from_message(m: &str) -> Option<Code> {
        Code::ALLE.into_iter().find(|c| m.contains(c.name()))
    }

    /// The code from its name, e.g. "GCIO-B002" or "B002".
    pub fn from_name(n: &str) -> Option<Code> {
        let n = n.trim().to_ascii_uppercase();
        Code::ALLE.into_iter().find(|c| c.name() == n || c.name()[5..] == n)
    }
}

/// Baut einen `io::Error` mit Code vorne in der Meldung.
pub fn fehler(code: Code, was: impl std::fmt::Display) -> io::Error {
    let kind = if code == Code::B002 {
        io::ErrorKind::UnexpectedEof
    } else {
        io::ErrorKind::InvalidData
    };
    io::Error::new(kind, format!("{}: {}", code.name(), was))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jeder_code_steht_im_handbuch() {
        let doku = include_str!("../docs/manual/errors.md");
        for c in Code::ALLE {
            assert!(
                doku.contains(c.name()),
                "{} missing in docs/manual/errors.md",
                c.name()
            );
        }
    }
}
