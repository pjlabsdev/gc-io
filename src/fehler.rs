//! Stabile Fehlercodes. Jeder Code steht mit Was, Ursache und Abhilfe in
//! `docs/fehlercodes.md`; ein Test prüft das.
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
}

impl Code {
    pub const ALLE: [Code; 19] = [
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
        }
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
        let doku = include_str!("../docs/fehlercodes.md");
        for c in Code::ALLE {
            assert!(
                doku.contains(c.name()),
                "{} fehlt in docs/fehlercodes.md",
                c.name()
            );
        }
    }
}
