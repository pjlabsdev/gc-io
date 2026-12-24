//! gc-io: Rust-Bibliothek für Genomdateien, Ersatz für htslib, bgzip, tabix und Teile von bcftools.
//!
//! - [`bam`]: BAM roh lesen und schreiben, BAI/CSI, Bereiche, SAM-Text.
//! - [`bgzf`]: BGZF lesen und schreiben, mehrfädig, virtuelle Offsets.
//! - [`index`]: TBI, CSI und BAI bauen, lesen und abfragen; Tabix für Textformate.
//! - [`cram`]: CRAM 3.0 lesen (Referenz aus FASTA), Datensätze als BAM.
//! - [`vcf`]: VCF, VCF.gz und BCF lesen und schreiben, BCF-Index.
//! - [`fasta`]: FASTA mit FAI-Index.
//! - [`fehler`]: stabile Fehlercodes (`GCIO-…`).

pub mod bam;
pub mod bgzf;
pub mod cram;
pub mod crc;
pub mod fasta;
pub mod fehler;
pub mod index;
pub mod inflate;
pub mod quickcheck;
pub mod vcf;

/// Version der Bibliothek.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod tests {
    #[test]
    fn version_gesetzt() {
        assert!(!super::VERSION.is_empty());
    }
}
