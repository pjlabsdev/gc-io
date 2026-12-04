//! gc-io: Rust-Bibliothek für Genomdateien: BGZF, BAM, CRAM, VCF, Tabix und CSI, schneller als htslib.
//!
//! Grundgerüst. Die Bausteine entstehen zuerst in Genome 4 (pjlabsdev/Genome4)
//! und werden hierher ausgegliedert, sobald sie gegen ihr Original gemessen sind.

/// Version der Bibliothek.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod tests {
    #[test]
    fn version_gesetzt() {
        assert!(!super::VERSION.is_empty());
    }
}
