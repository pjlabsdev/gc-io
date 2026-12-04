//! gc-io: Rust-Bibliothek für Genomdateien, Ersatz für htslib, bgzip, tabix und Teile von bcftools.
//!
//! - [`bgzf`]: BGZF lesen und schreiben, mehrfädig, virtuelle Offsets.
//! - [`index`]: TBI, CSI und BAI bauen, lesen und abfragen; Tabix für Textformate.
//! - [`fehler`]: stabile Fehlercodes (`GCIO-…`).

pub mod bgzf;
pub mod fehler;
pub mod index;

/// Version der Bibliothek.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod tests {
    #[test]
    fn version_gesetzt() {
        assert!(!super::VERSION.is_empty());
    }
}
