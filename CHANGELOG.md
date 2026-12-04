# Changelog

## Unreleased

- Grundgerüst: Rust-Crate, CI für macOS, Linux und Windows, Lizenz, Zitierangaben.
- BGZF lesen und schreiben ohne fremde Genom-Bibliothek, mehrfädig, virtuelle Offsets wie htslib `bgzf_tell` (Endmarken-Folgen, leere Blöcke). GIAB HG002 (2,8 GB VCF), 4 Fäden: Entpacken 0,44 s (bgzip 1.19: 0,92 s), Packen 2,6 s (4,2 s), Datei aber 5 % größer (158,0 statt 150,2 MB; offener Hebel).
- Tabix- und CSI-Index bauen und abfragen (`gc-io tabix`): entpackt byte-gleich zu htslib 1.19 auf HG002 und 1000G chr22, je mit 1 und 4 Fäden; Bau HG002 2,4 s statt 7,9 s; 300 Zufallsregionen liefern dieselben Zeilen wie tabix.
- Stabile Fehlercodes `GCIO-…` mit Handbuchseite `docs/fehlercodes.md`.
