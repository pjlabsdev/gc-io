# Changelog

## Unreleased

- Grundgerüst: Rust-Crate, CI für macOS, Linux und Windows, Lizenz, Zitierangaben.
- BGZF lesen und schreiben ohne fremde Genom-Bibliothek, mehrfädig, virtuelle Offsets wie htslib `bgzf_tell` (Endmarken-Folgen, leere Blöcke). GIAB HG002 (2,8 GB VCF), 4 Fäden: Entpacken 0,44 s (bgzip 1.19: 0,92 s), Packen 2,6 s (4,2 s), Datei aber 5 % größer (158,0 statt 150,2 MB; offener Hebel).
- Tabix- und CSI-Index bauen und abfragen (`gc-io tabix`): entpackt byte-gleich zu htslib 1.19 auf HG002 und 1000G chr22, je mit 1 und 4 Fäden; Bau HG002 2,4 s statt 7,9 s; 300 Zufallsregionen liefern dieselben Zeilen wie tabix.
- Stabile Fehlercodes `GCIO-…` mit Handbuchseite `docs/fehlercodes.md`.
- VCF/BCF lesen und schreiben (`gc_io::vcf`, `gc-io view`): VCF→BCF und BCF→VCF entpackt byte-gleich zu bcftools 1.19 auf HG002 und 1000G chr22 (2504 Proben). 4 Fäden: VCF→BCF chr22 26,7 s (bcftools 37,5 s), HG002 5,8 s (7,6 s); BCF→VCF chr22 14,0 s (27,9 s).
- BCF-Index wie `bcftools index` (`gc-io index`): CSI entpackt byte-gleich, HG002 0,67 s (1,57 s), chr22 1,64 s (4,18 s).
- Regionen (`view -r`) für BCF und VCF.gz: gleiche Zeilen und Reihenfolge wie bcftools (Chromosomen in Reihenfolge der Liste, Überlappungen zusammengelegt).
- Bewusste Abweichung: Fehlt einer Probe das GT-Feld, schreibt bcftools 1.19 beim Zurückwandeln "-65", gc-io schreibt ".".
- BAM roh lesen und schreiben (`gc_io::bam`): Datensätze als Bytes ab refID mit Feldzugriff ohne Dekodieren (für Genome4-Durchläufe), mehrfädig.
- BAI und CSI für BAM wie `samtools index` (`gc-io index x.bam`, `-c`): byte-gleich zu samtools 1.19 auf 1000G HG00096 chr20 (2,9 Mio Reads), 0,54 s (0,55 s).
- BAM als SAM-Text und Regionen (`gc-io view x.bam [-r ...]`): byte-gleich zu `samtools view`; noch 2x langsamer (2,1 s statt 1,0 s, Formatieren auf einem Faden).
- Index: auch platzierte unkartierte Reads gehen wie bei htslib in die lineare Liste.
- FASTA mit FAI (`gc_io::fasta`, `gc-io faidx`): FAI byte-gleich zu samtools faidx (GRCh38 chr20).
- Normalisieren wie `bcftools norm -f REF` (`gc-io norm`): links ausrichten und kürzen, Sortierpuffer wie bcftools; byte-gleich auf 6.575 künstlich rechts stehenden Indels/MNVs (chr20) und auf HG002 (4,05 Mio Zeilen, VCF und BCF). HG002 4 Fäden 6,9 s (bcftools 11,3 s); 1 Faden 23,8 s (offener Hebel: Kodieren).
