# gc-io

Rust-Bibliothek für Genomdateien: BGZF, BAM, CRAM, VCF, Tabix und CSI, schneller als htslib.

Teil von PJ Labs: Jedes externe Werkzeug der Genom-Auswertung wird durch ein eigenes Tool ersetzt, komplett in Rust, schneller und genauer als das Original, gemessen an einer vom Original unabhängigen Wahrheit.

**Ersetzt:** htslib, bgzip, tabix

## Stand

In Entwicklung. Die Verfahren entstehen zuerst in Genome 4 und werden hierher ausgegliedert, sobald sie gegen ihr Original gemessen sind.

## Plan

- BGZF lesen und schreiben, mehrfädig
- BAM lesen und schreiben, CRAM 3.0 und 3.1 lesen (alle Codecs, byte-gleich zu samtools 1.19)
- VCF/BCF, Tabix- und CSI-Index
- Messung byte-gleich zu htslib, Tempo gegen samtools/bgzip

## Lizenz

MIT. Research use only.
