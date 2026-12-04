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
- CRAM 3.0 lesen (`gc-io view x.cram -T ref.fa`): Container, Slices, alle CRAM-3.0-Kodierungen, gzip und rANS 4x8, Referenz-MD5-Prüfung, MD/NM-Rückbau und TLEN wie htslib. 1000G NA12878 chr20:30–32 Mb (970.000 Lesungen, 97 Container) byte-gleich zu `samtools view` 1.19; sieben Testvarianten (eingebettete Referenz, ohne Referenz, MD/NM gespeichert, Namen verworfen, kleine Slices, mehrere Referenzen je Slice, chr21-Fehlpaarungen, N-Bereich, unkartierte Lesungen) ebenfalls byte-gleich. Tempo bis SAM, 4 Fäden: 0,58–0,65 s (samtools 0,70–0,75 s), Rechenzeit 1,8 s (2,0 s). Ein Faden langsamer: 2,2 s gegen 1,8 s.
- CRAM-Blöcke mit bzip2 und lzma (xz) entpacken, mit reinen Rust-Crates bzip2-rs 0.1.2 und lzma-rs 0.3.0 . Testdatei mit `use_bzip2=1,use_lzma=1` byte-gleich zu samtools.
- SAM-Text schneller (eigene Zahlenausgabe, Sequenz paarweise): BAM→SAM 970.000 Lesungen 0,78 s (samtools 0,98 s).
- CRAM 3.1 lesen: rANS-Nx16 (alle Schalter: Ordnung 0/1, 32 Zustände, STRIPE, PACK, RLE, CAT), adaptiver arithmetischer Kodierer, fqzcomp-Qualitäten und Namens-Tokenisierer tok3 (rANS und arith), Nachbau von htscodecs 1.6. NA12878 chr20 (970.000 Lesungen) als 3.1 `normal` und `archive` byte-gleich zu `samtools view` 1.19, ebenso 9 weitere Varianten (fast, small, archive level 9, use_arith/use_fqz/use_tok). Tempo bis SAM, 4 Fäden: normal 0,84 s (samtools 0,74 s), archive 1,49 s (1,40 s); ein Faden 2,8 s (1,7 s) bzw. 5,1 s (3,5 s). Offener Hebel: Speicherseiten (gc-io 381.000 Seitenfehler gegen 149.000).
- fqzcomp legt die 65.536 Qualitätsmodelle erst bei Gebrauch an (htscodecs belegt je Block 68 MB vor); gleiche Ausgabe.
- Behoben: rANS 4x8 Ordnung 0 brach in Debug-Bauten bei einer Häufigkeitssumme von 4095 mit Überlauf ab (Release rechnete schon richtig, Ausgabe unverändert, daher kein Schalter). Gefunden vom neuen Robustheitstest.
- Tests: sechs kleine CRAM-Dateien ohne Referenz (3.0, 3.1 normal, fast, small, archive, arith) mit samtools-Ausgabe; Robustheitstest verfälscht jeden komprimierten Block 200-mal (`GCIO_FUZZ_N` für längere Läufe) und ganze Dateien 300-mal: nie ein Absturz.
- Abhängigkeiten als Mindestversionen statt `=`-Angaben, damit Einbinder (call-wgs mit noodles) keine Lock-Konflikte bekommen; die genauen Versionen hält weiter Cargo.lock fest.
- Neue Fehlercodes GCIO-R002 (Referenz-MD5 passt nicht) und GCIO-R003 (CRAM-Variante nicht unterstützt).
