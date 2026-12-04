# Fehlercodes

Jede Fehlermeldung von gc-io beginnt mit einem stabilen Code. Die Nummern werden nie umgewidmet.

| Code | Was | Ursache | Was tun |
|---|---|---|---|
| GCIO-B001 | BGZF-Blockkopf beschädigt | Datei ist kein BGZF (z. B. normales gzip oder Text), oder der Kopf ist zerstört | Mit `gc-io bgzip` neu packen; normales gzip vorher entpacken |
| GCIO-B002 | BGZF-Datei endet mitten im Block | Datei abgeschnitten (Abbruch beim Schreiben, unvollständige Kopie) | Datei neu erzeugen oder neu kopieren |
| GCIO-B003 | Block lässt sich nicht entpacken | Gepackte Daten beschädigt oder ISIZE falsch | Datei neu erzeugen; Datenträger prüfen |
| GCIO-B004 | CRC32 eines Blocks falsch | Bitfehler auf dem Datenträger oder bei der Übertragung | Datei neu kopieren; Datenträger prüfen |
| GCIO-B005 | Virtueller Offset zeigt ins Leere | Index passt nicht zur Datei (Datei nach dem Indizieren geändert) | Index neu bauen |
| GCIO-B006 | Block passt nicht in 64 KiB | Interner Fehler beim Packen | Meldung mit Diagnosepaket an PJ Labs |
| GCIO-I001 | Index beschädigt | Datei ist kein TBI/CSI/BAI oder abgeschnitten | Index neu bauen |
| GCIO-I002 | Eingabe nicht sortiert | Positionen fallen innerhalb eines Chromosoms, oder ein Chromosom kommt in zwei Abschnitten vor | Eingabe nach Position sortieren |
| GCIO-I003 | Region ungültig | Unbekanntes Chromosom oder Start nach Ende | Schreibweise der Region prüfen (`chr1:100-200`) |
| GCIO-V001 | VCF-Kopf fehlt oder beschädigt | Keine `#CHROM`-Zeile oder fehlerhafte Meta-Zeile | Kopf der Datei prüfen |
| GCIO-V002 | VCF-Datenzeile ungültig | Zu wenige Spalten, Position keine Zahl | Zeile in der Meldung prüfen |
| GCIO-V003 | Anzahl Werte passt nicht zum Kopf | Beim Aufteilen mehrallelischer Stellen (`norm -m`) hat ein INFO- oder FORMAT-Feld mit Number=A, R oder G nicht so viele Werte, wie die Zeile Allele hat (bcftools bricht hier ebenso ab) | Feld in der genannten Zeile prüfen oder die Datei mit dem Werkzeug, das sie erzeugt hat, neu schreiben |
| GCIO-C001 | BCF beschädigt | Falsche Magie, abgeschnittener Datensatz | Datei neu erzeugen |
| GCIO-C002 | BCF-Feld nicht deklariert | INFO/FORMAT/FILTER oder Contig fehlt im Kopf | Fehlende Kopfzeile ergänzen |
| GCIO-A001 | BAM beschädigt | Falsche Magie, abgeschnittener Datensatz | Datei neu erzeugen |
| GCIO-F001 | Referenz passt nicht | FASTA fehlt, FAI fehlt oder passt nicht | `gc-io faidx` laufen lassen, Referenz prüfen |
| GCIO-R001 | CRAM beschädigt | Datei abgeschnitten, CRC32 falsch oder Inhalt widersprüchlich | Datei neu erzeugen oder neu kopieren |
| GCIO-R002 | Referenz passt nicht zur CRAM | Die FASTA ist eine andere Version als beim Schreiben (MD5 eines Slice weicht ab) | Die Referenz nehmen, mit der die CRAM geschrieben wurde (`@SQ M5` im Kopf vergleichen) |
| GCIO-R003 | CRAM-Variante nicht unterstützt | Version oder Kodierung fehlt noch (z. B. CRAM 2.x/4.0); alle Blockmethoden von CRAM 3.0 und 3.1 werden gelesen | Meldung mit Version und Methode an PJ Labs; bis dahin mit samtools in BAM umwandeln |
