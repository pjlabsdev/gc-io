# gc-io tabix

Builds a TBI or CSI index for a BGZF-compressed, position-sorted text file, or reads regions from it, like `tabix` from htslib.

```
gc-io tabix [-p vcf|bed|gff|sam] [-C] [-m MIN_SHIFT] [-@ N] FILE
gc-io tabix [-h] [-H] FILE REGION...
```

| Option | Meaning |
|---|---|
| `-p`, `--preset` | format of the file; without it the extension decides (`.vcf.gz`, `.bed.gz`, `.gff.gz`, `.sam.gz`), otherwise gff, as tabix does (logged as a decision) |
| `-C`, `--csi` | CSI index instead of TBI |
| `-m`, `--min-shift` | smallest bin of the CSI index (default 14; implies `-C`) |
| `-@ N`, `--threads N` | threads for decompressing |
| `-h`, `--print-header` | print the header lines before the regions |
| `-H`, `--only-header` | print only the header lines |
| `-f`, `--force` | accepted for tabix compatibility; the index is always replaced |

A region is `chr`, `chr:start` or `chr:start-end` (1-based, inclusive). The index file is byte-identical to tabix 1.19 after decompressing; regions return the same lines in the same order. Unsorted input stops with `GCIO-I002`.
