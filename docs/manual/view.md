# gc-io view

Converts VCF, VCF.gz and BCF into each other like `bcftools view`, and writes BAM and CRAM as SAM text like `samtools view`.

```
gc-io view [-O v|z|b|u] [-o OUT] [-@ N] [-r REGION] [-h|-H] [-T REF.fa] FILE
```

| Option | Meaning |
|---|---|
| `-O v|z|b|u`, `--output-type` | VCF, VCF.gz, BCF, uncompressed BCF (default VCF) |
| `-o OUT`, `--output OUT` | output file (default standard output) |
| `-@ N`, `--threads N` | threads for reading, converting and compressing |
| `-r REGION[,REGION…]`, `--regions` | only records in these regions (needs an index: CSI for BCF, TBI/CSI for VCF.gz, BAI/CSI for BAM) |
| `-h`, `--header-only` | only the header |
| `-H`, `--no-header` | no header |
| `-T REF.fa`, `--reference` | reference for CRAM (with its `.fai`) |
| `--no-version` | accepted; gc-io never adds a version line |

- The format of `FILE` follows its extension (`.bam`, `.cram`) or its content (VCF, VCF.gz, BCF).
- VCF output and decompressed BCF output are byte-identical to bcftools 1.19 `view --no-version`; SAM output to `samtools view` 1.19. Regions come in the order bcftools uses: chromosomes in the order of the list, overlapping regions joined, every record once.
- Deliberate difference: when a sample has no GT field, bcftools 1.19 writes `-65` on the way back to VCF, gc-io writes `.`.
- CRAM 3.0 and 3.1 are read with all codecs (gzip, bzip2, lzma, rANS 4x8, rANS-Nx16, arithmetic coder, fqzcomp, name tokeniser). A wrong reference stops with `GCIO-R002`.
- The run log names the way the records took (`decision` in step `view`).
