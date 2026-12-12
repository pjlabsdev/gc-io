# gc-io index

Builds the index of a VCF.gz, BCF or BAM file like `bcftools index` and `samtools index`.

```
gc-io index [-c|-t] [-@ N] FILE
```

| Input | Default | With `-c` | With `-t` |
|---|---|---|---|
| `FILE.vcf.gz` | CSI (`FILE.vcf.gz.csi`), as bcftools | CSI | TBI (`FILE.vcf.gz.tbi`) |
| `FILE.bcf` | CSI | CSI | |
| `FILE.bam` | BAI (`FILE.bam.bai`), as samtools | CSI (`FILE.bam.csi`) | |

`-@ N` sets the threads for decompressing; `-f` is accepted for compatibility. Every index is byte-identical to htslib 1.19 after decompressing. The run log records which index type was chosen and why.
