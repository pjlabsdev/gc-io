# gc-io index

Builds the index of a VCF.gz, BCF, BAM or CRAM file like `bcftools index` and `samtools index`.

```
gc-io index [-c|-t] [-@ N] [-T REF.fa] FILE
```

| Input | Default | With `-c` | With `-t` |
|---|---|---|---|
| `FILE.vcf.gz` | CSI (`FILE.vcf.gz.csi`), as bcftools | CSI | TBI (`FILE.vcf.gz.tbi`) |
| `FILE.bcf` | CSI | CSI | |
| `FILE.bam` | BAI (`FILE.bam.bai`), as samtools | CSI (`FILE.bam.csi`) | |
| `FILE.cram` | CRAI (`FILE.cram.crai`), as samtools | | |

`-@ N` sets the threads for decompressing; `-f` is accepted for compatibility. Every index is byte-identical to htslib 1.19 after decompressing.

A CRAI has one line per slice (reference id, start, span, container offset, slice offset, slice size). A slice with reads on several references gets one line per reference from its decoded reads; only then can the reads need the reference, which `-T REF.fa` gives. The lines are equal to `samtools index` 1.19 on all test CRAMs (CRAM 3.0, 3.1 normal, fast, small, archive, a multi-reference CRAM and a 64 MB 1000 Genomes part with 97 slices), and building takes as long (0.02 s for the 64 MB part). The gzip bytes can differ from samtools, because gc-io compresses with zlib-rs and not zlib; readers see the same lines. The run log records which index type was chosen and why.
