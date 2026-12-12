# gc-io faidx

Builds the FAI index of a FASTA file, like `samtools faidx REF.fa`.

```
gc-io faidx REF.fa
```

Writes `REF.fa.fai`, byte-identical to samtools faidx 1.19. Lines of unequal length within a sequence stop with `GCIO-F001`. The run log counts the sequences.
