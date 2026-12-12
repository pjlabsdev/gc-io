# gc-io norm

Left-aligns and trims variants against a reference and splits multiallelic sites, like `bcftools norm`.

```
gc-io norm [-f REF.fa] [-m-] [-O v|z|b|u] [-o OUT] [-@ N] FILE
```

| Option | Meaning |
|---|---|
| `-f REF.fa`, `--fasta-ref` | reference (with `.fai`); left-align and trim indels and MNVs |
| `-m-`, `-m -`, `--multiallelics -` | split multiallelic sites into one line per ALT allele (also without `-f`) |
| `-O`, `-o`, `-@` | as in [view.md](view.md) |

At least one of `-f` and `-m-` is needed. `-m+` (joining) is not supported yet and stops with a message.

- Output is byte-identical to bcftools 1.19 `norm --no-version` with the same options, including the special cases of bcftools (a missing AD becomes `.,.`; float values with Number=A/R; GT with `--multi-overlaps 0`).
- A REF that does not match the reference stops with a message naming the position; a field whose number of values does not fit Number=A/R/G stops with `GCIO-V003`.
- Lines that already are exactly in htslib form pass through unchanged (switch `GCIO_DURCHREICHEN=0` in [switches.md](switches.md)).
- At the end the counts are printed like bcftools (`Lines total/split/joined/realigned/skipped`) and logged as counts of the step.
