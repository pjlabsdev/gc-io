# gc-io-validate

`gc-io-validate` measures gc-io against the programs it replaces and writes every number that the README, the function figure and the software report show. It is built with gc-io (`cargo build --release`); the report needs `--features paper`.

## bench

```
gc-io-validate bench --data DIR --out validation/results/SET [--cases validation/cases.tsv]
                     [--repeat 3] [--only ID,ID] [--threads 1,4] [--gcio PATH]
```

Runs every case of [validation/cases.tsv](../../validation/cases.tsv) with gc-io and with the original (`bgzip`, `tabix`, `bcftools`, `samtools` from `PATH`, version written to `versions.tsv`), in rounds that alternate the two programs:

- Before a case its input files are read once, so that the first timed run does not pay for the disk.
- `--repeat` timed runs per program send standard output to the null device; wall time, CPU time and peak memory (Unix) of each run go to `runs.tsv`.
- One more run per program checks the output: standard output or the written file by MD5, compressed files (BGZF, TBI, CSI) after decompressing, because their compressed bytes depend on the Deflate library.
- `summary.tsv` holds per case and thread count the median wall and CPU time of both programs, the speed-up (original / gc-io), peak memory, whether the outputs are identical, and both MD5 sums.

With `--only` the other rows of earlier runs stay in the files. The data files are named in [validation/README.md](../../validation/README.md).

## paper

```
cargo build --release --features paper
gc-io-validate paper [--version V] [--date D] [--doi DOI] [--html docs/paper/gc-io-report.html] > docs/paper/gc-io-report.pdf
```

Typesets the software report with Typst inside the program from `validation/results` (another folder with `GCIO_RESULTS=DIR`), so that the text cannot drift from the data.
