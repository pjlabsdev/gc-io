# gc-io bgzip

Compresses a file into BGZF blocks or decompresses a BGZF file, like `bgzip` from htslib.

```
gc-io bgzip [-d] [-c] [-@ N] [-l LEVEL] [FILE]
```

| Option | Meaning |
|---|---|
| `-d`, `--decompress` | decompress; `FILE.gz` becomes `FILE` |
| `-c`, `--stdout` | write to standard output and keep the input |
| `-@ N`, `--threads N` | threads for compressing or decompressing |
| `-l LEVEL`, `--compress-level LEVEL` | compression level 0-9 (default 6) |

Without `FILE` (or with `-`) gc-io reads standard input and writes standard output.

- Decompressed output is the same as with any gzip reader; it is fixed by the format.
- Compressed output is valid BGZF that htslib, samtools and bcftools read. It is not byte-identical to bgzip: gc-io compresses with zlib-rs, bgzip with libdeflate, and the file is about 5 % larger.
- The run log (`--log`) counts `bytes_in` (compress) or `bytes_out` (decompress).
