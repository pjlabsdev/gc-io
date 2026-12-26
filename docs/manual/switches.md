# Switches

Every change that made gc-io faster has an environment variable that brings back the way before it. The output is the same either way; the switches exist to measure and to rule out a change when something looks wrong. The run log lists every switch with its default and which ones are set.

| Variable | Default | Effect of `0` |
|---|---|---|
| `GCIO_INFLATE` | 1 | Deflate with zlib-rs instead of the own decoder |
| `GCIO_CRC` | 1 | CRC-32 with crc32fast instead of three chains on ARM |
| `GCIO_DURCHREICHEN` | 1 | `norm` takes every line the full way (BCF encode and decode) instead of passing lines already in htslib form through |
| `GCIO_FMT_G` | 1 | `%g` numbers with Rust formatting instead of exact integer rounding |
| `GCIO_GT_FAST` | 1 | VCF to BCF: lines whose only FORMAT field is GT with one-digit alleles (phased or not, such as `1/1`) take the general way instead of the one-pass encoder |
| `GCIO_ARGS` | 1 | options are read leniently as before: an unknown option counts as a file or region, a bad number falls back to the default, an unknown `-O` letter writes VCF (this one is a correctness switch, not a speed switch) |
| `GCIO_MALLOC` | 1 | the program leaves the glibc thresholds for large blocks as they are (Linux) |

Other variables:

| Variable | Meaning |
|---|---|
| `GCIO_NO_UPDATE=1` | no update check at the start ([update.md](update.md)) |
| `GCIO_LANG=de` or `en` | language of the update messages (default from `LANG`, otherwise English) |
| `GCIO_LOG=PREFIX` | run log like `--log PREFIX` ([log.md](log.md)) |
| `GCIO_FUZZ_N` | number of cases in the robustness tests (`cargo test`) |
