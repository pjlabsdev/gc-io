# Library

gc-io is also a Rust crate. Add it with a fixed version or commit:

```toml
[dependencies]
gc-io = { git = "https://github.com/pjlabsdev/gc-io", tag = "v1.0.0" }
```

| Module | What |
|---|---|
| `gc_io::bgzf` | `Reader`, `MtReader` (threads), `Writer`, `MtWriter`; virtual offsets like htslib `bgzf_tell` |
| `gc_io::bam` | raw BAM records (bytes from refID on, field access without decoding), `Reader`, `IndexedReader::query`, `to_sam`, `build_index` (BAI/CSI) |
| `gc_io::cram` | CRAM 3.0 and 3.1 reader (`MtReader`), records as BAM bytes; `cram::crai::{entries, write, build}` builds the CRAI like `samtools index`; `cram::query::IndexedReader::query` reads a region like `samtools view x.cram REGION` |
| `gc_io::quickcheck` | `check(path)`: is a BAM, CRAM, SAM, VCF.gz or BCF complete (header readable, end-of-file marker present), like `samtools quickcheck`; errors B002, R001, Q001 |
| `gc_io::vcf` | VCF, VCF.gz and BCF `Reader` and `Writer` (`OutFmt::V/Z/B/U`), `IndexedBcf`, `index_bcf`, `norm` |
| `gc_io::index` | TBI, CSI and BAI: build, read, query; `index::tabix` for text formats |
| `gc_io::fasta` | FASTA with FAI |
| `gc_io::inflate` | own Deflate decoder |
| `gc_io::crc` | CRC-32 |
| `gc_io::fehler` | stable error codes (`Code`, `Code::info`), see [errors.md](errors.md) |

Errors are `std::io::Error` whose message starts with the code (`GCIO-B002: …`), so readers fulfil `Read` and `BufRead`. `Code::from_message` finds the code again. The API documentation is built with `cargo doc --open`.
