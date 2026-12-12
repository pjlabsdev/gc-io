# gc-io

Genome file formats in Rust: BGZF, BAM, CRAM 3.0 and 3.1, VCF and BCF, Tabix, CSI and FASTA. The output is byte-identical to htslib 1.19, bgzip, tabix, samtools 1.19 and bcftools 1.19 (compressed files after decompression, because gc-io packs with its own Deflate settings), and most commands are faster.

[How it works](docs/ablauf.html) ([Deutsch](docs/ablauf.de.html)) · [Manual](docs/manual/README.md) · [Paper](docs/paper/gc-io-report.pdf) · [Changelog](CHANGELOG.md)

**Replaces:** htslib (as a library), bgzip, tabix, and the format parts of samtools (`view`, `index`, `faidx`) and bcftools (`view`, `index`, `norm`).

Part of PJ Labs: every external tool of the genome workflow is replaced by an own tool, written entirely in Rust, faster and more accurate than the original. For a file format "more accurate" means: the same bytes as the original, checked on real data, and never a crash on broken input.

## Quickstart

Download the package for your system from the [latest release](https://github.com/pjlabsdev/gc-io/releases/latest) (macOS, Linux, Windows), unpack it and run:

```sh
gc-io bgzip -@ 4 calls.vcf              # calls.vcf.gz
gc-io tabix -p vcf calls.vcf.gz         # calls.vcf.gz.tbi
gc-io view -O b -o calls.bcf calls.vcf.gz
gc-io index calls.bcf                   # calls.bcf.csi
gc-io norm -m- -f GRCh38.fa calls.vcf.gz > split.vcf
gc-io view -T GRCh38.fa sample.cram -r chr20:1-2000000 > part.sam
gc-io faidx GRCh38.fa
```

Every command takes `--log PREFIX` and then writes a run log (`PREFIX.log.jsonl`, `PREFIX.log.txt`, schema `genome.log.v1`). `gc-io explain CODE` explains an error code, `gc-io mcp` starts the MCP server for agents. From source: `cargo build --release`, the program is `target/release/gc-io`.

As a library:

```toml
[dependencies]
gc-io = { git = "https://github.com/pjlabsdev/gc-io", tag = "v1.0.0" }
```

## Why this is different

- **Same bytes as htslib.** Every case below is compared by MD5 against the original on real data: the GIAB HG002 calls, 1000 Genomes chr22 with 2,504 samples, a 1000 Genomes BAM and three CRAM variants of NA12878, and GRCh38. Compressed outputs whose block boundaries may differ (BGZF, TBI, CSI) are compared after decompression.
- **Pure Rust.** No htslib, no zlib or libdeflate binding; own Deflate decoder, CRAM 3.1 codecs (rANS-Nx16, arithmetic coder, fqzcomp, name tokeniser) rebuilt after the specification.
- **Robust.** Robustness tests corrupt compressed blocks and whole files thousands of times; gc-io reports an error code and never crashes.
- **Transparent.** Run log with every decision, stable error codes with cause and fix, MCP server, a switch for every speed change (`GCIO_INFLATE=0` and others, see [switches](docs/manual/switches.md)).

## Speed

Measured with `gc-io-validate bench` on one machine (Linux x86-64, 4 threads), the median of the timed runs; "×" is the time of the original divided by the time of gc-io. Every row is byte-identical. Source: [`validation/results/cloud-x86/summary.tsv`](validation/results/cloud-x86/summary.tsv); how to repeat it: [`validation/README.md`](validation/README.md).

<!-- speed:begin -->
| Case | Data | Threads | gc-io (s) | original (s) | × | Original |
|---|---|---:|---:|---:|---:|---|
| `bgzip_d_hg002` | HG002 VCF.gz | 1 | 0.97 | 0.86 | 0.89 | `bgzip -d` |
| `bgzip_d_hg002` | HG002 VCF.gz | 4 | 0.33 | 0.90 | 2.73 | `bgzip -d` |
| `bgzip_c_hg002` | HG002 VCF | 1 | 8.61 | 11.32 | 1.31 | `bgzip` |
| `bgzip_c_hg002` | HG002 VCF | 4 | 2.71 | 4.19 | 1.55 | `bgzip` |
| `tabix_hg002` | HG002 VCF.gz | 1 | 1.30 | 2.60 | 2.00 | `tabix -p vcf` |
| `tabix_hg002` | HG002 VCF.gz | 4 | 1.13 | 2.69 | 2.38 | `tabix -p vcf` |
| `tabix_csi_kg22` | 1000G chr22 | 1 | 3.03 | 13.57 | 4.48 | `tabix -C` |
| `tabix_csi_kg22` | 1000G chr22 | 4 | 1.57 | 14.54 | 9.27 | `tabix -C` |
| `vcf2bcf_hg002` | HG002 VCF.gz | 1 | 4.76 | 5.88 | 1.24 | `bcftools view -Ou` |
| `vcf2bcf_hg002` | HG002 VCF.gz | 4 | 2.32 | 6.88 | 2.97 | `bcftools view -Ou` |
| `vcf2bcf_kg22` | 1000G chr22 | 1 | 6.64 | 42.17 | 6.35 | `bcftools view -Ou` |
| `vcf2bcf_kg22` | 1000G chr22 | 4 | 4.61 | 36.92 | 8.01 | `bcftools view -Ou` |
| `bcf2vcf_hg002` | HG002 BCF | 1 | 3.14 | 2.91 | 0.93 | `bcftools view` |
| `bcf2vcf_hg002` | HG002 BCF | 4 | 1.51 | 3.08 | 2.04 | `bcftools view` |
| `bcf2vcf_kg22` | 1000G chr22 BCF | 1 | 15.59 | 26.51 | 1.70 | `bcftools view` |
| `bcf2vcf_kg22` | 1000G chr22 BCF | 4 | 7.02 | 30.33 | 4.32 | `bcftools view` |
| `index_bcf_hg002` | HG002 BCF | 1 | 1.34 | 1.81 | 1.36 | `bcftools index` |
| `index_bcf_hg002` | HG002 BCF | 4 | 0.77 | 1.70 | 2.22 | `bcftools index` |
| `norm_split_hg002` | HG002 VCF.gz | 1 | 2.38 | 8.01 | 3.36 | `bcftools norm -m-` |
| `norm_split_hg002` | HG002 VCF.gz | 4 | 1.38 | 7.79 | 5.67 | `bcftools norm -m-` |
| `norm_ref_hg002` | HG002 VCF.gz | 1 | 5.47 | 10.18 | 1.86 | `bcftools norm -f -m-` |
| `norm_ref_hg002` | HG002 VCF.gz | 4 | 2.10 | 10.37 | 4.94 | `bcftools norm -f -m-` |
| `norm_split_kg22` | 1000G chr22 | 1 | 8.71 | 70.58 | 8.10 | `bcftools norm -m-` |
| `norm_split_kg22` | 1000G chr22 | 4 | 4.43 | 66.28 | 14.96 | `bcftools norm -m-` |
| `bam2sam` | HG00096 BAM | 1 | 1.48 | 2.94 | 1.99 | `samtools view` |
| `bam2sam` | HG00096 BAM | 4 | 0.80 | 0.94 | 1.17 | `samtools view` |
| `bam_index` | HG00096 BAM | 1 | 1.57 | 1.69 | 1.07 | `samtools index` |
| `bam_index` | HG00096 BAM | 4 | 0.55 | 0.69 | 1.26 | `samtools index` |
| `cram30` | NA12878 CRAM 3.0 | 1 | 1.89 | 2.60 | 1.38 | `samtools view` |
| `cram30` | NA12878 CRAM 3.0 | 4 | 0.47 | 0.75 | 1.61 | `samtools view` |
| `cram31` | NA12878 CRAM 3.1 | 1 | 1.49 | 1.56 | 1.04 | `samtools view` |
| `cram31` | NA12878 CRAM 3.1 | 4 | 0.53 | 0.85 | 1.61 | `samtools view` |
| `cram31_archive` | NA12878 CRAM 3.1 archive | 1 | 3.77 | 3.55 | 0.94 | `samtools view` |
| `cram31_archive` | NA12878 CRAM 3.1 archive | 4 | 1.40 | 1.40 | 1.00 | `samtools view` |
| `faidx_grch38` | GRCh38 FASTA | 1 | 1.09 | 7.43 | 6.83 | `samtools faidx` |
<!-- speed:end -->

gc-io is slower in 3 of 35 rows, all with one thread: decompressing HG002 (bgzip uses libdeflate), BCF to VCF for HG002, and CRAM 3.1 archive. They are listed as open in the [changelog](CHANGELOG.md).

## Citation

See [`CITATION.cff`](CITATION.cff). A DOI is assigned on Zenodo with each release.

## Licence

MIT. Research use only.
