# Changelog

## Unreleased

- Options are checked: an unknown option (`view -i EXPR`, which gc-io does not have yet), an option without its value (`view x.vcf -o`), a number that cannot be read (`bgzip -@ x`), an unknown `-O` type or tabix preset now stop with a usage error that names the option and exit code 2. Before, the unknown option was taken as a file or region ("No such file or directory"), a missing value panicked, `-O x` wrote VCF and `bgzip -@ x` ran on one thread. Valid command lines read exactly as before. Switch `GCIO_ARGS=0`; test `bad_options_are_usage_errors`.
- BCF to VCF with 1 thread 25 % faster (HG002 4.85 s to 3.64 s, bcftools 1.19 3.55 s; 1000 Genomes chr22 18.9 s, bcftools 31.6 s): `memchr` finds the end of strings, the BCF field readers are inlined with their error paths out of line, INFO definitions are looked up in an array instead of a hash map. Output byte-identical (HG002, chr22, both BCF variants); no switch, the code takes the same paths.
- CRAM region queries: `gc-io view x.cram REGION` and `gc_io::cram::query::IndexedReader`, with the CRAI. Output byte-identical to `samtools view` 1.19 on 10 regions of a 64 MB 1000 Genomes CRAM and on a multi-reference CRAM; a region of 100 kb takes 0.047 s (samtools 0.058 s), the whole chromosome 1.88 s (2.10 s). Tests `regions_as_samtools`, `crai_round_trip`.
- `gc-io view FILE REGION…`: regions may follow the input as with samtools and bcftools. Before, a second name was taken as the input and the call failed with "No such file or directory".
- BAM read errors keep their cause. While reading the body of a record, every error became `GCIO-A001: record truncated`, also a read error of the disk or a wrong checksum. `bam::IndexedReader::query` now also stops with `GCIO-B002` when the file ends before the place named by the index; a BAM cut exactly between two blocks gave fewer reads without a word. Test `read_errors_keep_their_cause`.
- `gc-io index FILE.cram` and `gc_io::cram::crai`: build the CRAI like `samtools index` 1.19, also for slices with reads on several references (`-T REF.fa` when those need the reference). Lines equal to samtools on 8 CRAMs, same time (0.02 s for 64 MB); gzip bytes can differ (zlib-rs). Tests `one_slice_as_samtools`, `multiref_slices_as_samtools`, `written_index_is_gzip_of_the_lines`, `unsorted_multiref_is_refused`; test data `tests/data/cram/multiref.cram`.
- `gc-io quickcheck` and `gc_io::quickcheck::check`: is a BAM, CRAM, SAM, VCF.gz or BCF complete, like `samtools quickcheck` 1.19 (same messages and exit bits; VCF.gz and BCF pass too). New error code `GCIO-Q001` (type not recognised). Tests in `quickcheck::tests`.
- `bgzf::MtWriter::with_block_size`: block payload other than 65,280 bytes (up to 65,495). Genome 4 writes with 65,495 like noodles-bgzf 0.52, so that its BAMs stay byte-identical to earlier ones; test `mt_writer_block_size`.

## 1.0.0

First release. All numbers in the tables of README, paper and `docs/ablauf.html` come from `gc-io-validate bench` (files under `validation/results/cloud-x86`); the numbers below are the measurements made when each change went in.

### Program and transparency

- All messages, the usage text, the manual and the error codes are in English.
- Run log `genome.log.v1` (`--log PREFIX` or `GCIO_LOG`): header with version, commit, platform, parameters, set switches and input files with size; begin and end of every command with counts (bytes in and out, lines, records split, realigned, skipped); every automatic decision with its reason (Tabix preset, index format, way of `view`); a heartbeat every 10 s; errors with code, cause and fix; the written files with their size. JSON Lines and text, written line by line. No folder names and no file contents.
- `gc-io explain CODE`, `gc-io diag PREFIX` (diagnosis package as tar: log, versions, switches, no data), `gc-io update` and an update check at the start in a terminal, at most once a day (`GCIO_NO_UPDATE=1` switches it off).
- MCP server `gc-io mcp` (stdio): start a run (bgzip, tabix, view, index, norm, faidx), status, cancel, read the result, read and filter the log, explain an error code, version; the manual pages and run files as resources.
- Manual `docs/manual` (one page per command, switches, log, MCP, library, error codes, validation) replaces `docs/fehlercodes.md`. Tests check that every command, MCP tool and switch has a page and that every link resolves.
- Function figure `docs/ablauf.html` (English) and `docs/ablauf.de.html` (German), numbers taken from `validation/results`; tests keep both pages, the code and the results in step.
- `gc-io-validate`: `bench` measures gc-io and the original on the cases of `validation/cases.tsv` (interleaved rounds, inputs in the page cache, wall time, CPU time and peak memory per run, MD5 of the output with its own implementation) and `paper` builds the report (`--features paper`).
- Release workflow for macOS (universal), Linux x86-64 and Windows x86-64.
- Paper `docs/paper/gc-io-report.pdf` and `.html`.

### Formats

- BGZF read and write without a foreign genome library, multi-threaded; virtual offsets as htslib `bgzf_tell` (end-marker runs, empty blocks). GIAB HG002 (2.8 GB VCF), 4 threads: decompression 0.44 s (bgzip 1.19: 0.92 s), compression 2.6 s (4.2 s); the file is 5 % larger (158.0 instead of 150.2 MB, open lever).
- Tabix and CSI indexes, build and query (`gc-io tabix`): decompressed byte-identical to htslib 1.19 on HG002 and 1000 Genomes chr22, with 1 and 4 threads; build HG002 2.4 s instead of 7.9 s; 300 random regions give the same lines as tabix.
- Stable error codes `GCIO-…`, documented in the manual.
- VCF/BCF read and write (`gc_io::vcf`, `gc-io view`): VCF→BCF and BCF→VCF byte-identical (decompressed) to bcftools 1.19 on HG002 and 1000 Genomes chr22 (2,504 samples). 4 threads: VCF→BCF chr22 26.7 s (bcftools 37.5 s), HG002 5.8 s (7.6 s); BCF→VCF chr22 14.0 s (27.9 s).
- BCF index as `bcftools index` (`gc-io index`): CSI byte-identical (decompressed), HG002 0.67 s (1.57 s), chr22 1.64 s (4.18 s).
- Regions (`view -r`) for BCF and VCF.gz: same lines and order as bcftools (chromosomes in the order of the list, overlaps merged).
- Deliberate difference: where a sample lacks the GT field, bcftools 1.19 writes "-65" when converting back, gc-io writes ".".
- BAM raw read and write (`gc_io::bam`): records as bytes from refID with field access without decoding (for Genome 4), multi-threaded.
- BAI and CSI for BAM as `samtools index` (`gc-io index x.bam`, `-c`): byte-identical to samtools 1.19 on 1000 Genomes HG00096 chr20 (2.9 M reads), 0.54 s (0.55 s).
- BAM as SAM text and regions (`gc-io view x.bam [-r ...]`): byte-identical to `samtools view`.
- Index: placed unmapped reads go into the linear index as in htslib.
- FASTA with FAI (`gc_io::fasta`, `gc-io faidx`): FAI byte-identical to samtools faidx.
- Normalisation as `bcftools norm -f REF` (`gc-io norm`): left-align and trim, sort buffer as bcftools; byte-identical on 6,575 artificially right-shifted indels and MNVs (chr20) and on HG002 (4.05 M lines, VCF and BCF).
- CRAM 3.0 read (`gc-io view x.cram -T ref.fa`): containers, slices, all CRAM 3.0 encodings, gzip and rANS 4x8, reference MD5 check, MD/NM and TLEN as htslib. 1000 Genomes NA12878 chr20:30–32 Mb (970,000 reads) byte-identical to `samtools view` 1.19; seven test variants (embedded reference, no reference, stored MD/NM, names discarded, small slices, several references per slice, chr21 mismatches, N region, unmapped reads) also byte-identical.
- CRAM blocks with bzip2 and lzma (xz), with the pure Rust crates bzip2-rs 0.1.2 and lzma-rs 0.3.0; test file with `use_bzip2=1,use_lzma=1` byte-identical to samtools.
- CRAM 3.1 read: rANS-Nx16 (all flags: order 0/1, 32 states, STRIPE, PACK, RLE, CAT), adaptive arithmetic coder, fqzcomp qualities and the name tokeniser tok3 (rANS and arith), rebuilt after htscodecs 1.6. NA12878 chr20 (970,000 reads) as 3.1 `normal` and `archive` byte-identical to `samtools view` 1.19, as are 9 further variants (fast, small, archive level 9, use_arith/use_fqz/use_tok).
- fqzcomp creates the 65,536 quality models only when used (htscodecs allocates 68 MB per block); same output.
- Fixed: rANS 4x8 order 0 aborted in debug builds with an overflow at a frequency sum of 4095 (release builds were already right, output unchanged, so no switch). Found by the new robustness test.
- Split multiallelic sites as `bcftools norm -m-` (`gc-io norm -m- [-f ref.fa]`, also without a reference): INFO and FORMAT by Number=A/R/G, GT with `--multi-overlaps 0`, including the special cases of bcftools 1.19 (missing AD becomes `.,.`; float values with Number=A/R). GIAB HG002 (47,781 multiallelic lines) byte-identical with and without `-f`, as VCF and uncompressed BCF; 1000 Genomes chr22 (2,504 samples, 6,348 split) byte-identical. New error code GCIO-V003 (field count does not fit Number=A/R/G; bcftools aborts there as well).
- Fixed: `norm` with BCF output (`-Ob`/`-Ou`) hung as soon as a record had a length whose low byte was 0xff (in HG002 after a few thousand lines). A marker in the first byte confused such records with text lines, and an error in the writer thread left the reader waiting forever. Now a separate marker, and errors end the run with a message. No switch, because the old behaviour was a hang. Regression test `tests/norm_bcf.rs` (all record lengths 1–400).
- A short input that does not start like gzip (for example one line of text) now gives GCIO-B001 (not BGZF) instead of GCIO-B002 (truncated); found by the MCP test.
- New error codes GCIO-R002 (reference MD5 does not match) and GCIO-R003 (CRAM variant not supported).
- Dependencies as minimum versions instead of `=`, so that embedding crates (call-wgs with noodles) get no lock conflicts; Cargo.lock keeps the exact versions.

### Speed (output unchanged)

- Own Deflate decoder (`gc_io::inflate`) for BGZF and CRAM gzip blocks: 64-bit bit buffer, preloaded table entries, extra bits in the entry, BMI2 variant chosen at run time, copies in 8-byte words. HG002 decompression alone 0.89–1.0 s instead of 0.98–1.26 s with zlib-rs; `gc-io bgzip -d` 4 threads 0.38 s (bgzip `-@ 4` 0.97 s). Switch `GCIO_INFLATE=0` takes the previous way (zlib-rs). Differential test against zlib-rs on corrupted streams (`GCIO_FUZZ_N`, 1,500 per data set and level): same output, never a crash.
- `gc-io bgzip -d` writes decompressed blocks directly, without an intermediate buffer; table build without allocation.
- `norm` faster: lines that are already exactly in htslib notation pass through unchanged for VCF output (strict check `gc_io::vcf::kanon`, otherwise the full way through BCF encoding and decoding); packets as whole text blocks. Output byte-identical to bcftools 1.19 (HG002 and 1000 Genomes chr22). HG002 `norm -m-`: 1 thread 3.0 s instead of 15.8 s, 4 threads 1.6 s instead of 6.0 s (bcftools 9.1 s). 1000 Genomes chr22: 1 thread 9.4 s, 4 threads 5.3 s instead of 35.0 s (bcftools 74.0 s). Round-trip check on 4.7 M real lines: every line passed through equals the full way. Switch `GCIO_DURCHREICHEN=0` always takes the full way; test `tests/norm_durch.rs`.
- BAM → SAM (`gc-io view x.bam -@ N`) formats the lines on N threads (packets of 1 MB, output in reading order). HG00096 chr20 (2.9 M reads): 1 thread 1.8 s (samtools 2.7 s), 4 threads 0.9 s (samtools `-@ 4` 1.0 s).
- CRAM with less memory churn: fqzcomp models reused per thread, container buffers with the size of the previous one and returned (`cram::MtReader::recycle`), and in the program `gc-io` larger glibc thresholds for big blocks (switch `GCIO_MALLOC=0`). System time NA12878 normal 0.8 s → 0.1 s.
- VCF → BCF (`gc-io view -O b|u`): reading in text blocks, lines and fields split with memchr. HG002 1 thread 9.7 s (before 11.4 s, bcftools 16.8 s).
- CRC32 for BGZF blocks on ARM (Apple M) in three independent chains joined by shift tables (`gc_io::crc`); same checksums (test against crc32fast, runs in the macOS CI on ARM). x86-64 unchanged. Switch `GCIO_CRC=0`.
- Deflate fast loop as its own function, pointers instead of indices, up to three literals before the next length code. Cloud (x86, 1 thread, decompression alone): HG002 VCF 0.95 → 0.87 s, BAM 1.52 → 1.40 s (libdeflate 1.19: 0.72 / 1.15 s). Mac `bgzip -d` HG002 1 thread 0.704 → 0.673 s (htslib 0.582 s), 10 threads 0.125 s (4.7x). Measured and dropped: three literals per refill in the old loop, two literals per table entry.
- CRAM 3.1: PACK inverse through a table per input byte; rANS-Nx16 order 0 in rounds of n states instead of a division per symbol, order 1 with all tables in one array. NA12878 chr20 3.1 normal, 1 thread: 1.98 → 1.64 s (samtools 1.42 s). Slice buffers reused per thread, a simple hash for the tag encodings.
- Deflate matches with a distance of 2 to 7 bytes (genotype columns such as `0|0\t`, distance 4) are written as 8-byte words from a register instead of byte by byte, and the slow path near block ends copies in doubling pieces. 1000 Genomes chr22 (2,504 samples) `bgzip -d` with 1 thread on the cloud machine: 5.1 → 2.4 s (bgzip 1.19: 5.5 s); a Mac had shown 0.34x of htslib there before. HG002 and BAM unchanged or slightly faster; output unchanged (MD5), covered by `GCIO_INFLATE=0` and a new test pattern with distances 2 to 7.
- VCF → BCF: lines whose only FORMAT field is GT and whose samples are all `d|d` or `d/d` with one digit (1000 Genomes) are encoded in one pass over the sample part instead of splitting 2,504 fields. 1000 Genomes chr22 with 1 thread: 77.0 → 8.1 s (bcftools 1.19: 39.5 s); output unchanged (MD5 of the decompressed BCF). Switch `GCIO_GT_FAST=0`; test `gt_schnell_wie_allgemein` compares both ways on random lines and on lines that must fall back.
- Tabix index: `END=` in INFO is found with memmem instead of a window comparison, which had taken half of the time on the long INFO fields of HG002. HG002 `tabix -p vcf`: 2.4 → 1.1 s with 1 thread (tabix 1.19: 2.6 s); index unchanged.
- Floating point output (`%g`, SAM tags of type f and VCF fields from BCF): for decimal exponents -4..5 the value is rounded exactly as an integer (half to even as printf), otherwise the previous way; switch `GCIO_FMT_G=0`. Test compares both ways on 15 M values. 1 thread, MD5 unchanged: BCF→VCF HG002 5.74 → 4.41 s, chr22 23.8 → 20.9 s.
- Measured on a Mac (10 cores, HG002, best of 3, against bcftools 1.24/htslib 1.23.1): `norm -m-` 4.2x (1 thread) / 12.7x (10 threads), `view -O v` 5.2x / 17.3x, `bgzip -d` 0.67x / 1.75x.

### Open

- CRAM writing, `norm -m+`, BGZF compression at the size of bgzip (files 5 % larger). Slower than the original with one thread: decompressing HG002 (0.89x; on ARM 0.86x), BCF to VCF for HG002 (0.93x), CRAM 3.1 archive (0.94x).
