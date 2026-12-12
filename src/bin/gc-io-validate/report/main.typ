// gc-io software report. Marked values come from validation/results (gc-io-validate paper).
#set document(title: "«title»", author: "Peter Jungwirth")
#set page(
  paper: "a4",
  margin: (top: 18mm, bottom: 20mm, left: 15mm, right: 15mm),
  columns: 2,
  footer: context align(center, text(size: 7.5pt, fill: rgb("#56544C"))[#counter(page).display() / #counter(page).final().first()]),
)
#set columns(gutter: 6mm)
#set text(font: "IBM Plex Mono", size: 7.8pt, lang: "en", fill: rgb("#141413"))
#set par(justify: true, leading: 0.62em, spacing: 0.95em)
#set heading(numbering: none)
#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em, text(size: 11pt, weight: 500, it.body))
#show heading.where(level: 2): it => block(above: 1.1em, below: 0.55em, text(size: 9.2pt, weight: 500, fill: rgb("#a88600"), it.body))
#show strong: set text(weight: 500)
#show figure.caption: it => align(left, text(size: 7.6pt, it))
#set figure(gap: 0.7em)
#set table(stroke: (x, y) => if y == 0 { (bottom: 0.6pt + rgb("#141413")) } else { (bottom: 0.3pt + rgb("#D8D5CC")) }, inset: (x: 4pt, y: 3pt))
#show table: set text(size: 7.4pt)

#place(top + left, scope: "parent", float: true, clearance: 1.2em)[
#grid(columns: (1fr, auto), align: (left + horizon, right + horizon),
  text(size: 11pt, weight: 500)[PJ Labs],
  text(size: 7.6pt, fill: rgb("#56544C"))[Software report · preprint \ Version «version» · «date»])
#line(length: 100%, stroke: 1.2pt + rgb("#a88600"))

#v(0.6em)
#text(size: 15pt, weight: 500)[«title»]
#v(0.3em)
*Peter Jungwirth, MSc* · PJ Labs, Austria · ORCID 0009-0001-3351-1179 \
#text(size: 7.6pt, fill: rgb("#56544C"))[Software: https://github.com/pjlabsdev/gc-io · DOI: «doi» · Licence: MIT]

#v(0.6em)
#block(fill: rgb("#F6F6F4"), inset: 9pt, radius: 2pt, width: 100%)[
*Summary.* Almost every program that works with sequencing data reads and writes its files through htslib, the C library behind samtools and bcftools. _gc-io_ is a reimplementation of these formats in Rust without any C library: BGZF, BAM, CRAM 3.0 and 3.1 with all codecs, VCF and BCF, Tabix, CSI and BAI indexes and FASTA indexes, with a command-line program for the common operations of bgzip, tabix, samtools and bcftools. Its aim is not a new format but the same bytes: a program that switches from htslib to gc-io must not see a single difference. On «n_cases» cases with real data (the GIAB HG002 calls, 1000 Genomes chr22 with 2,504 samples, a 1000 Genomes BAM, three CRAM variants and GRCh38), the output of gc-io was identical to that of htslib 1.19 in «n_ident» of «n_rows» measurements with one and four threads. gc-io was faster in «faster_1» of «cases_1» cases with one thread (median «med_1»×) and in «faster_4» of «cases_4» with four threads (median «med_4»×).

*Availability.* Source code, the validation program and all result tables are available under the MIT licence at https://github.com/pjlabsdev/gc-io.
]

#block(stroke: (left: 2pt + rgb("#a88600")), inset: (left: 8pt, y: 4pt))[
*Highlights*
- Genome file formats in pure Rust, including all CRAM 3.1 codecs, without htslib, zlib or libdeflate.
- Output identical to htslib 1.19 in «n_ident» of «n_rows» measurements on real data.
- Faster than the original in «faster_4» of «cases_4» cases with four threads, up to «max_4»×.
- Corrupted input gives a stable error code, never a crash; every run can write a log of its decisions.
- Research use only.
]

#block(fill: rgb("#FBF4D9"), inset: 7pt, radius: 2pt, width: 100%)[*Research use only.* gc-io is not a medical device. It has been checked against htslib on the data named in this report; results that inform medical decisions must be confirmed by an accredited laboratory.]
]

#figure(placement: top, scope: "parent", image("fig1.svg", width: 100%), caption: [*How gc-io works.* Inputs are read through one BGZF layer (VCF.gz, BCF, BAM) or the CRAM decoder; records are kept as bytes in the layout of BCF and BAM, so that conversion, normalisation and indexing work on the same representation as htslib. Every command writes its decisions and counts to the run log. The same picture as an interactive page: `docs/ablauf.html`.]) <fig1>

= Introduction
The Sequence Alignment/Map format and SAMtools [@sam], the Variant Call Format [@vcf] and Tabix [@tabix] define how sequencing reads, variant calls and their indexes are stored. htslib implements these formats in C and is used by samtools and bcftools [@twelve, @htslib]. CRAM stores reads relative to a reference [@cram]; version 3.1 added new codecs for better compression [@cram31]. BGZF, the block-compressed container of BAM, BCF and indexed VCF, is a series of gzip members with Deflate data [@deflate].

Programs in other languages either bind htslib or reimplement the formats. A binding brings the C library and its build into every program; a reimplementation tends to read the formats but to write them differently, so that outputs of two pipelines cannot be compared byte for byte. gc-io takes the second way with a strict rule: for every operation it supports, its output is the same as that of htslib 1.19, and this is measured. Normalisation of variants [@tan] is included, because its result decides whether two call sets agree.

gc-io was written as the file layer of a set of genome analysis tools in Rust from the same author, among them hla-wgs [@hlawgs], and replaces htslib, bgzip and tabix there.

= Results
== Design
gc-io is a Rust library and one program, `gc-io`, with the commands `bgzip`, `tabix`, `view`, `index`, `norm` and `faidx` (@fig1). Records stay in the binary layout of BCF and BAM from reading to writing, as in htslib, so that formatting rules such as the printing of floating point numbers follow the same path. CRAM is decoded to BAM records; all codecs of CRAM 3.0 and 3.1 are implemented after the specification, including rANS 4×8 and Nx16, the adaptive arithmetic coder, fqzcomp qualities and the name tokeniser. Deflate decoding uses an own decoder; compression uses zlib-rs, a Rust port of zlib. Every speed change has a switch that restores the previous way with the same output.

== Identical output
Each case of @tab1 was run with gc-io and with the original program («ver_bgzip», «ver_tabix», «ver_bcftools», «ver_samtools») on the same input. The MD5 of the output was compared; for BGZF-compressed outputs and indexes, whose block boundaries depend on the compressor, the decompressed content was compared. The output was identical in «n_ident» of «n_rows» measurements. The cases cover decompression and compression of the HG002 call set of the Genome in a Bottle Consortium [@giab] (4.05 million records), Tabix and CSI indexes, conversion between VCF and BCF for HG002 and for chromosome 22 of the 1000 Genomes Project with 2,504 samples [@kg], BCF indexes, splitting and left-aligning variants with `norm`, BAM to SAM and BAM indexes for a 1000 Genomes low-coverage genome, three CRAM files of NA12878 from the high-coverage 1000 Genomes set [@kghc] in CRAM 3.0, 3.1 normal and 3.1 archive, and the FASTA index of GRCh38.

== Speed
Wall time was measured «repeats» times per case and program, in interleaved rounds, with the input in the page cache and the output discarded (@fig2, @tab1). With one thread gc-io was faster in «faster_1» of «cases_1» cases, from «min_1»× to «max_1»× (median «med_1»×); with four threads in «faster_4» of «cases_4» cases, from «min_4»× to «max_4»× (median «med_4»×). The largest gains are on chromosome 22 of the 1000 Genomes Project: normalisation («norm_split_kg22_4_x»× with four threads), where lines that are already in the notation of htslib pass through without being rebuilt; conversion from VCF to BCF («vcf2bcf_kg22_1_x»× with one thread), where genotype-only lines are encoded in one pass; and the CSI index («tabix_csi_kg22_4_x»× with four threads), which tabix builds on one thread. Summed over all cases, gc-io used «cpu_sum_1_g» s of CPU time with one thread against «cpu_sum_1_o» s for the originals, and «cpu_sum_4_g» s against «cpu_sum_4_o» s with four threads.

#figure(placement: top, scope: "parent", image("fig2.svg", width: 100%), caption: [*Wall time per case.* Every timed run of gc-io (gold) and of the original program (grey), «repeats» runs each, on a logarithmic axis. A: one thread. B: four threads (`faidx` has no threads and appears in A only). Data: `validation/results/cloud-x86/runs.tsv`; machine: «ver_machine».]) <fig2>

#figure(placement: top, scope: "parent", kind: table, caption: [All cases with one and four threads: median wall time in seconds of gc-io and of the original, and the factor original / gc-io. Same: output identical in every measurement of the case. Data: `validation/results/cloud-x86/summary.tsv`.], «table_speed») <tab1>

== Robustness
Corrupted input must give an error, not a crash or a wrong result. The tests of the repository change compressed blocks of small BAM, CRAM and BGZF files at random (200 times per block of every CRAM test file and 300 times per whole file), and feed corrupted Deflate streams to the own decoder and to zlib-rs: where zlib-rs decodes a stream to the expected length, gc-io must give the same bytes, and otherwise an error. No run crashed. Every error has a stable code with cause and fix (`gc-io explain`).

== Run log
With `--log`, every command writes a log in the schema `genome.log.v1`: version, platform, parameters and switches, input files with size, every automatic decision with its reason (for example the index format or the way a conversion takes), counts in and out and the files written. The same data are available to agents through an MCP server (`gc-io mcp`).

= Discussion
gc-io shows that the formats of htslib can be rebuilt in a memory-safe language with the same output, not only the same meaning. This matters where results are compared by checksum, where pipelines are migrated step by step, and where a later reader must reproduce an earlier file exactly. Byte identity also turned out to be a strict test: special cases of bcftools 1.19 that a comparison of meaning would accept, such as a missing AD field that becomes `.,.` when a site is split or the printing of floating point values, had to be rebuilt to reach the same bytes. One deliberate difference remains: where a sample lacks the GT field, bcftools 1.19 writes "-65" when converting BCF back to VCF, gc-io writes ".".

The speed comes from three sources: work in threads where htslib runs on one thread (CSI index, SAM formatting), less work per record (lines in htslib notation pass through `norm` and BCF conversion unchanged after a strict check), and an own Deflate decoder. gc-io is slower than the original in «cases_slow» of «n_rows» measurements, all with one thread: decompression of HG002, where bgzip uses libdeflate, conversion of the HG002 BCF to VCF, and CRAM 3.1 archive, whose arithmetic coder needs two divisions per symbol in both implementations.

= Limitations of the study
Identity was measured on the data and operations of @tab1 against htslib, samtools and bcftools 1.19; other versions of htslib may write differently, and options that gc-io does not offer were not compared. Compressed output is not byte-identical to bgzip, because gc-io compresses with zlib-rs and bgzip with libdeflate, and its files are about 5 % larger; their content is identical. gc-io reads CRAM but does not write it, and `norm` does not join records (`-m+`). The speed was measured on one Linux machine with four threads; other machines, in particular ARM processors, give other factors. The robustness tests use random changes, which cannot prove the absence of all failures.

= Methods
== Cases and data
The cases are listed in `validation/cases.tsv` with the command of gc-io and of the original. Data: GIAB HG002 small-variant calls on GRCh38 (4.05 million records); 1000 Genomes phase 3 chromosome 22 (release 20130502, GRCh37, 2,504 samples); the 1000 Genomes phase 3 low-coverage alignment of HG00096, chromosome 20; NA12878 chr20:30–32 Mb (970,000 reads) from the 1000 Genomes high-coverage set, as CRAM 3.0 and written as CRAM 3.1 normal and archive with samtools; and the GRCh38 analysis set with decoys and HLA contigs. BCF inputs were written once with bcftools.

== Measurement
`gc-io-validate bench` reads every input once before measuring, so that both programs find it in the page cache, then runs gc-io and the original alternately, «repeats» timed rounds and one round that checks the output. Timed runs write to the null device; the check round hashes the output with MD5 (or the decompressed output, or the index file). Wall time is measured from start to exit, CPU time (user and system) and peak memory come from `wait4`. The table reports the median of the timed runs. Programs: «ver_gc-io», «ver_bgzip», «ver_bcftools», «ver_samtools»; machine: «ver_machine». All numbers in this report are produced by `gc-io-validate` from the files under `validation/results`.

= Resource availability
*Lead contact:* Peter Jungwirth, PJ Labs (info\@pjlabs.dev).

*Materials availability:* This study did not generate new materials.

*Data and code availability:* The source code of gc-io and gc-io-validate, the list of cases and all result tables are available at https://github.com/pjlabsdev/gc-io under the MIT licence (DOI «doi»). The GIAB, 1000 Genomes and GRCh38 data are public.

= Acknowledgements
The author thanks the authors of htslib, samtools and bcftools for the reference implementation and the specifications, and the Genome in a Bottle Consortium and the 1000 Genomes Project for making their data available.

= Declaration of interests
The author declares no competing interests.

= References
«refs»
