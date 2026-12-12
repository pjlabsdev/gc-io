# Validation

Every number in the README, in the function figure (`docs/ablauf.html`) and in the software report
comes from the files under `validation/results`, written by `gc-io-validate`
([docs/manual/validate.md](../docs/manual/validate.md)). Tests compare the pages with these files.

## What counts as right

gc-io reads and writes file formats. For a format, the specification together with its reference
implementation defines the right output: htslib 1.19 with samtools, bcftools, bgzip and tabix 1.19
(SAMv1, CRAMv3, VCFv4.x/BCF2, BGZF, TBI, CSI and BAI specifications of hts-specs). gc-io must write
exactly the same bytes. Checks that do not depend on htslib:

- Every BGZF block is checked against its CRC-32 and length; every CRAM block and container against
  its CRC-32; every CRAM slice against the MD5 of its reference.
- The own Deflate decoder is compared with zlib-rs, an independent implementation, on valid and on
  corrupted streams (`cargo test`, `GCIO_FUZZ_N` sets the number of cases).
- Robustness tests corrupt every compressed CRAM block and whole files: the program must end with
  an error code, never crash and never return wrong data silently.

## Data

`gc-io-validate bench --data DIR` expects these files in `DIR` (links are fine):

| File | Content | Source |
|---|---|---|
| `hg002.vcf.gz`, `hg002.vcf` | Genome in a Bottle HG002 small-variant VCF, GRCh38, one sample, 4.05 million records | GIAB release folder AshkenazimTrio/HG002_NA24385_son |
| `hg002.bcf` | the same, written by `bcftools view -Ob` 1.19 | |
| `kg22.vcf.gz` | 1000 Genomes phase 3 (release 20130502), chromosome 22, 2504 samples, GRCh37 | ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ |
| `kg22.bcf` | the same, written by `bcftools view -Ob` 1.19 | |
| `hg00096_chr20.bam` | 1000 Genomes phase 3 low-coverage HG00096, chromosome 20, GRCh37 (2.9 million reads) | ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/data/HG00096/alignment/ |
| `na12878_chr20_30.cram` | 1000 Genomes high-coverage NA12878, chr20:30-32 Mb (970,000 reads), CRAM 3.0 | ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/data/ |
| `na12878_chr20_31.cram`, `_31a.cram` | the same written by samtools 1.19 as CRAM 3.1 `normal` and `archive` | |
| `GRCh38.fa` (+ `.fai`) | GRCh38_full_analysis_set_plus_decoy_hla | ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/ |

## Results

| Folder | Machine |
|---|---|
| `results/cloud-x86` | cloud machine, x86-64, 4 threads, 15 GB, Linux; originals samtools 1.19.2, bcftools 1.19, htslib 1.19 |

Each folder has `versions.tsv`, `runs.tsv` (every timed run) and `summary.tsv` (median per case).
