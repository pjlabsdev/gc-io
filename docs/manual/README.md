# gc-io manual

gc-io reads and writes the file formats of genome analysis: BGZF, BAM, CRAM, SAM text, VCF, VCF.gz, BCF, TBI, CSI, BAI, CRAI, FASTA and FAI. It is one program and one Rust library. Every output is byte-identical to htslib 1.19 (samtools, bcftools, bgzip, tabix 1.19); the measurements are in [validate.md](validate.md).

## Commands

| Command | Replaces | Page |
|---|---|---|
| `gc-io bgzip` | `bgzip` | [bgzip.md](bgzip.md) |
| `gc-io tabix` | `tabix` | [tabix.md](tabix.md) |
| `gc-io view` | `bcftools view`, `samtools view` | [view.md](view.md) |
| `gc-io index` | `bcftools index`, `samtools index` | [index-command.md](index-command.md) |
| `gc-io norm` | `bcftools norm` | [norm.md](norm.md) |
| `gc-io faidx` | `samtools faidx` | [faidx.md](faidx.md) |
| `gc-io quickcheck` | `samtools quickcheck` | [quickcheck.md](quickcheck.md) |
| `gc-io explain` | | [explain.md](explain.md) |
| `gc-io diag` | | [diag.md](diag.md) |
| `gc-io update` | | [update.md](update.md) |
| `gc-io mcp` | | [mcp.md](mcp.md) |

`gc-io-validate` measures gc-io against the originals: [validate.md](validate.md).

## Everything else

- [library.md](library.md): the Rust library (`gc_io::bgzf`, `bam`, `cram`, `vcf`, `index`, `fasta`).
- [log.md](log.md): the run log (`--log PREFIX`, schema `genome.log.v1`).
- [errors.md](errors.md): the stable error codes.
- [switches.md](switches.md): environment variables that switch single changes off.
- [How gc-io works](../ablauf.html) ([German](../ablauf.de.html)).

gc-io is for research use only.
