# gc-io quickcheck

Checks quickly whether files are complete, like `samtools quickcheck`: the type is recognised, the header can be read and a BAM, VCF.gz, BCF or CRAM ends with its end-of-file marker. A file cut off while writing or copying lacks that marker. Only the start and the last bytes are read, so a 100 GB BAM takes milliseconds.

```
gc-io quickcheck [-v] [-q] [-u] FILE...
```

- `-v` also prints the name of every failing file on standard output, `-vv` also says which files are ok.
- `-q` suppresses the messages.
- `-u` accepts BAM, CRAM and SAM files without references in the header (unmapped input).

Messages and exit status are those of samtools 1.19; the status adds up the bits of all files:

| Bit | Message |
|---|---|
| 2 | `FILE could not be opened for reading.` |
| 4 | `FILE was not identified as sequence data.` |
| 8 | `FILE caused an error whilst reading its header.` or `FILE had no targets in header.` |
| 16 | `FILE was missing EOF block when one should be present.` |

Unlike samtools, VCF.gz and BCF files pass as well (samtools refuses them with bit 4). Checked against samtools 1.19 on a complete and a cut BAM and CRAM, a missing file, a SAM without header and a VCF.gz.

In the library the check is `gc_io::quickcheck::check(path)`, which returns the format and the number of references, or an error with a stable code: `GCIO-B002` (BGZF end-of-file block missing), `GCIO-R001` (CRAM end-of-file container missing), `GCIO-Q001` (type not recognised), see [errors.md](errors.md).
