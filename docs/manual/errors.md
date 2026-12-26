# Error codes

Every error message of gc-io starts with a stable code, for example `GCIO-B002: file ends inside a block`. The numbers are never reused. With `--log PREFIX` the run log carries the code with what happened, the cause and what to do (event `error`); `gc-io explain CODE` prints the same, and the MCP tool `explain` returns it.

| Code | What | Cause | What to do |
|---|---|---|---|
| GCIO-B001 | BGZF block header damaged | The file is not BGZF (for example plain gzip or text), or its header is destroyed | Compress it again with `gc-io bgzip`; decompress plain gzip first |
| GCIO-B002 | BGZF file ends inside a block | The file is truncated (write aborted, incomplete copy) | Create or copy the file again |
| GCIO-B003 | Block cannot be decompressed | Compressed data damaged or ISIZE wrong | Create the file again; check the disk |
| GCIO-B004 | CRC32 of a block wrong | Bit error on the disk or during transfer | Copy the file again; check the disk |
| GCIO-B005 | Virtual offset points nowhere | The index does not belong to the file (file changed after indexing) | Build the index again |
| GCIO-B006 | Block does not fit in 64 KiB | Internal error while compressing | Report it with the diagnostic package (`gc-io diag PREFIX`) to PJ Labs |
| GCIO-I001 | Index damaged or missing | The file is not TBI/CSI/BAI, is truncated, or the index file is missing | Build the index again (`gc-io index`, `gc-io tabix`) |
| GCIO-I002 | Input not sorted | Positions decrease within a chromosome, or a chromosome comes in two parts | Sort the input by position |
| GCIO-I003 | Region invalid | Unknown chromosome or start after end | Check how the region is written (`chr1:100-200`) |
| GCIO-V001 | VCF header missing or damaged | No `#CHROM` line or a broken meta line | Check the header of the file |
| GCIO-V002 | VCF data line invalid | Too few columns, position not a number | Check the line named in the message |
| GCIO-V003 | Number of values does not fit the header | When splitting multiallelic sites (`norm -m-`) an INFO or FORMAT field with Number=A, R or G does not have as many values as the line has alleles (bcftools stops here as well) | Check the field in the named line or write the file again with the program that made it |
| GCIO-C001 | BCF damaged | Wrong magic, truncated record | Create the file again |
| GCIO-C002 | BCF field not declared | INFO/FORMAT/FILTER or contig missing in the header | Add the missing header line |
| GCIO-A001 | BAM damaged | Wrong magic, truncated record | Create the file again |
| GCIO-F001 | Reference does not fit | FASTA missing, FAI missing or not matching | Run `gc-io faidx`, check the reference |
| GCIO-R001 | CRAM damaged | File truncated, CRC32 wrong or content contradictory | Create or copy the file again |
| GCIO-R002 | Reference does not fit the CRAM | The FASTA is another version than the one used for writing (MD5 of a slice differs) | Use the reference the CRAM was written with (compare `@SQ M5` in the header) |
| GCIO-R003 | CRAM variant not supported | Version or encoding not yet read (for example CRAM 2.x/4.0); all block methods of CRAM 3.0 and 3.1 are read | Report version and method to PJ Labs; until then convert to BAM with another program |
| GCIO-Q001 | File type not recognised | The file is not BAM, CRAM, SAM, VCF.gz or BCF (for example plain gzip, FASTQ or an empty file) | Check that the right file was given |

Errors outside a file format carry no code. A usage error (unknown option, option without its value, a number or `-O` type that cannot be read, unknown tabix preset) names the option and ends with exit code 2; any other error without a code (file not found, input missing) names the problem and ends with exit code 1.
