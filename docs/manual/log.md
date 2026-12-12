# Run log

`--log PREFIX` (anywhere on the command line) or `GCIO_LOG=PREFIX` writes the run log of one command as `PREFIX.log.jsonl` (one JSON object per line, for programs) and `PREFIX.log.txt` (for people). Both are written line by line at once, so an interrupted run stays readable.

Every event has `schema` (`genome.log.v1`), `seq` (1, 2, …), `t` (seconds since the start) and `kind`:

| kind | Fields | When |
|---|---|---|
| `header` | `tool`, `version`, `commit`, `platform`, `mode` (the command), `command` (arguments, file names without folders), `parameters`, `environment_set` (every `GCIO_*` variable that is set), `defaults` (every switch with its default), `inputs` (name, bytes, CRC-32; above 2 GiB of the first and last 64 MiB, named in `crc32_scope`) | first line |
| `begin` | `step` | the command starts |
| `decision` | `step`, `subject`, `decision`, `reason`, `values` | gc-io chose something on its own: the tabix preset from the file name, the index type, the way records take in `view` |
| `progress` | `step`, `done`, `total`, `eta_s` | long steps |
| `note` | `step`, `text` | free text |
| `end` | `step`, `seconds`, `peak_mb` (Linux), `counts` (e.g. `bytes_in`, `bytes_out`, `lines`, `split`, `realigned`, `skipped`, `sequences`) | the command ended |
| `error` | `code`, `message`, `what`, `cause`, `fix` | the command failed; see [errors.md](errors.md) |
| `end_run` | `ok`, `seconds`, `peak_mb`, `outputs` (name and bytes of every file written) | last line |

The log never holds file contents: no records, reads, sequences or genotypes, and no folder names. [diag.md](diag.md) packs it for a bug report; the MCP server reads and filters it ([mcp.md](mcp.md)).
