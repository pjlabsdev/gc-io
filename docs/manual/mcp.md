# gc-io mcp

`gc-io mcp` is a Model Context Protocol server over standard input and output (JSON-RPC 2.0, one message per line), so that Claude and other agents can run gc-io and read what it did. It works only on this computer: it starts gc-io itself as a child process and reads files. It shows the same data as the run log ([log.md](log.md)) and the output files.

Example for a client configuration:

```json
{"mcpServers": {"gc-io": {"command": "/path/to/gc-io", "args": ["mcp"]}}}
```

## run_start

Starts one command (`bgzip`, `tabix`, `view`, `index`, `norm`, `faidx`) with `args` as on the command line. The run log goes to `PREFIX.log.jsonl` and `PREFIX.log.txt`, standard output to `PREFIX.stdout`. Returns `run_id`. Writes the files the command writes; nothing else.

## run_status

State (`running`, `finished`, `failed`, `cancelled`, or from the log alone `running or interrupted`), last step, last progress event, the error with its code, the `end_run` event. Takes `run_id`, or `prefix` for any run with a log.

## run_cancel

Stops a run this server started (the only action that changes something besides the files of a run). Partial files stay; the log ends without `end_run`.

## result_read

For a finished run: `ok`, seconds, the files written with their size, the counts of the step and the first `lines` lines (default 20) of standard output.

## log_read

Events of the run log, filtered by `kind`, `step`, `contains` (text) and `after_seq`; at most `limit` (default 200), the last ones when more match.

## explain

With `code`: what the error code means, the cause and what to do ([errors.md](errors.md)). With `prefix`: every decision of the run with its reason and every error with its explanation.

## version

Version, commit, log schema, the formats gc-io reads and writes, and every switch with its default ([switches.md](switches.md)).

## Resources

`gc-io://manual/<page>` for every page of this manual, and the log and standard output of every run the server started (`file://…`). Other files cannot be read through the server.
