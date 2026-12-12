# gc-io diag

Packs the run log of a run into `PREFIX.diag.tar` for a bug report.

```
gc-io diag PREFIX
```

The archive holds `diag.log.jsonl`, `diag.log.txt` and `version.txt` (version, commit, system). It holds no file contents: the log never has records, sequences, genotypes or folder names. A run without `--log` has nothing to pack.
