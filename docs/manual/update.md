# gc-io update

Looks for a newer release on GitHub and installs it into the folder of the program.

```
gc-io update            # install the newest release
gc-io update --check    # only look: exit code 0 = up to date, 10 = newer release available
```

- At the start of a command in a terminal gc-io asks GitHub (3 s at most, at most once a day) and offers a newer release (`[y/N]`, default no). Without a terminal (pipelines, apps, the MCP server) nothing is asked and nothing goes to the network.
- `GCIO_NO_UPDATE=1` switches the check at the start off.
- The only request is `GET api.github.com/repos/pjlabsdev/gc-io/releases/latest`; nothing about you or your files is sent.
- A program built from source is not replaced; update it with `git pull` and `cargo build --release`.
