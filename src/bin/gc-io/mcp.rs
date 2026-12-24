//! `gc-io mcp`: Model Context Protocol server over stdio (JSON-RPC 2.0, one message per line), so
//! that Claude and other agents can run gc-io and read what it did. It shows the same data as the
//! run log and the output files, never other data, and works only on this computer: it starts the
//! program itself as a child process and reads files, nothing goes over the network.
//! Tools: run_start, run_status, run_cancel (stops a run: the only changing action besides the
//! files a run writes), result_read, log_read, explain, version. Resources: the manual pages and the
//! log and output files of the runs it started.

use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::io::{BufRead, Write};
use std::process::{Child, Command, Stdio};

const PROTOCOL: &str = "2025-06-18";

/// commands a run may start
const COMMANDS: &[&str] = &["bgzip", "tabix", "view", "index", "norm", "faidx"];

/// manual pages, compiled in
pub const PAGES: &[(&str, &str)] = &[
    ("index", include_str!("../../../docs/manual/README.md")),
    ("bgzip", include_str!("../../../docs/manual/bgzip.md")),
    ("tabix", include_str!("../../../docs/manual/tabix.md")),
    ("view", include_str!("../../../docs/manual/view.md")),
    ("index-command", include_str!("../../../docs/manual/index-command.md")),
    ("norm", include_str!("../../../docs/manual/norm.md")),
    ("faidx", include_str!("../../../docs/manual/faidx.md")),
    ("quickcheck", include_str!("../../../docs/manual/quickcheck.md")),
    ("library", include_str!("../../../docs/manual/library.md")),
    ("log", include_str!("../../../docs/manual/log.md")),
    ("diag", include_str!("../../../docs/manual/diag.md")),
    ("explain", include_str!("../../../docs/manual/explain.md")),
    ("update", include_str!("../../../docs/manual/update.md")),
    ("mcp", include_str!("../../../docs/manual/mcp.md")),
    ("errors", include_str!("../../../docs/manual/errors.md")),
    ("switches", include_str!("../../../docs/manual/switches.md")),
    ("validate", include_str!("../../../docs/manual/validate.md")),
];

struct Run {
    prefix: String,
    child: Child,
    cancelled: bool,
}

struct Server {
    runs: BTreeMap<String, Run>,
    next: u64,
}

fn tools() -> Value {
    let s = |props: Value, req: &[&str]| json!({"type": "object", "properties": props, "required": req});
    json!([
        {"name": "run_start", "title": "Start a gc-io command",
         "description": "Run one gc-io command on this computer: bgzip, tabix, view, index, norm or faidx, with the same arguments as on the command line (e.g. command=view, args=[\"-O\",\"b\",\"-o\",\"out.bcf\",\"in.vcf.gz\"]). The run log is written to PREFIX.log.jsonl and PREFIX.log.txt, standard output to PREFIX.stdout. Returns a run_id.",
         "inputSchema": s(json!({"command": {"type": "string", "enum": COMMANDS}, "args": {"type": "array", "items": {"type": "string"}}, "prefix": {"type": "string", "description": "prefix of the log files, e.g. /data/out/run1"}}), &["command", "args", "prefix"]),
         "annotations": {"readOnlyHint": false, "destructiveHint": false, "openWorldHint": false}},
        {"name": "run_status", "title": "Status and progress of a run",
         "description": "State (running, finished, failed, interrupted, cancelled), last step, progress with estimated time left, and the error with its code if the run failed. Give run_id, or prefix for any run with a log.",
         "inputSchema": s(json!({"run_id": {"type": "string"}, "prefix": {"type": "string"}}), &[]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "run_cancel", "title": "Stop a run",
         "description": "Stops a run that this server started. Partial output files stay; the log ends without end_run.",
         "inputSchema": s(json!({"run_id": {"type": "string"}}), &["run_id"]),
         "annotations": {"readOnlyHint": false, "destructiveHint": true, "openWorldHint": false}},
        {"name": "result_read", "title": "Read the result of a run",
         "description": "What a finished run produced: the counts of its step (records, lines split, realigned …), the files it wrote with their size, and the first lines of its standard output (at most `lines`, default 20; text only).",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "lines": {"type": "integer"}}), &["prefix"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "log_read", "title": "Read and filter the run log",
         "description": "Events of PREFIX.log.jsonl (schema genome.log.v1), filtered by kind (header, begin, end, progress, decision, note, error, end_run), step, text contained, and events after a sequence number. At most limit events (default 200), the last ones when more match.",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "kind": {"type": "string"}, "step": {"type": "string"}, "contains": {"type": "string"}, "after_seq": {"type": "integer"}, "limit": {"type": "integer"}}), &["prefix"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "explain", "title": "Explain an error code or a run",
         "description": "With code (e.g. GCIO-B002): what it means, the cause and what to do. With prefix: every decision the run took with its reason, and every error with its explanation.",
         "inputSchema": s(json!({"code": {"type": "string"}, "prefix": {"type": "string"}}), &[]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "version", "title": "Program version",
         "description": "Version and commit of gc-io, the log schema, the formats it reads and writes, and the switches it knows with their defaults.",
         "inputSchema": s(json!({}), &[]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}}
    ])
}

fn read_log(prefix: &str) -> Result<Vec<Value>, String> {
    let p = format!("{prefix}.log.jsonl");
    let s = std::fs::read_to_string(&p).map_err(|e| format!("{p}: {e}"))?;
    Ok(s.lines().filter_map(|l| serde_json::from_str(l).ok()).collect())
}

fn str_arg<'a>(a: &'a Value, k: &str) -> Option<&'a str> {
    a.get(k).and_then(|v| v.as_str()).filter(|s| !s.is_empty())
}

fn code_info(c: gc_io::fehler::Code) -> Value {
    let (what, cause, fix) = c.info();
    json!({"code": c.name(), "what": what, "cause": cause, "fix": fix})
}

impl Server {
    fn status_of(&mut self, run_id: Option<&str>, prefix: Option<&str>) -> Result<Value, String> {
        let (prefix, mut state) = match run_id {
            Some(id) => {
                let r = self.runs.get_mut(id).ok_or(format!("unknown run_id {id}"))?;
                let st = match r.child.try_wait() {
                    Ok(None) => "running",
                    Ok(Some(_)) if r.cancelled => "cancelled",
                    Ok(Some(e)) if e.success() => "finished",
                    Ok(Some(_)) => "failed",
                    Err(_) => "unknown",
                };
                (r.prefix.clone(), Some(st))
            }
            None => (prefix.ok_or("give run_id or prefix")?.to_string(), None),
        };
        let ev = read_log(&prefix).unwrap_or_default();
        let last = |k: &str| ev.iter().rev().find(|e| e["kind"] == k).cloned();
        let err = last("error");
        let end = last("end_run");
        if state.is_none() {
            state = Some(if err.is_some() {
                "failed"
            } else if end.is_some() {
                "finished"
            } else if ev.is_empty() {
                "no log"
            } else {
                "running or interrupted"
            });
        }
        let step = ev.iter().rev().find(|e| e["kind"] == "begin" || e["kind"] == "end").map(|e| json!({"step": e["step"], "kind": e["kind"], "t": e["t"]}));
        Ok(json!({"prefix": prefix, "state": state, "progress": last("progress"), "last_step": step, "error": err, "end": end, "events": ev.len()}))
    }

    fn call(&mut self, name: &str, a: &Value) -> Result<Value, String> {
        match name {
            "run_start" => {
                let cmd = str_arg(a, "command").ok_or("command missing")?;
                if !COMMANDS.contains(&cmd) {
                    return Err(format!("command must be one of {}", COMMANDS.join(", ")));
                }
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let args: Vec<String> = a.get("args").and_then(|v| v.as_array()).ok_or("args missing")?.iter().filter_map(|x| x.as_str().map(|s| s.to_string())).collect();
                let out = std::fs::File::create(format!("{prefix}.stdout")).map_err(|e| format!("{prefix}.stdout: {e}"))?;
                let exe = std::env::current_exe().map_err(|e| e.to_string())?;
                let child = Command::new(exe)
                    .args(["--log", prefix, cmd])
                    .args(&args)
                    .env("GCIO_NO_UPDATE", "1")
                    .stdin(Stdio::null())
                    .stdout(out)
                    .stderr(Stdio::null())
                    .spawn()
                    .map_err(|e| e.to_string())?;
                self.next += 1;
                let id = format!("run{}", self.next);
                self.runs.insert(id.clone(), Run { prefix: prefix.into(), child, cancelled: false });
                Ok(json!({"run_id": id, "prefix": prefix, "log": format!("{prefix}.log.jsonl"), "stdout": format!("{prefix}.stdout")}))
            }
            "run_status" => self.status_of(str_arg(a, "run_id"), str_arg(a, "prefix")),
            "run_cancel" => {
                let id = str_arg(a, "run_id").ok_or("run_id missing")?;
                let r = self.runs.get_mut(id).ok_or(format!("unknown run_id {id}"))?;
                let was = matches!(r.child.try_wait(), Ok(None));
                if was {
                    r.cancelled = true;
                    let _ = r.child.kill();
                    let _ = r.child.wait();
                }
                Ok(json!({"run_id": id, "stopped": was, "note": if was { "run stopped; partial files stay" } else { "the run had already ended" }}))
            }
            "result_read" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let ev = read_log(prefix)?;
                let end = ev.iter().rev().find(|e| e["kind"] == "end_run").cloned().ok_or(format!("{prefix}: the run has not finished"))?;
                let counts = ev.iter().rev().find(|e| e["kind"] == "end").map(|e| e["counts"].clone());
                let n = a.get("lines").and_then(|v| v.as_u64()).unwrap_or(20) as usize;
                let head: Option<Vec<String>> = std::fs::read(format!("{prefix}.stdout")).ok().and_then(|b| {
                    let b = &b[..b.len().min(1 << 20)];
                    std::str::from_utf8(b).ok().map(|s| s.lines().take(n).map(|l| l.to_string()).collect())
                });
                Ok(json!({"ok": end["ok"], "seconds": end["seconds"], "outputs": end["outputs"], "counts": counts, "stdout_head": head}))
            }
            "log_read" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let ev = read_log(prefix)?;
                let limit = a.get("limit").and_then(|v| v.as_u64()).unwrap_or(200) as usize;
                let after = a.get("after_seq").and_then(|v| v.as_u64()).unwrap_or(0);
                let (kind, step, contains) = (str_arg(a, "kind"), str_arg(a, "step"), str_arg(a, "contains"));
                let m: Vec<&Value> = ev
                    .iter()
                    .filter(|e| e["seq"].as_u64().unwrap_or(0) > after)
                    .filter(|e| kind.is_none_or(|k| e["kind"] == k))
                    .filter(|e| step.is_none_or(|s| e["step"] == s))
                    .filter(|e| contains.is_none_or(|c| e.to_string().contains(c)))
                    .collect();
                let n = m.len();
                Ok(json!({"matched": n, "returned": n.min(limit), "events": m[n.saturating_sub(limit)..]}))
            }
            "explain" => {
                if let Some(c) = str_arg(a, "code") {
                    let code = gc_io::fehler::Code::from_name(c).ok_or(format!("unknown code {c}"))?;
                    return Ok(code_info(code));
                }
                let prefix = str_arg(a, "prefix").ok_or("give code or prefix")?;
                let ev = read_log(prefix)?;
                let decisions: Vec<&Value> = ev.iter().filter(|e| e["kind"] == "decision").collect();
                let errors: Vec<Value> = ev
                    .iter()
                    .filter(|e| e["kind"] == "error")
                    .map(|e| {
                        let info = e["code"].as_str().and_then(gc_io::fehler::Code::from_name).map(code_info);
                        json!({"message": e["message"], "explanation": info})
                    })
                    .collect();
                let summary: Vec<String> = decisions
                    .iter()
                    .map(|d| format!("{} {}: {} because {}", d["step"].as_str().unwrap_or(""), d["subject"].as_str().unwrap_or(""), d["decision"].as_str().unwrap_or(""), d["reason"].as_str().unwrap_or("")))
                    .collect();
                Ok(json!({"summary": summary, "decisions": decisions, "errors": errors}))
            }
            "version" => Ok(json!({
                "tool": "gc-io", "version": gc_io::VERSION, "commit": option_env!("GCIO_COMMIT").unwrap_or("unknown"),
                "log_schema": crate::runlog::SCHEMA,
                "reads": ["BGZF", "BAM", "BAI", "CSI", "CRAM 3.0", "CRAM 3.1", "VCF", "VCF.gz", "BCF", "TBI", "FASTA", "FAI"],
                "writes": ["BGZF", "BAI", "CSI", "TBI", "SAM", "VCF", "VCF.gz", "BCF", "FAI"],
                "switches": crate::runlog::KNOBS.iter().map(|(k, d)| json!({"name": k, "default": d})).collect::<Vec<_>>(),
            })),
            _ => Err(format!("unknown tool {name}")),
        }
    }

    fn resources(&self) -> Value {
        let mut v: Vec<Value> = PAGES.iter().map(|(n, _)| json!({"uri": format!("gc-io://manual/{n}"), "name": format!("manual: {n}"), "mimeType": "text/markdown"})).collect();
        for (id, r) in &self.runs {
            for (ext, mime) in [("log.jsonl", "application/jsonl"), ("log.txt", "text/plain"), ("stdout", "text/plain")] {
                let p = format!("{}.{ext}", r.prefix);
                if std::path::Path::new(&p).is_file() {
                    v.push(json!({"uri": format!("file://{}", abs(&p)), "name": format!("{id}: {ext}"), "mimeType": mime}));
                }
            }
        }
        json!(v)
    }

    fn read_resource(&self, uri: &str) -> Result<Value, String> {
        if let Some(n) = uri.strip_prefix("gc-io://manual/") {
            let (_, t) = PAGES.iter().find(|(k, _)| *k == n).ok_or(format!("no manual page {n}"))?;
            return Ok(json!({"contents": [{"uri": uri, "mimeType": "text/markdown", "text": t}]}));
        }
        let p = uri.strip_prefix("file://").ok_or("unknown resource")?;
        // only the log and output of runs started here
        let ok = self.runs.values().any(|r| {
            let rp = abs(&r.prefix);
            ["log.jsonl", "log.txt", "stdout"].iter().any(|e| p == format!("{rp}.{e}"))
        });
        if !ok {
            return Err("only the log and standard output of runs started by this server can be read".into());
        }
        let b = std::fs::read(p).map_err(|e| format!("{p}: {e}"))?;
        let t = String::from_utf8_lossy(&b[..b.len().min(4 << 20)]).into_owned();
        Ok(json!({"contents": [{"uri": uri, "text": t}]}))
    }

    fn handle(&mut self, m: &Value) -> Option<Value> {
        let id = m.get("id").cloned();
        let method = m["method"].as_str().unwrap_or("");
        let p = &m["params"];
        let res: Result<Value, (i64, String)> = match method {
            "initialize" => Ok(json!({
                "protocolVersion": p["protocolVersion"].as_str().unwrap_or(PROTOCOL),
                "capabilities": {"tools": {"listChanged": false}, "resources": {"listChanged": false}},
                "serverInfo": {"name": "gc-io", "title": "gc-io genome file formats", "version": gc_io::VERSION},
                "instructions": "Genome file formats on this computer: compress and decompress BGZF, build and query TBI/CSI/BAI indexes, convert VCF/BCF, BAM and CRAM to text, left-align and split variants, index FASTA. Output is byte-identical to htslib 1.19 (samtools, bcftools, bgzip, tabix). Start with run_start, follow with run_status, then read result_read; explain gives the meaning of error codes. Research use only."
            })),
            "ping" => Ok(json!({})),
            "tools/list" => Ok(json!({"tools": tools()})),
            "tools/call" => {
                let name = p["name"].as_str().unwrap_or("");
                let args = p.get("arguments").cloned().unwrap_or(json!({}));
                Ok(match self.call(name, &args) {
                    Ok(v) => json!({"content": [{"type": "text", "text": serde_json::to_string_pretty(&v).unwrap_or_default()}], "structuredContent": v, "isError": false}),
                    Err(e) => json!({"content": [{"type": "text", "text": e}], "isError": true}),
                })
            }
            "resources/list" => Ok(json!({"resources": self.resources()})),
            "resources/read" => self.read_resource(p["uri"].as_str().unwrap_or("")).map_err(|e| (-32002, e)),
            _ if id.is_none() => return None,
            _ => Err((-32601, format!("method not found: {method}"))),
        };
        let id = id?;
        Some(match res {
            Ok(r) => json!({"jsonrpc": "2.0", "id": id, "result": r}),
            Err((c, e)) => json!({"jsonrpc": "2.0", "id": id, "error": {"code": c, "message": e}}),
        })
    }
}

fn abs(p: &str) -> String {
    let pb = std::path::Path::new(p);
    let full = if pb.is_absolute() { pb.to_path_buf() } else { std::env::current_dir().map(|d| d.join(pb)).unwrap_or(pb.to_path_buf()) };
    full.to_string_lossy().into_owned()
}

pub fn run() {
    let mut s = Server { runs: BTreeMap::new(), next: 0 };
    let stdin = std::io::stdin();
    let mut out = std::io::stdout().lock();
    for line in stdin.lock().lines() {
        let Ok(line) = line else { break };
        if line.trim().is_empty() {
            continue;
        }
        let reply = match serde_json::from_str::<Value>(&line) {
            Ok(Value::Array(batch)) => {
                let r: Vec<Value> = batch.iter().filter_map(|m| s.handle(m)).collect();
                if r.is_empty() {
                    None
                } else {
                    Some(json!(r))
                }
            }
            Ok(m) => s.handle(&m),
            Err(e) => Some(json!({"jsonrpc": "2.0", "id": null, "error": {"code": -32700, "message": format!("parse error: {e}")}})),
        };
        if let Some(r) = reply {
            let _ = writeln!(out, "{r}");
            let _ = out.flush();
        }
    }
    // runs started here end with the server
    for r in s.runs.values_mut() {
        if matches!(r.child.try_wait(), Ok(None)) {
            let _ = r.child.kill();
        }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_tool_has_a_manual_section() {
        let doc = include_str!("../../../docs/manual/mcp.md");
        for t in super::tools().as_array().unwrap() {
            let n = t["name"].as_str().unwrap();
            assert!(doc.contains(&format!("## {n}")), "tool {n} missing in docs/manual/mcp.md");
        }
    }
}
