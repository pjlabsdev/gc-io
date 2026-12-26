//! Run log, schema genome.log.v1 (`--log PREFIX` or `GCIO_LOG=PREFIX`): one event stream per run,
//! written line by line at once as PREFIX.log.jsonl (for programs) and PREFIX.log.txt (for people),
//! so that an interrupted run stays readable. Header with version, commit, platform, all parameters,
//! every switch with its default and the inputs with size and CRC-32; the command as one step with
//! start, end, time, peak memory and counts; every automatic decision with its reason; progress
//! with an estimate of the time left; errors with their stable code. The log never holds file
//! contents (no records, sequences or genotypes) and no folder names.

use serde_json::{json, Map, Value};
use std::io::Write;
use std::sync::Mutex;
use std::time::Instant;

pub const SCHEMA: &str = "genome.log.v1";

struct Sink {
    json: std::fs::File,
    txt: std::fs::File,
    seq: u64,
}

static SINK: Mutex<Option<Sink>> = Mutex::new(None);
static T0: std::sync::OnceLock<Instant> = std::sync::OnceLock::new();
/// counts of the running step, filled by the command
static COUNTS: Mutex<Option<Map<String, Value>>> = Mutex::new(None);
/// files the command wrote
static OUTPUTS: Mutex<Vec<String>> = Mutex::new(Vec::new());

pub fn secs() -> f64 {
    T0.get_or_init(Instant::now).elapsed().as_secs_f64()
}

/// open PREFIX.log.jsonl and PREFIX.log.txt (replacing older ones)
pub fn start(prefix: &str) -> std::io::Result<()> {
    secs();
    let json = std::fs::File::create(format!("{prefix}.log.jsonl"))?;
    let txt = std::fs::File::create(format!("{prefix}.log.txt"))?;
    *SINK.lock().unwrap() = Some(Sink { json, txt, seq: 0 });
    Ok(())
}

pub fn active() -> bool {
    SINK.lock().map(|s| s.is_some()).unwrap_or(false)
}

/// one event: `kind` plus the fields of `v` (an object) in the JSON line, `text` in the text line
pub fn emit(kind: &str, v: Value, text: &str) {
    let Ok(mut guard) = SINK.lock() else { return };
    let Some(s) = guard.as_mut() else { return };
    s.seq += 1;
    let t = secs();
    let mut o = json!({"schema": SCHEMA, "seq": s.seq, "t": (t * 1000.0).round() / 1000.0, "kind": kind});
    if let (Some(m), Value::Object(add)) = (o.as_object_mut(), v) {
        for (k, x) in add {
            m.insert(k, x);
        }
    }
    let _ = s.json.write_all(format!("{o}\n").as_bytes());
    let _ = s.txt.write_all(format!("[{t:8.1}s] {kind:<8} {text}\n").as_bytes());
}

pub fn note(step: &str, text: &str) {
    emit("note", json!({"step": step, "text": text}), &format!("{step}: {text}"));
}

/// an error; with a stable code (`GCIO-…`) the event carries what happened, the cause and the fix
pub fn error(msg: &str) {
    let c = gc_io::fehler::Code::from_message(msg);
    let info = c.map(|c| c.info());
    emit(
        "error",
        json!({"code": c.map(|c| c.name()), "message": msg, "what": info.map(|i| i.0), "cause": info.map(|i| i.1), "fix": info.map(|i| i.2)}),
        &format!("{msg}{}", info.map(|i| format!(" | what to do: {}", i.2)).unwrap_or_default()),
    );
}

/// a decision the program took on its own: what, the reason and the values it looked at
pub fn decision(step: &str, subject: &str, what: &str, reason: &str, values: Value) {
    emit(
        "decision",
        json!({"step": step, "subject": subject, "decision": what, "reason": reason, "values": values}),
        &format!("{step} {subject}: {what} ({reason})"),
    );
}

/// `since`: start of the step in seconds of the run (secs()), for the estimate of the time left
pub fn progress(step: &str, done: u64, total: u64, since: f64) {
    if !active() {
        return;
    }
    let t = secs() - since;
    let left = if done > 0 && done < total { Some(((t / done as f64) * (total - done) as f64 * 10.0).round() / 10.0) } else { None };
    emit(
        "progress",
        json!({"step": step, "done": done, "total": total, "eta_s": left}),
        &format!("{step} {done}/{total}{}", left.map(|l| format!(", about {l:.0}s left")).unwrap_or_default()),
    );
}

/// bytes this process has read so far (Linux: /proc/self/io), for the progress of a step
fn bytes_read() -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/io").ok()?;
    s.lines().find_map(|l| l.strip_prefix("rchar:")).and_then(|v| v.trim().parse().ok())
}

/// sign of life for long steps: every 10 s a progress event with the bytes read of the inputs
/// (`total`) and the estimated time left; where the system does not tell the bytes read, only the
/// time. Runs until the program ends.
pub fn heartbeat(step: &str, total: u64) {
    if !active() {
        return;
    }
    let step = step.to_string();
    let since = secs();
    std::thread::spawn(move || loop {
        std::thread::sleep(std::time::Duration::from_secs(10));
        match bytes_read() {
            Some(done) if total > 0 => progress(&step, done.min(total), total, since),
            _ => emit("progress", json!({"step": step, "seconds": (secs() - since).round()}), &format!("{step} running for {:.0}s", secs() - since)),
        }
    });
}

/// a count of the running step (records, bytes, lines split …)
pub fn count(k: &str, v: impl Into<Value>) {
    if let Ok(mut c) = COUNTS.lock() {
        c.get_or_insert_with(Map::new).insert(k.to_string(), v.into());
    }
}

/// a file the command wrote; size goes into end_run
pub fn output(p: &str) {
    if let Ok(mut o) = OUTPUTS.lock() {
        o.push(p.to_string());
    }
}

/// peak resident memory in MB where the system tells it without extra libraries (Linux)
pub fn peak_mb() -> Option<f64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    let l = s.lines().find(|l| l.starts_with("VmHWM:"))?;
    let kb: f64 = l.split_whitespace().nth(1)?.parse().ok()?;
    Some((kb / 1024.0).round())
}

/// a step: `begin` writes its start, `end` its duration, peak memory and the counts
pub struct Step {
    name: String,
    t: f64,
}

pub fn begin(name: &str) -> Step {
    emit("begin", json!({"step": name}), name);
    Step { name: name.to_string(), t: secs() }
}

impl Step {
    pub fn end(self) {
        let d = secs() - self.t;
        let counts = COUNTS.lock().ok().and_then(|mut c| c.take()).unwrap_or_default();
        let txt = if counts.is_empty() {
            format!("{} {:.1}s", self.name, d)
        } else {
            format!("{} {:.1}s {}", self.name, d, counts.iter().map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>().join(" "))
        };
        emit("end", json!({"step": self.name, "seconds": (d * 1000.0).round() / 1000.0, "peak_mb": peak_mb(), "counts": counts}), &txt);
    }
}

/// CRC-32 of a file; above 2 GiB only of the first and last 64 MiB (named in `scope`), so that a
/// whole-genome file is not read twice
pub fn checksum(p: &str) -> Option<(u64, String, &'static str)> {
    use std::io::{Read, Seek, SeekFrom};
    let mut f = std::fs::File::open(p).ok()?;
    let size = f.metadata().ok()?.len();
    let mut c = crc32fast::Hasher::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut feed = |f: &mut std::fs::File, mut n: u64| -> Option<()> {
        while n > 0 {
            let k = f.read(&mut buf[..(n.min(1 << 20)) as usize]).ok()?;
            if k == 0 {
                break;
            }
            c.update(&buf[..k]);
            n -= k as u64;
        }
        Some(())
    };
    let part: u64 = 64 << 20;
    let scope = if size > (2u64 << 30) {
        feed(&mut f, part)?;
        f.seek(SeekFrom::Start(size - part)).ok()?;
        feed(&mut f, part)?;
        "first and last 64 MiB"
    } else {
        feed(&mut f, size)?;
        "whole file"
    };
    Some((size, format!("{:08x}", c.finalize()), scope))
}

fn base(p: &str) -> String {
    p.rsplit(['/', '\\']).next().unwrap_or(p).to_string()
}

/// description of a file for the header: name without folders, size, CRC-32
pub fn file_info(p: &str) -> Value {
    match checksum(p) {
        Some((size, crc, scope)) => json!({"name": base(p), "bytes": size, "crc32": crc, "crc32_scope": scope}),
        None => json!({"name": base(p), "bytes": Value::Null}),
    }
}

/// every switch the program reads, with its default; the header lists them all and which are set
pub const KNOBS: &[(&str, &str)] = &[
    ("GCIO_INFLATE", "1 (own Deflate decoder; 0: zlib-rs)"),
    ("GCIO_CRC", "1 (CRC-32 in three chains on ARM; 0: crc32fast)"),
    ("GCIO_DURCHREICHEN", "1 (norm passes lines already in htslib form through; 0: always the full way)"),
    ("GCIO_FMT_G", "1 (%g by exact integer rounding; 0: Rust formatting)"),
    ("GCIO_GT_FAST", "1 (VCF to BCF: GT-only lines with one-digit alleles in one pass; 0: general way)"),
    ("GCIO_ARGS", "1 (unknown options, missing or bad option values are usage errors; 0: lenient as before)"),
    ("GCIO_MALLOC", "1 (raise glibc mmap/trim thresholds; 0: leave glibc as it is)"),
    ("GCIO_NO_UPDATE", "0 (1: no update check at the start)"),
    ("GCIO_LANG", "from LANG (de|en: language of the update messages)"),
    ("GCIO_LOG", "none (PREFIX for the run log, like --log)"),
    ("GCIO_FUZZ_N", "tests only (cases of the robustness tests)"),
];

/// header of a run: tool, version, commit, platform, command (file names without folders),
/// parameters, switches, inputs
pub fn header(cmd: &str, args: &[String], params: Value, inputs: &[String]) {
    let set: Map<String, Value> = std::env::vars().filter(|(k, _)| k.starts_with("GCIO_")).map(|(k, v)| (k, json!(v))).collect();
    let defaults: Map<String, Value> = KNOBS.iter().map(|(k, d)| (k.to_string(), json!(d))).collect();
    let inputs: Vec<Value> = inputs.iter().map(|p| file_info(p)).collect();
    let v = json!({
        "tool": "gc-io", "version": gc_io::VERSION, "commit": option_env!("GCIO_COMMIT").unwrap_or("unknown"),
        "platform": {"os": std::env::consts::OS, "arch": std::env::consts::ARCH, "cpus": std::thread::available_parallelism().map(|n| n.get()).unwrap_or(0)},
        "mode": cmd,
        "command": std::iter::once("gc-io".to_string()).chain(args.iter().map(|a| base(a))).collect::<Vec<_>>(),
        "parameters": params, "environment_set": set, "defaults": defaults,
        "inputs": inputs,
    });
    let text = format!(
        "gc-io {} ({}) {cmd} {}/{}, inputs: {}",
        gc_io::VERSION,
        option_env!("GCIO_COMMIT").unwrap_or("unknown"),
        std::env::consts::OS,
        std::env::consts::ARCH,
        v["inputs"].as_array().map(|a| a.iter().map(|x| format!("{} {} B crc32 {}", x["name"].as_str().unwrap_or("?"), x["bytes"], x["crc32"].as_str().unwrap_or("-"))).collect::<Vec<_>>().join(", ")).unwrap_or_default()
    );
    emit("header", v, &text);
}

pub fn finish(ok: bool) {
    let outs: Vec<Value> = OUTPUTS
        .lock()
        .map(|o| o.iter().map(|p| json!({"name": base(p), "bytes": std::fs::metadata(p).ok().map(|m| m.len())})).collect())
        .unwrap_or_default();
    emit(
        "end_run",
        json!({"ok": ok, "seconds": (secs() * 1000.0).round() / 1000.0, "peak_mb": peak_mb(), "outputs": outs}),
        &format!("run {} after {:.1}s", if ok { "finished" } else { "failed" }, secs()),
    );
}

/// `gc-io diag PREFIX`: PREFIX.diag.tar with the run log and the program version, no file
/// contents, for a bug report
pub fn diag(args: &[String]) -> std::io::Result<()> {
    let prefix = args.first().ok_or_else(|| std::io::Error::other("usage: gc-io diag PREFIX"))?;
    let prefix = prefix.trim_end_matches(".log.jsonl").trim_end_matches(".log.txt");
    let mut files: Vec<(String, Vec<u8>)> = vec![];
    for ext in ["log.jsonl", "log.txt"] {
        let p = format!("{prefix}.{ext}");
        let b = std::fs::read(&p).map_err(|e| std::io::Error::other(format!("{p}: {e}")))?;
        files.push((format!("diag.{ext}"), b));
    }
    let ver = format!("gc-io {}\ncommit {}\nos {} {}\n", gc_io::VERSION, option_env!("GCIO_COMMIT").unwrap_or("unknown"), std::env::consts::OS, std::env::consts::ARCH);
    files.push(("version.txt".into(), ver.into_bytes()));
    let out = format!("{prefix}.diag.tar");
    std::fs::write(&out, tar(&files))?;
    println!("{out}");
    Ok(())
}

/// a plain ustar archive (readable by tar, 7-Zip, Windows Explorer)
pub fn tar(files: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut o = vec![];
    for (name, data) in files {
        let mut h = [0u8; 512];
        h[..name.len().min(100)].copy_from_slice(&name.as_bytes()[..name.len().min(100)]);
        let put = |h: &mut [u8; 512], at: usize, len: usize, s: &str| h[at..at + s.len().min(len)].copy_from_slice(&s.as_bytes()[..s.len().min(len)]);
        put(&mut h, 100, 8, "0000644\0");
        put(&mut h, 108, 8, "0000000\0");
        put(&mut h, 116, 8, "0000000\0");
        put(&mut h, 124, 12, &format!("{:011o}\0", data.len()));
        put(&mut h, 136, 12, &format!("{:011o}\0", std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0)));
        h[148..156].copy_from_slice(b"        ");
        h[156] = b'0';
        put(&mut h, 257, 6, "ustar\0");
        put(&mut h, 263, 2, "00");
        let sum: u32 = h.iter().map(|&b| b as u32).sum();
        put(&mut h, 148, 8, &format!("{sum:06o}\0 "));
        o.extend_from_slice(&h);
        o.extend_from_slice(data);
        o.resize(o.len().div_ceil(512) * 512, 0);
    }
    o.resize(o.len() + 1024, 0);
    o
}
