//! bench: runs every case of a case list with gc-io and with the original (bgzip, tabix, bcftools,
//! samtools in PATH), checks that the outputs are identical and measures time, CPU time and memory.
//!
//!     gc-io-validate bench --cases validation/cases.tsv --data DIR --out validation/results/SET
//!                          [--repeat 3] [--only ID,ID] [--threads 1,4] [--gcio PATH]
//!
//! Case list (TSV, `#` lines are comments): id, threads (`1,4` or `-` for one run without threads),
//! input to link into the work folder as {I} (or `-`), gc-io arguments, original command, compare.
//! Placeholders: {D} data folder, {I} the linked input, {T} threads, {G} the gc-io program.
//! compare: `stdout` (bytes of standard output), `stdout-bgzf` (standard output decompressed),
//! `file:SUFFIX` (the file {I}SUFFIX), `filez:SUFFIX` (the same, decompressed: TBI and CSI are
//! BGZF-compressed and their compressed bytes depend on the compressor).
//!
//! Before a case its input files are read once (page cache). Timing runs send standard output to
//! the null device; one extra run per tool hashes it (MD5), so
//! that hashing never counts as time. Wall time and CPU time per run go to runs.tsv, the summary with
//! the median per case to summary.tsv, the versions of all programs to versions.tsv.

use crate::md5::Md5;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Instant;

pub struct Case {
    pub id: String,
    pub threads: Vec<u32>,
    pub input: Option<String>,
    pub gcio: String,
    pub orig: String,
    pub compare: String,
}

pub fn read_cases(p: &str) -> Vec<Case> {
    let t = std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    t.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert!(f.len() == 6, "{p}: 6 columns expected: {l}");
            Case {
                id: f[0].into(),
                threads: if f[1] == "-" { vec![0] } else { f[1].split(',').map(|x| x.parse().unwrap()).collect() },
                input: (f[2] != "-").then(|| f[2].to_string()),
                gcio: f[3].into(),
                orig: f[4].into(),
                compare: f[5].into(),
            }
        })
        .collect()
}

/// time, CPU time and peak memory of a finished child (Unix: wait4)
pub struct Usage {
    pub wall: f64,
    pub cpu: Option<f64>,
    pub rss_mb: Option<f64>,
    pub ok: bool,
}

#[cfg(unix)]
mod sys {
    #[repr(C)]
    pub struct Timeval {
        pub sec: i64,
        pub usec: i64,
    }
    #[repr(C)]
    pub struct Rusage {
        pub utime: Timeval,
        pub stime: Timeval,
        pub maxrss: i64,
        pub rest: [i64; 13],
    }
    extern "C" {
        pub fn wait4(pid: i32, status: *mut i32, options: i32, ru: *mut Rusage) -> i32;
    }
}

fn wait(mut child: std::process::Child, t0: Instant) -> Usage {
    #[cfg(unix)]
    {
        let mut st = 0i32;
        let mut ru: sys::Rusage = unsafe { std::mem::zeroed() };
        // SAFETY: wait4 on our own child; ru and st are valid for writing. After it the child is
        // reaped, so std's Child must not wait again (it is dropped without waiting).
        let r = unsafe { sys::wait4(child.id() as i32, &mut st, 0, &mut ru) };
        let wall = t0.elapsed().as_secs_f64();
        if r < 0 {
            let ok = child.wait().map(|s| s.success()).unwrap_or(false);
            return Usage { wall, cpu: None, rss_mb: None, ok };
        }
        let cpu = ru.utime.sec as f64 + ru.utime.usec as f64 / 1e6 + ru.stime.sec as f64 + ru.stime.usec as f64 / 1e6;
        // Linux: KiB, macOS: bytes
        let rss = if cfg!(target_os = "macos") { ru.maxrss as f64 / 1048576.0 } else { ru.maxrss as f64 / 1024.0 };
        let ok = st & 0x7f == 0 && (st >> 8) & 0xff == 0;
        Usage { wall, cpu: Some(cpu), rss_mb: Some(rss), ok }
    }
    #[cfg(not(unix))]
    {
        let ok = child.wait().map(|s| s.success()).unwrap_or(false);
        Usage { wall: t0.elapsed().as_secs_f64(), cpu: None, rss_mb: None, ok }
    }
}

fn fill(s: &str, d: &str, i: &str, t: u32, g: &str) -> Vec<String> {
    s.split(' ')
        .filter(|x| !x.is_empty())
        .map(|x| x.replace("{D}", d).replace("{I}", i).replace("{T}", &t.to_string()).replace("{G}", g))
        .collect()
}

fn null() -> std::fs::File {
    std::fs::OpenOptions::new().write(true).open(if cfg!(windows) { "NUL" } else { "/dev/null" }).expect("null device")
}

/// one run; `hash`: MD5 of standard output (decompressed when `bgzf`)
fn run(argv: &[String], dir: &Path, hash: bool, bgzf: bool) -> (Usage, Option<String>) {
    let mut c = Command::new(&argv[0]);
    c.args(&argv[1..]).current_dir(dir).stdin(Stdio::null()).stderr(Stdio::null()).env("GCIO_NO_UPDATE", "1");
    if hash {
        c.stdout(Stdio::piped());
    } else {
        c.stdout(null());
    }
    let t0 = Instant::now();
    let mut child = c.spawn().unwrap_or_else(|e| panic!("{}: {e}", argv[0]));
    let h = child.stdout.take().map(|out| {
        std::thread::spawn(move || {
            let mut m = Md5::new();
            let mut buf = vec![0u8; 1 << 20];
            let mut r: Box<dyn Read> = if bgzf { Box::new(gc_io::bgzf::Reader::new(std::io::BufReader::new(out))) } else { Box::new(out) };
            loop {
                match r.read(&mut buf) {
                    Ok(0) => break,
                    Ok(n) => m.update(&buf[..n]),
                    Err(e) => return format!("error: {e}"),
                }
            }
            m.hex()
        })
    });
    let u = wait(child, t0);
    (u, h.map(|h| h.join().unwrap()))
}

fn file_md5(p: &Path, bgzf: bool) -> String {
    let Ok(f) = std::fs::File::open(p) else { return "missing".into() };
    let mut r: Box<dyn Read> = if bgzf { Box::new(gc_io::bgzf::Reader::new(std::io::BufReader::new(f))) } else { Box::new(f) };
    let mut m = Md5::new();
    let mut buf = vec![0u8; 1 << 20];
    loop {
        match r.read(&mut buf) {
            Ok(0) => break,
            Ok(n) => m.update(&buf[..n]),
            Err(e) => return format!("error: {e}"),
        }
    }
    m.hex()
}

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

fn version_of(cmd: &[&str]) -> String {
    Command::new(cmd[0])
        .args(&cmd[1..])
        .stderr(Stdio::piped())
        .output()
        .ok()
        .map(|o| {
            let s = if o.stdout.is_empty() { o.stderr } else { o.stdout };
            String::from_utf8_lossy(&s).lines().next().unwrap_or("").trim().to_string()
        })
        .unwrap_or_else(|| "not found".into())
}

pub fn main(a: &[&str]) {
    let mut cases = "validation/cases.tsv".to_string();
    let (mut data, mut out, mut gcio) = (None, None, None);
    let mut repeat = 3usize;
    let mut only: Option<Vec<String>> = None;
    let mut threads: Option<Vec<u32>> = None;
    let mut i = 0;
    while i < a.len() {
        let v = a.get(i + 1).map(|s| s.to_string()).unwrap_or_else(|| panic!("{} needs a value", a[i]));
        match a[i] {
            "--cases" => cases = v,
            "--data" => data = Some(v),
            "--out" => out = Some(v),
            "--repeat" => repeat = v.parse().expect("--repeat N"),
            "--only" => only = Some(v.split(',').map(|s| s.to_string()).collect()),
            "--threads" => threads = Some(v.split(',').map(|s| s.parse().expect("--threads 1,4")).collect()),
            "--gcio" => gcio = Some(v),
            o => panic!("unknown option {o}"),
        }
        i += 2;
    }
    let data = std::fs::canonicalize(data.expect("--data DIR")).expect("data folder");
    let out = PathBuf::from(out.expect("--out DIR"));
    std::fs::create_dir_all(&out).unwrap();
    let gcio = gcio.unwrap_or_else(|| {
        let me = std::env::current_exe().unwrap();
        me.with_file_name(if cfg!(windows) { "gc-io.exe" } else { "gc-io" }).to_string_lossy().into_owned()
    });
    let gcio = std::fs::canonicalize(&gcio).unwrap_or_else(|e| panic!("{gcio}: {e}")).to_string_lossy().into_owned();
    let d = data.to_string_lossy().into_owned();
    let work = std::env::temp_dir().join(format!("gcio-validate-{}", std::process::id()));

    // versions of every program, with the machine
    let mut ver = std::fs::File::create(out.join("versions.tsv")).unwrap();
    writeln!(ver, "program\tversion").unwrap();
    for (n, c) in [("gc-io", vec![gcio.as_str(), "--version"]), ("bgzip", vec!["bgzip", "--version"]), ("tabix", vec!["tabix", "--version"]), ("bcftools", vec!["bcftools", "--version"]), ("samtools", vec!["samtools", "--version"])] {
        writeln!(ver, "{n}\t{}", version_of(&c)).unwrap();
    }
    writeln!(ver, "machine\t{} {}, {} threads", std::env::consts::OS, std::env::consts::ARCH, std::thread::available_parallelism().map(|n| n.get()).unwrap_or(0)).unwrap();

    let runs_p = out.join("runs.tsv");
    let sum_p = out.join("summary.tsv");
    let fresh = |p: &Path, head: &str| {
        // keep the rows of other cases when only some cases run again
        let keep: Vec<String> = std::fs::read_to_string(p)
            .unwrap_or_default()
            .lines()
            .skip(1)
            .filter(|l| only.as_ref().is_some_and(|o| !o.iter().any(|x| l.split('\t').next() == Some(x.as_str()))))
            .map(|l| l.to_string())
            .collect();
        let mut f = std::fs::File::create(p).unwrap();
        writeln!(f, "{head}").unwrap();
        for l in keep {
            writeln!(f, "{l}").unwrap();
        }
        f
    };
    let mut runs = fresh(&runs_p, "case\tthreads\ttool\trep\twall_s\tcpu_s\tmax_rss_mb\tok");
    let mut sum = fresh(&sum_p, "case\tthreads\tgcio_wall_s\torig_wall_s\tspeedup\tgcio_cpu_s\torig_cpu_s\tgcio_rss_mb\torig_rss_mb\tidentical\tgcio_md5\torig_md5\trepeats");

    for c in read_cases(&cases) {
        if only.as_ref().is_some_and(|o| !o.contains(&c.id)) {
            continue;
        }
        let ths: Vec<u32> = match &threads {
            Some(t) if c.threads != [0] => c.threads.iter().copied().filter(|x| t.contains(x)).collect(),
            _ => c.threads.clone(),
        };
        // the inputs once into the page cache, so that the first timed run does not pay for the disk
        for f in format!("{} {} {}", c.gcio, c.orig, c.input.clone().unwrap_or_default()).split(' ').filter(|x| x.starts_with("{D}/")) {
            if let Ok(mut h) = std::fs::File::open(f.replace("{D}", &d)) {
                let mut buf = vec![0u8; 1 << 20];
                while matches!(h.read(&mut buf), Ok(n) if n > 0) {}
            }
        }
        for t in ths {
            let mut wall = [vec![], vec![]];
            let mut cpu = [vec![], vec![]];
            let mut rss = [vec![], vec![]];
            let mut md5 = [String::new(), String::new()];
            // rounds interleave the tools, so that a slower phase of the machine hits both
            for rep in 0..=repeat {
                for (k, (name, cmd)) in [("gc-io", &c.gcio), ("original", &c.orig)].into_iter().enumerate() {
                    let dir = work.join(name);
                    let _ = std::fs::remove_dir_all(&dir);
                    std::fs::create_dir_all(&dir).unwrap();
                    let inp = match &c.input {
                        Some(x) => {
                            let src = PathBuf::from(x.replace("{D}", &d));
                            let dst = dir.join(src.file_name().unwrap());
                            #[cfg(unix)]
                            std::os::unix::fs::symlink(&src, &dst).unwrap();
                            #[cfg(not(unix))]
                            std::fs::copy(&src, &dst).unwrap();
                            dst.to_string_lossy().into_owned()
                        }
                        None => String::new(),
                    };
                    let mut argv = fill(cmd, &d, &inp, t, &gcio);
                    if k == 0 {
                        argv.insert(0, gcio.clone());
                    }
                    let check = rep == repeat; // the last round checks, the others time
                    let stdout = c.compare.starts_with("stdout");
                    let (u, h) = run(&argv, &dir, check && stdout, c.compare == "stdout-bgzf");
                    if !check {
                        writeln!(runs, "{}\t{t}\t{name}\t{}\t{:.3}\t{}\t{}\t{}", c.id, rep + 1, u.wall, u.cpu.map_or("NA".into(), |x| format!("{x:.3}")), u.rss_mb.map_or("NA".into(), |x| format!("{x:.0}")), u.ok).unwrap();
                        wall[k].push(u.wall);
                        if let Some(x) = u.cpu {
                            cpu[k].push(x);
                        }
                        if let Some(x) = u.rss_mb {
                            rss[k].push(x);
                        }
                    } else {
                        if !u.ok {
                            eprintln!("{} {name} failed: {argv:?}", c.id);
                            md5[k] = "failed".into();
                            let _ = std::fs::remove_dir_all(&dir);
                            continue;
                        }
                        md5[k] = match (h, c.compare.split_once(':')) {
                            (Some(h), _) => h,
                            (None, Some(("file", suf))) => file_md5(Path::new(&format!("{inp}{suf}")), false),
                            (None, Some(("filez", suf))) => file_md5(Path::new(&format!("{inp}{suf}")), true),
                            _ => panic!("{}: unknown compare {}", c.id, c.compare),
                        };
                    }
                    let _ = std::fs::remove_dir_all(&dir);
                }
            }
            let m = |v: &mut Vec<f64>| if v.is_empty() { "NA".to_string() } else { format!("{:.3}", median(v)) };
            let (gw, ow) = (median(&mut wall[0]), median(&mut wall[1]));
            let same = md5[0] == md5[1] && md5[0] != "failed" && !md5[0].starts_with("error:");
            writeln!(sum, "{}\t{t}\t{gw:.3}\t{ow:.3}\t{:.2}\t{}\t{}\t{}\t{}\t{same}\t{}\t{}\t{repeat}", c.id, ow / gw, m(&mut cpu[0]), m(&mut cpu[1]), m(&mut rss[0]), m(&mut rss[1]), md5[0], md5[1]).unwrap();
            eprintln!("{:<16} {t} threads  gc-io {gw:7.3} s  original {ow:7.3} s  {:5.2}x  identical {same}", c.id, ow / gw);
        }
    }
    let _ = std::fs::remove_dir_all(&work);
}
