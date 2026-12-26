//! The program: run log genome.log.v1, error codes with their explanation, diagnostic package.
use std::process::Command;

fn gc() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_gc-io"));
    c.env("GCIO_NO_UPDATE", "1");
    c
}

fn tmp(n: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("gcio_cli_{n}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn run_log_of_a_good_run() {
    let d = tmp("ok");
    let vcf = d.join("a.vcf");
    std::fs::write(&vcf, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t5\t.\tA\tC,G\t.\t.\t.\n").unwrap();
    let pre = d.join("run").to_string_lossy().into_owned();
    let out = d.join("b.vcf");
    let o = gc().args(["--log", &pre, "norm", "-m-", "-o"]).arg(&out).arg(&vcf).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let j = std::fs::read_to_string(format!("{pre}.log.jsonl")).unwrap();
    let ev: Vec<serde_json::Value> = j.lines().map(|l| serde_json::from_str(l).unwrap()).collect();
    assert!(ev.iter().all(|e| e["schema"] == "genome.log.v1"));
    assert_eq!(ev[0]["kind"], "header");
    assert_eq!(ev[0]["inputs"][0]["name"], "a.vcf");
    // no folder names in the log
    assert!(!j.contains(&*d.to_string_lossy()), "folder name in the log");
    let end = ev.iter().find(|e| e["kind"] == "end").unwrap();
    assert_eq!(end["counts"]["lines"], 1);
    assert_eq!(end["counts"]["split"], 1);
    let last = ev.last().unwrap();
    assert_eq!(last["kind"], "end_run");
    assert_eq!(last["ok"], true);
    assert_eq!(last["outputs"][0]["name"], "b.vcf");
    let txt = std::fs::read_to_string(format!("{pre}.log.txt")).unwrap();
    assert_eq!(txt.lines().count(), ev.len());
    // diagnostic package
    let o = gc().args(["diag", &pre]).output().unwrap();
    assert!(o.status.success());
    let tar = std::fs::read(format!("{pre}.diag.tar")).unwrap();
    assert_eq!(&tar[257..262], b"ustar");
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn error_code_in_log_and_message() {
    let d = tmp("err");
    let f = d.join("x.vcf.gz");
    std::fs::write(&f, b"this is not bgzf at all, just text\n").unwrap();
    let pre = d.join("bad").to_string_lossy().into_owned();
    let o = gc().args(["--log", &pre, "bgzip", "-d", "-c"]).arg(&f).output().unwrap();
    assert!(!o.status.success());
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(err.contains("GCIO-B001"), "{err}");
    assert!(err.contains("what to do:"), "{err}");
    let j = std::fs::read_to_string(format!("{pre}.log.jsonl")).unwrap();
    let e: serde_json::Value = j.lines().map(|l| serde_json::from_str::<serde_json::Value>(l).unwrap()).find(|e| e["kind"] == "error").unwrap();
    assert_eq!(e["code"], "GCIO-B001");
    assert_eq!(e["fix"], gc_io::fehler::Code::B001.info().2);
    let last: serde_json::Value = serde_json::from_str(j.lines().last().unwrap()).unwrap();
    assert_eq!(last["ok"], false);
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn explain_every_code() {
    for c in gc_io::fehler::Code::ALLE {
        let o = gc().args(["explain", c.name()]).output().unwrap();
        assert!(o.status.success());
        let t = String::from_utf8_lossy(&o.stdout);
        assert!(t.starts_with(c.name()) && t.contains(c.info().2), "{t}");
    }
    assert!(!gc().args(["explain", "GCIO-X999"]).status().unwrap().success());
}

#[test]
fn version_and_usage() {
    let o = gc().arg("--version").output().unwrap();
    assert_eq!(String::from_utf8_lossy(&o.stdout).trim(), format!("gc-io {}", env!("CARGO_PKG_VERSION")));
    let o = gc().output().unwrap();
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("Commands:"));
}

/// `gc-io index x.cram` then `gc-io view x.cram REGION…` (regions after the input, as with
/// samtools); before, the region was taken as the input file.
#[test]
fn cram_index_and_positional_regions() {
    let d = tmp("cramreg");
    let c = d.join("m.cram");
    std::fs::copy(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/cram/multiref.cram"), &c).unwrap();
    let o = gc().arg("index").arg(&c).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(d.join("m.cram.crai").is_file());
    let o = gc().args(["view", "-H"]).arg(&c).args(["c2:1100-1200", "c1:4000-5000"]).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let names: Vec<String> = String::from_utf8_lossy(&o.stdout).lines().map(|l| l.split('\t').next().unwrap().to_string()).collect();
    assert_eq!(names, ["r2_9", "r2_10", "r2_11", "r2_12"]);
    let o = gc().arg("quickcheck").arg(&c).output().unwrap();
    assert!(o.status.success());
}

/// An unknown option or an option without its value is a usage error (exit 2) that names the
/// option; before, `view -i EXPR` reported a missing file and `view x.vcf -o` panicked.
#[test]
fn bad_options_are_usage_errors() {
    let vcf = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/cram/multiref.cram");
    for (args, want) in [
        (vec!["view", "-i", "INFO/AF>0.01", vcf], "view: unknown option -i"),
        (vec!["view", vcf, "-o"], "option -o needs a value"),
        (vec!["view", "-O", "x", vcf], "-O takes v, z, b or u"),
        (vec!["bgzip", "-@", "x", "-c", vcf], "option -@ needs a number"),
        (vec!["norm", "-q", vcf], "norm: unknown option -q"),
        (vec!["tabix", "-p", "foo", vcf], "unknown preset `foo`"),
        (vec!["index", "--bogus", vcf], "index: unknown option --bogus"),
    ] {
        let o = gc().args(&args).output().unwrap();
        let e = String::from_utf8_lossy(&o.stderr);
        assert_eq!(o.status.code(), Some(2), "{args:?}: {e}");
        assert!(e.contains(want), "{args:?}: {e}");
    }
    // GCIO_ARGS=0: the old lenient reading, the unknown option is taken as the input
    let o = gc().env("GCIO_ARGS", "0").args(["view", "-i", "x", vcf]).output().unwrap();
    assert_eq!(o.status.code(), Some(1));
}
