//! Starts `gc-io mcp`, calls every tool and reads the resources.
use serde_json::{json, Value};
use std::io::{BufRead, BufReader, Write};
use std::process::{Command, Stdio};

struct Srv {
    child: std::process::Child,
    out: BufReader<std::process::ChildStdout>,
    id: u64,
}

impl Srv {
    fn new() -> Srv {
        let mut child = Command::new(env!("CARGO_BIN_EXE_gc-io")).arg("mcp").stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::null()).spawn().unwrap();
        let out = BufReader::new(child.stdout.take().unwrap());
        Srv { child, out, id: 0 }
    }
    fn send(&mut self, method: &str, params: Value) -> Value {
        self.id += 1;
        let m = json!({"jsonrpc": "2.0", "id": self.id, "method": method, "params": params});
        writeln!(self.child.stdin.as_mut().unwrap(), "{m}").unwrap();
        let mut l = String::new();
        self.out.read_line(&mut l).unwrap();
        let v: Value = serde_json::from_str(&l).unwrap();
        assert_eq!(v["id"], self.id);
        v
    }
    fn tool(&mut self, name: &str, args: Value) -> Value {
        let r = self.send("tools/call", json!({"name": name, "arguments": args}));
        assert_eq!(r["result"]["isError"], false, "{name}: {r}");
        r["result"]["structuredContent"].clone()
    }
    fn wait(&mut self, id: &str) -> Value {
        for _ in 0..200 {
            let st = self.tool("run_status", json!({"run_id": id}));
            if st["state"] != "running" {
                return st;
            }
            std::thread::sleep(std::time::Duration::from_millis(50));
        }
        panic!("run {id} did not end");
    }
}

impl Drop for Srv {
    fn drop(&mut self) {
        let _ = self.child.kill();
    }
}

#[test]
fn mcp_server_tools_and_resources() {
    let d = std::env::temp_dir().join(format!("gcio_mcp_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    let vcf = d.join("a.vcf");
    std::fs::write(&vcf, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t5\t.\tA\tC\t.\t.\t.\n").unwrap();
    let pre = d.join("r1").to_string_lossy().into_owned();

    let mut s = Srv::new();
    let r = s.send("initialize", json!({"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "test", "version": "1"}}));
    assert_eq!(r["result"]["serverInfo"]["name"], "gc-io");
    writeln!(s.child.stdin.as_mut().unwrap(), "{}", json!({"jsonrpc": "2.0", "method": "notifications/initialized"})).unwrap();
    let r = s.send("tools/list", json!({}));
    let names: Vec<&str> = r["result"]["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["run_start", "run_status", "run_cancel", "result_read", "log_read", "explain", "version"]);

    let v = s.tool("version", json!({}));
    assert_eq!(v["version"], env!("CARGO_PKG_VERSION"));
    assert_eq!(v["log_schema"], "genome.log.v1");

    // a good run: VCF to standard output
    let st = s.tool("run_start", json!({"command": "view", "args": [vcf], "prefix": pre}));
    let id = st["run_id"].as_str().unwrap().to_string();
    let st = s.wait(&id);
    assert_eq!(st["state"], "finished", "{st}");
    let res = s.tool("result_read", json!({"prefix": pre, "lines": 3}));
    assert_eq!(res["ok"], true);
    assert_eq!(res["stdout_head"][0], "##fileformat=VCFv4.2");
    let lg = s.tool("log_read", json!({"prefix": pre, "kind": "decision"}));
    assert!(lg["matched"].as_u64().unwrap() >= 1, "{lg}");
    let ex = s.tool("explain", json!({"prefix": pre}));
    assert!(!ex["summary"].as_array().unwrap().is_empty());

    // a failing run: not BGZF
    let bad = d.join("bad.vcf.gz");
    std::fs::write(&bad, b"plain text\n").unwrap();
    let pre2 = d.join("r2").to_string_lossy().into_owned();
    let st = s.tool("run_start", json!({"command": "bgzip", "args": ["-d", "-c", bad], "prefix": pre2}));
    let st = s.wait(st["run_id"].as_str().unwrap());
    assert_eq!(st["state"], "failed");
    assert_eq!(st["error"]["code"], "GCIO-B001");
    let ex = s.tool("explain", json!({"code": "GCIO-B001"}));
    assert_eq!(ex["fix"], gc_io::fehler::Code::B001.info().2);

    // cancel of a finished run changes nothing
    let c = s.tool("run_cancel", json!({"run_id": id}));
    assert_eq!(c["stopped"], false);

    // refused: a command that is not a file command
    let r = s.send("tools/call", json!({"name": "run_start", "arguments": {"command": "mcp", "args": [], "prefix": pre}}));
    assert_eq!(r["result"]["isError"], true);

    // resources: manual pages and the files of the runs
    let r = s.send("resources/list", json!({}));
    let uris: Vec<String> = r["result"]["resources"].as_array().unwrap().iter().map(|x| x["uri"].as_str().unwrap().to_string()).collect();
    assert!(uris.iter().any(|u| u == "gc-io://manual/errors"));
    let log = uris.iter().find(|u| u.ends_with("r1.log.txt")).expect("log resource").clone();
    let r = s.send("resources/read", json!({"uri": log}));
    assert!(r["result"]["contents"][0]["text"].as_str().unwrap().contains("header"));
    let r = s.send("resources/read", json!({"uri": format!("file://{}", vcf.to_string_lossy())}));
    assert!(r.get("error").is_some(), "a file outside the runs must not be readable");
    let _ = std::fs::remove_dir_all(&d);
}
