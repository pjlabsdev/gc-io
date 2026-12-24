//! The manual (docs/manual) stays complete: every command has its page, every page is in the index
//! and in the MCP server, every environment variable the program reads is documented and in the run
//! log header, and every link resolves.
use std::collections::BTreeSet;
use std::path::Path;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

fn read(p: &str) -> String {
    std::fs::read_to_string(Path::new(ROOT).join(p)).unwrap_or_else(|e| panic!("{p}: {e}"))
}

fn rs_files(dir: &Path, out: &mut Vec<String>) {
    for e in std::fs::read_dir(dir).unwrap() {
        let p = e.unwrap().path();
        if p.is_dir() {
            // gc-io-validate is a separate program; its variables (GCIO_RESULTS) are in validate.md
            if p.file_name().is_some_and(|n| n == "gc-io-validate") {
                continue;
            }
            rs_files(&p, out);
        } else if p.extension().is_some_and(|x| x == "rs") {
            out.push(std::fs::read_to_string(p).unwrap());
        }
    }
}

/// names like GCIO_X in a text
fn env_names(s: &str) -> BTreeSet<String> {
    let b = s.as_bytes();
    let mut out = BTreeSet::new();
    for (i, _) in s.match_indices("GCIO_") {
        if i > 0 && (b[i - 1].is_ascii_alphanumeric() || b[i - 1] == b'_') {
            continue;
        }
        let e = s[i..].find(|c: char| !(c.is_ascii_uppercase() || c.is_ascii_digit() || c == '_')).map_or(s.len(), |e| i + e);
        let v = s[i..e].trim_end_matches('_');
        if v.len() > 5 && v != "GCIO_COMMIT" {
            out.insert(v.to_string());
        }
    }
    out
}

fn pages() -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(Path::new(ROOT).join("docs/manual"))
        .unwrap()
        .filter_map(|e| e.unwrap().file_name().to_string_lossy().strip_suffix(".md").map(|x| x.to_string()))
        .collect();
    v.sort();
    v
}

#[test]
fn every_command_has_a_page() {
    let main = read("src/bin/gc-io/main.rs");
    let a = main.find("\"bgzip\" | \"tabix\"").expect("command list in main.rs");
    let line = &main[a..a + main[a..].find('\n').unwrap()];
    let mut cmds: Vec<String> = line.split('"').skip(1).step_by(2).map(|s| s.to_string()).collect();
    cmds.extend(["mcp", "update", "explain", "diag", "quickcheck"].map(String::from));
    assert!(cmds.len() >= 10, "{cmds:?}");
    let index = read("docs/manual/README.md");
    for c in &cmds {
        let page = if c == "index" { "index-command".to_string() } else { c.clone() };
        assert!(Path::new(ROOT).join(format!("docs/manual/{page}.md")).is_file(), "command {c} has no page docs/manual/{page}.md");
        assert!(index.contains(&format!("`gc-io {c}`")), "command {c} not in docs/manual/README.md");
        assert!(main.contains(&format!("  {c} ")), "command {c} not in the usage text of gc-io");
    }
}

#[test]
fn every_page_in_index_and_mcp() {
    let index = read("docs/manual/README.md");
    let mcp = read("src/bin/gc-io/mcp.rs");
    for p in pages() {
        if p != "README" {
            assert!(index.contains(&format!("]({p}.md)")), "docs/manual/{p}.md is not linked from docs/manual/README.md");
        }
        assert!(mcp.contains(&format!("docs/manual/{p}.md")), "docs/manual/{p}.md is not a resource of the MCP server");
    }
}

#[test]
fn every_switch_documented_and_logged() {
    let doc = read("docs/manual/switches.md");
    let runlog = read("src/bin/gc-io/runlog.rs");
    let mut src = Vec::new();
    rs_files(&Path::new(ROOT).join("src"), &mut src);
    let vars: BTreeSet<String> = src.iter().flat_map(|s| env_names(s)).collect();
    assert!(vars.contains("GCIO_INFLATE"), "no variables found");
    for v in &vars {
        assert!(doc.contains(&format!("`{v}")), "{v} is read by gc-io but not in docs/manual/switches.md");
        assert!(runlog.contains(&format!("(\"{v}\"")), "{v} is not in the run log header (KNOBS in runlog.rs)");
    }
}

#[test]
fn every_link_resolves() {
    let mut files: Vec<String> = pages().iter().map(|p| format!("docs/manual/{p}.md")).collect();
    files.push("README.md".into());
    for f in files {
        let t = read(&f);
        let dir = Path::new(ROOT).join(&f).parent().unwrap().to_path_buf();
        for (i, _) in t.match_indices("](") {
            let r = &t[i + 2..];
            let target = &r[..r.find(')').unwrap()];
            if target.starts_with("http") || target.starts_with('#') || target.starts_with("mailto:") {
                continue;
            }
            let path = target.split('#').next().unwrap();
            assert!(dir.join(path).exists(), "{f}: link {target} does not resolve");
        }
    }
}
