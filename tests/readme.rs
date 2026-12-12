//! The speed table of the README must be the table of validation/results/cloud-x86/summary.tsv:
//! every row there, with the same times (2 decimals) and factor (2 decimals), and every row
//! identical.

use std::collections::HashMap;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

fn summary() -> Vec<HashMap<String, String>> {
    let t = std::fs::read_to_string(format!("{ROOT}/validation/results/cloud-x86/summary.tsv")).unwrap();
    let mut l = t.lines();
    let head: Vec<&str> = l.next().unwrap().split('\t').collect();
    l.map(|x| head.iter().map(|h| h.to_string()).zip(x.split('\t').map(String::from)).collect()).collect()
}

fn f2(s: &str) -> String {
    format!("{:.2}", s.parse::<f64>().unwrap())
}

#[test]
fn speed_table_matches_validation() {
    let readme = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap();
    let a = readme.find("<!-- speed:begin -->").expect("speed:begin");
    let b = readme.find("<!-- speed:end -->").expect("speed:end");
    let rows: Vec<Vec<String>> = readme[a..b]
        .lines()
        .filter(|l| l.starts_with("| `"))
        .map(|l| l.trim_matches('|').split('|').map(|c| c.trim().trim_matches('`').to_string()).collect())
        .collect();
    let s = summary();
    assert_eq!(rows.len(), s.len(), "README rows against summary.tsv rows");
    for r in &s {
        let th = if r["threads"] == "0" { "1".to_string() } else { r["threads"].clone() };
        let row = rows.iter().find(|x| x[0] == r["case"] && x[2] == th).unwrap_or_else(|| panic!("README lacks {} {}", r["case"], th));
        assert_eq!(row[3], f2(&r["gcio_wall_s"]), "{} {th} gc-io", r["case"]);
        assert_eq!(row[4], f2(&r["orig_wall_s"]), "{} {th} original", r["case"]);
        assert_eq!(row[5], f2(&r["speedup"]), "{} {th} factor", r["case"]);
        assert_eq!(r["identical"], "true", "{} {th} not identical", r["case"]);
    }
}
