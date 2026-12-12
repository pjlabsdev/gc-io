//! The function figure docs/ablauf.html (English) and docs/ablauf.de.html (German): its schema is
//! data (boxes, arrows from box to box). Every arrow starts and ends at a box edge, crosses no other
//! box, no two arrows overlap, every box but the inputs has an arrow in, every text fits its box,
//! and every number on the page with a `data-v` source is the one in validation/results.
use serde_json::Value;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

struct B {
    id: String,
    x: f64,
    y: f64,
    w: f64,
    h: f64,
    kind: String,
}

/// the German page; tests/ablauf_de.rs keeps the English docs/ablauf.html in step with it
fn page() -> String {
    std::fs::read_to_string(format!("{ROOT}/docs/ablauf.de.html")).unwrap()
}

fn data() -> Value {
    let p = page();
    let a = p.find("<script type=\"application/json\" id=\"schema-data\">").unwrap();
    let a = a + p[a..].find('>').unwrap() + 1;
    let b = a + p[a..].find("</script>").unwrap();
    serde_json::from_str(&p[a..b]).unwrap()
}

/// the segment of an arrow, by the same rules as the drawing script
fn segment(a: &B, c: &B, route: &str) -> (f64, f64, f64, f64) {
    if route == "h" {
        let (lo, hi) = (a.y.max(c.y), (a.y + a.h).min(c.y + c.h));
        assert!(hi - lo >= 20.0, "{} -> {}: boxes share less than 20 px height", a.id, c.id);
        let y = (lo + hi) / 2.0;
        if c.x >= a.x + a.w { (a.x + a.w, y, c.x, y) } else {
            assert!(a.x >= c.x + c.w, "{} -> {}: boxes overlap horizontally", a.id, c.id);
            (a.x, y, c.x + c.w, y)
        }
    } else {
        let (lo, hi) = (a.x.max(c.x), (a.x + a.w).min(c.x + c.w));
        assert!(hi - lo >= 20.0, "{} -> {}: boxes share less than 20 px width", a.id, c.id);
        let x = (lo + hi) / 2.0;
        if c.y >= a.y + a.h { (x, a.y + a.h, x, c.y) } else {
            assert!(a.y >= c.y + c.h, "{} -> {}: boxes overlap vertically", a.id, c.id);
            (x, a.y, x, c.y + c.h)
        }
    }
}

/// an axis-parallel segment passes through the inside of a box (touching an edge is not)
fn crosses(s: (f64, f64, f64, f64), b: &B) -> bool {
    let (x1, x2) = (s.0.min(s.2), s.0.max(s.2));
    let (y1, y2) = (s.1.min(s.3), s.1.max(s.3));
    x2 > b.x && x1 < b.x + b.w && y2 > b.y && y1 < b.y + b.h
}

#[test]
fn schema_is_consistent() {
    let d = data();
    let boxes: Vec<B> = d["boxes"].as_array().unwrap().iter().map(|b| B {
        id: b["id"].as_str().unwrap().into(),
        x: b["x"].as_f64().unwrap(),
        y: b["y"].as_f64().unwrap(),
        w: b["w"].as_f64().unwrap(),
        h: b["h"].as_f64().unwrap(),
        kind: b["kind"].as_str().unwrap().into(),
    }).collect();
    let get = |id: &str| boxes.iter().find(|b| b.id == id).unwrap_or_else(|| panic!("no box {id}"));
    // boxes inside the picture, apart from each other, their text inside
    for (i, b) in boxes.iter().enumerate() {
        assert!(b.x >= 0.0 && b.y >= 0.0 && b.x + b.w <= 1260.0 && b.y + b.h <= 680.0, "{} outside", b.id);
        for c in &boxes[i + 1..] {
            let apart = b.x + b.w <= c.x || c.x + c.w <= b.x || b.y + b.h <= c.y || c.y + c.h <= b.y;
            assert!(apart, "{} and {} overlap", b.id, c.id);
        }
        let raw = &d["boxes"][i];
        // German on the page, English in the paper figure (gc-io-validate paper), same layout
        assert_eq!(raw["lines"].as_array().unwrap().len(), raw["lines_en"].as_array().unwrap().len(), "{}: lines_en", b.id);
        // IBM Plex Mono: 0.6 em per character, 8 units padding. The page draws the German text at 15
        // units (title at +22, lines from +40 every 19); the paper figure draws the English text at
        // 16.6 units (title at +24, lines from +44 every 20, 12 units below the last line), 6.7 pt in
        // the printed report, where 1260 units are 510 pt wide (the same as in paper.rs)
        for (tk, lk, size, first, step, pad) in [("title", "lines", 15.0, 40.0, 19.0, 5.0), ("title_en", "lines_en", 16.6, 44.0, 20.0, 12.0)] {
            let title = raw[tk].as_str().unwrap().chars().count() as f64 * size * 0.6;
            assert!(title <= b.w - 16.0, "{}: {tk} too wide", b.id);
            let lines = raw[lk].as_array().unwrap();
            for l in lines {
                assert!(l.as_str().unwrap().chars().count() as f64 * size * 0.6 <= b.w - 16.0, "{}: line too wide: {l}", b.id);
            }
            let last = if lines.is_empty() { first - 18.0 + pad } else { first + (lines.len() - 1) as f64 * step + pad };
            assert!(last <= b.h, "{}: {lk} too tall", b.id);
        }
    }
    // lane labels and lines lie between boxes
    for l in d["lanes"].as_array().unwrap() {
        let y = l["y"].as_f64().unwrap();
        assert!(l["label_en"].as_str().is_some(), "lane {y} without label_en");
        for b in &boxes {
            assert!(!(y - 14.0 < b.y + b.h && y + 8.0 > b.y), "lane label at {y} touches box {}", b.id);
        }
    }
    let mut segs = vec![];
    for a in d["arrows"].as_array().unwrap() {
        let (f, t) = (get(a["from"].as_str().unwrap()), get(a["to"].as_str().unwrap()));
        let s = segment(f, t, a["route"].as_str().unwrap());
        for b in &boxes {
            if b.id != f.id && b.id != t.id {
                assert!(!crosses(s, b), "arrow {} -> {} crosses box {}", f.id, t.id, b.id);
            }
        }
        for (o, (of, ot)) in &segs {
            let o: &(f64, f64, f64, f64) = o;
            let same_line = (s.0 == s.2 && o.0 == o.2 && s.0 == o.0) || (s.1 == s.3 && o.1 == o.3 && s.1 == o.1);
            if same_line {
                let (a1, a2) = if s.0 == s.2 { (s.1.min(s.3), s.1.max(s.3)) } else { (s.0.min(s.2), s.0.max(s.2)) };
                let (b1, b2) = if o.0 == o.2 { (o.1.min(o.3), o.1.max(o.3)) } else { (o.0.min(o.2), o.0.max(o.2)) };
                assert!(a2 <= b1 || b2 <= a1, "arrows {} -> {} and {of} -> {ot} overlap", f.id, t.id);
            }
        }
        segs.push((s, (f.id.clone(), t.id.clone())));
    }
    // every box but the inputs has an arrow in; every input has an arrow out
    for b in &boxes {
        let into = segs.iter().any(|(_, (_, t))| *t == b.id);
        let out = segs.iter().any(|(_, (f, _))| *f == b.id);
        if b.kind == "in" {
            assert!(out && !into, "input {} must only have arrows out", b.id);
        } else {
            assert!(into, "box {} has no arrow in", b.id);
        }
        if b.kind == "out" {
            assert!(!out, "output {} has an arrow out", b.id);
        }
    }
}

/// names in the figure that the code must have
#[test]
fn names_match_code() {
    let p = page();
    let main = std::fs::read_to_string(format!("{ROOT}/src/bin/gc-io/main.rs")).unwrap();
    for cmd in ["bgzip", "tabix", "view", "index", "norm", "faidx", "mcp"] {
        assert!(main.contains(&format!("\"{cmd}\"")), "command {cmd} not in src/bin/gc-io/main.rs");
        assert!(p.contains(&format!("<code>gc-io {cmd}</code>")), "command {cmd} missing on the page");
    }
    for m in ["bgzf", "inflate", "vcf", "bam", "cram", "fasta"] {
        assert!(std::path::Path::new(&format!("{ROOT}/src/{m}.rs")).is_file() || std::path::Path::new(&format!("{ROOT}/src/{m}/mod.rs")).is_file(), "module {m} missing");
        assert!(p.contains(&format!("<code>gc_io::{m}</code>")), "module {m} missing on the page");
    }
    for sw in ["GCIO_INFLATE", "GCIO_FMT_G", "GCIO_DURCHREICHEN"] {
        assert!(p.contains(sw), "switch {sw} missing on the page");
    }
}

/// value of a cell in a gc-io-validate summary: `case:threads:column`, or `#:rows` / `#:identical`
fn result(file: &str, key: &str) -> String {
    let t = std::fs::read_to_string(format!("{ROOT}/validation/results/{file}")).unwrap_or_else(|e| panic!("{file}: {e}"));
    let mut lines = t.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    let col = |n: &str| head.iter().position(|h| *h == n).unwrap_or_else(|| panic!("{file}: no column {n}"));
    let k: Vec<&str> = key.split(':').collect();
    match k.as_slice() {
        ["#", "rows"] => rows.len().to_string(),
        ["#", "identical"] => rows.iter().filter(|r| r[col("identical")] == "true").count().to_string(),
        [case, th, c] => {
            let r = rows.iter().find(|r| r[0] == *case && r[1] == *th).unwrap_or_else(|| panic!("{file}: no row {case} {th}"));
            r[col(c)].to_string()
        }
        _ => panic!("bad data-v key {key}"),
    }
}

/// every number with a data-v source is the value in validation/results (rounded as shown)
#[test]
fn numbers_from_validation() {
    for name in ["ablauf.html", "ablauf.de.html"] {
        let p = std::fs::read_to_string(format!("{ROOT}/docs/{name}")).unwrap();
        let mut n = 0;
        for (i, _) in p.match_indices("data-v=\"") {
            let r = &p[i + 8..];
            let src = &r[..r.find('"').unwrap()];
            let shown = r[r.find('>').unwrap() + 1..r.find('<').unwrap()].replace(',', ".");
            let (file, key) = src.split_once(':').unwrap();
            let want = result(file, key);
            let ok = match (shown.parse::<f64>(), want.parse::<f64>()) {
                (Ok(s), Ok(w)) => {
                    let dec = shown.split('.').nth(1).map_or(0, |d| d.len()) as i32;
                    (s - w).abs() <= 0.5 * 10f64.powi(-dec) + 1e-9
                }
                _ => shown == want,
            };
            assert!(ok, "docs/{name} shows {shown} for {src}, the file says {want}");
            n += 1;
        }
        assert!(n >= 10, "docs/{name}: only {n} numbers with a source");
    }
}
