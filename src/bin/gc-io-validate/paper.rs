//! paper: the software report as PDF, typeset with Typst inside the program, from the files under
//! validation/results, so that the text cannot drift from the data.
//!
//!     cargo build --release --features paper
//!     gc-io-validate paper [--version V] [--date D] [--doi DOI] [--html OUT.html] > docs/paper/gc-io-report.pdf
//!
//! The text lives in report/main.typ; «key» marks a value computed here. The figures are SVG drawn
//! here; figure 1 is drawn from the same schema data as docs/ablauf.html (English labels).
use serde_json::Value;
use std::collections::HashMap;

const INK: &str = "#141413";
const SUB: &str = "#56544C";
const LINE: &str = "#D8D5CC";
const GOLD: &str = "#a88600";
const GREY: &str = "#9A978E";
const FONT: &str = "'IBM Plex Mono', monospace";

const MAIN: &str = include_str!("report/main.typ");
const ABLAUF: &str = include_str!("../../../docs/ablauf.html");

const TITLE: &str = "gc-io: genome file formats in Rust with output byte-identical to htslib";

/// the cases in the order of the report, with the data and the original program
pub const CASES: [(&str, &str, &str); 18] = [
    ("bgzip_d_hg002", "HG002 VCF.gz", "bgzip -d"),
    ("bgzip_c_hg002", "HG002 VCF", "bgzip"),
    ("tabix_hg002", "HG002 VCF.gz", "tabix -p vcf"),
    ("tabix_csi_kg22", "1000G chr22", "tabix -C"),
    ("vcf2bcf_hg002", "HG002 VCF.gz", "bcftools view -Ou"),
    ("vcf2bcf_kg22", "1000G chr22", "bcftools view -Ou"),
    ("bcf2vcf_hg002", "HG002 BCF", "bcftools view"),
    ("bcf2vcf_kg22", "1000G chr22 BCF", "bcftools view"),
    ("index_bcf_hg002", "HG002 BCF", "bcftools index"),
    ("norm_split_hg002", "HG002 VCF.gz", "bcftools norm -m-"),
    ("norm_ref_hg002", "HG002 VCF.gz", "bcftools norm -f -m-"),
    ("norm_split_kg22", "1000G chr22", "bcftools norm -m-"),
    ("bam2sam", "HG00096 BAM", "samtools view"),
    ("bam_index", "HG00096 BAM", "samtools index"),
    ("cram30", "NA12878 CRAM 3.0", "samtools view"),
    ("cram31", "NA12878 CRAM 3.1", "samtools view"),
    ("cram31_archive", "NA12878 CRAM 3.1 archive", "samtools view"),
    ("faidx_grch38", "GRCh38 FASTA", "samtools faidx"),
];

const REFS: [(&str, &str); 13] = [
    ("sam", "Li H, Handsaker B, Wysoker A, et al. The Sequence Alignment/Map format and SAMtools. Bioinformatics. 2009;25(16):2078–2079."),
    ("vcf", "Danecek P, Auton A, Abecasis G, et al. The variant call format and VCFtools. Bioinformatics. 2011;27(15):2156–2158."),
    ("tabix", "Li H. Tabix: fast retrieval of sequence features from generic TAB-delimited files. Bioinformatics. 2011;27(5):718–719."),
    ("twelve", "Danecek P, Bonfield JK, Liddle J, et al. Twelve years of SAMtools and BCFtools. GigaScience. 2021;10(2):giab008."),
    ("htslib", "Bonfield JK, Marshall J, Danecek P, et al. HTSlib: C library for reading/writing high-throughput sequencing data. GigaScience. 2021;10(2):giab007."),
    ("cram", "Hsi-Yang Fritz M, Leinonen R, Cochrane G, Birney E. Efficient storage of high throughput DNA sequencing data using reference-based compression. Genome Res. 2011;21(5):734–740."),
    ("cram31", "Bonfield JK. CRAM 3.1: advances in the CRAM file format. Bioinformatics. 2022;38(6):1497–1503."),
    ("deflate", "Deutsch P. DEFLATE compressed data format specification version 1.3. RFC 1951. Internet Engineering Task Force; 1996."),
    ("tan", "Tan A, Abecasis GR, Kang HM. Unified representation of genetic variants. Bioinformatics. 2015;31(13):2202–2204."),
    ("giab", "Zook JM, McDaniel J, Olson ND, et al. An open resource for accurately benchmarking small variant and reference calls. Nat Biotechnol. 2019;37(5):561–566."),
    ("kg", "The 1000 Genomes Project Consortium. A global reference for human genetic variation. Nature. 2015;526(7571):68–74."),
    ("kghc", "Byrska-Bishop M, Evani US, Zhao X, et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. Cell. 2022;185(18):3426–3440."),
    ("hlawgs", "Jungwirth P. hla-wgs: HLA typing from whole-genome sequencing that states how many fields of each allele are certain. PJ Labs software report. 2026. doi:10.5281/zenodo.24367469."),
];

fn read(p: &str) -> String {
    std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"))
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

fn text(x: f64, y: f64, s: &str, size: f64, anchor: &str, fill: &str, weight: u32) -> String {
    format!(r#"<text x="{x:.1}" y="{y:.1}" text-anchor="{anchor}" fill="{fill}" style="font-family:{FONT};font-size:{size}px;font-weight:{weight};">{}</text>"#, esc(s))
}

fn line(x1: f64, y1: f64, x2: f64, y2: f64, stroke: &str, w: f64) -> String {
    format!(r#"<line x1="{x1:.1}" y1="{y1:.1}" x2="{x2:.1}" y2="{y2:.1}" stroke="{stroke}" stroke-width="{w}"/>"#)
}

fn svg(w: f64, h: f64, body: &[String]) -> String {
    format!(r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="100%" role="img">{}</svg>"#, body.concat())
}

/// a gc-io-validate table: rows as column -> value
pub struct Tsv {
    pub rows: Vec<HashMap<String, String>>,
}

impl Tsv {
    pub fn load(p: &str) -> Tsv {
        let t = read(p);
        let mut l = t.lines();
        let head: Vec<String> = l.next().unwrap().split('\t').map(String::from).collect();
        Tsv { rows: l.map(|x| head.iter().cloned().zip(x.split('\t').map(String::from)).collect()).collect() }
    }
    pub fn get(&self, case: &str, th: &str) -> &HashMap<String, String> {
        self.rows.iter().find(|r| r["case"] == case && r["threads"] == th).unwrap_or_else(|| panic!("no row {case} {th}"))
    }
}

/// text size of figure 1: 1260 units are 510 pt wide in the printed report, so 16.6 units are 6.7 pt
const SCHEMA_PX: f64 = 16.6;

/// figure 1: the function figure, from the schema data of docs/ablauf.html, English labels
fn fig_schema() -> String {
    let a = ABLAUF.find("id=\"schema-data\">").unwrap() + "id=\"schema-data\">".len();
    let b = a + ABLAUF[a..].find("</script>").unwrap();
    let d: Value = serde_json::from_str(&ABLAUF[a..b]).unwrap();
    let mut o = vec![format!(r#"<defs><marker id="ar" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0 0L10 5L0 10z" fill="{INK}"/></marker></defs>"#)];
    for l in d["lanes"].as_array().unwrap() {
        let y = l["y"].as_f64().unwrap();
        o.push(text(20.0, y, l["label_en"].as_str().unwrap(), SCHEMA_PX, "start", GOLD, 500));
        o.push(line(20.0, y + 8.0, 1250.0, y + 8.0, LINE, 1.0));
    }
    let mut boxes: HashMap<String, (f64, f64, f64, f64)> = HashMap::new();
    for bx in d["boxes"].as_array().unwrap() {
        let f = |k: &str| bx[k].as_f64().unwrap();
        let (x, y, w, h) = (f("x"), f("y"), f("w"), f("h"));
        boxes.insert(bx["id"].as_str().unwrap().into(), (x, y, w, h));
        let kind = bx["kind"].as_str().unwrap();
        let gold = kind == "data" || kind == "core";
        let dash = if kind == "out" { r#" stroke-dasharray="4 3""# } else { "" };
        o.push(format!(r#"<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="5" fill="none" stroke="{}" stroke-width="{}"{dash}/>"#, if gold { GOLD } else { INK }, if gold { 2.0 } else { 1.2 }));
        o.push(text(x + 8.0, y + 24.0, bx["title_en"].as_str().unwrap(), SCHEMA_PX, "start", INK, 500));
        for (i, l) in bx["lines_en"].as_array().unwrap().iter().enumerate() {
            o.push(text(x + 8.0, y + 44.0 + i as f64 * 20.0, l.as_str().unwrap(), SCHEMA_PX, "start", SUB, 400));
        }
    }
    // the same routing as the drawing script and tests/ablauf.rs
    for ar in d["arrows"].as_array().unwrap() {
        let (ax, ay, aw, ah) = boxes[ar["from"].as_str().unwrap()];
        let (cx, cy, cw, ch) = boxes[ar["to"].as_str().unwrap()];
        let (x1, y1, x2, y2) = if ar["route"] == "h" {
            let y = (ay.max(cy) + (ay + ah).min(cy + ch)) / 2.0;
            if cx >= ax + aw {
                (ax + aw, y, cx, y)
            } else {
                (ax, y, cx + cw, y)
            }
        } else {
            let x = (ax.max(cx) + (ax + aw).min(cx + cw)) / 2.0;
            if cy >= ay + ah {
                (x, ay + ah, x, cy)
            } else {
                (x, ay, x, cy + ch)
            }
        };
        o.push(format!(r#"<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{INK}" stroke-width="1.2" marker-end="url(#ar)"/>"#));
    }
    svg(1260.0, 600.0, &o)
}

/// figure 2: wall time of every timed run, gc-io (gold) and the original (grey), per case, on a
/// logarithmic axis; A one thread, B four threads
fn fig_runs(runs: &Tsv) -> String {
    let (w, top, rh, x0, pw) = (760.0, 44.0, 15.0, 226.0, 226.0);
    let gap = 44.0;
    let h = top + rh * CASES.len() as f64 + 58.0;
    let all: Vec<f64> = runs.rows.iter().map(|r| r["wall_s"].parse::<f64>().unwrap()).collect();
    let (lo, hi) = (all.iter().cloned().fold(f64::MAX, f64::min), all.iter().cloned().fold(0.0, f64::max));
    let (e0, e1) = (lo.log10().floor() as i32, hi.log10().ceil() as i32);
    let mut o = vec![];
    for (pi, (th, lab)) in [("1", "A  one thread"), ("4", "B  four threads")].iter().enumerate() {
        let px = x0 + pi as f64 * (pw + gap);
        let x = |v: f64| px + (v.log10() - e0 as f64) / (e1 - e0) as f64 * pw;
        o.push(text(px, 14.0, lab, 11.0, "start", INK, 500));
        let ybot = top + rh * CASES.len() as f64;
        for e in e0..=e1 {
            let v = 10f64.powi(e);
            o.push(line(x(v), top - 6.0, x(v), ybot, LINE, 0.6));
            let s = if e < 0 { format!("{v}") } else { format!("{v:.0}") };
            o.push(text(x(v), ybot + 14.0, &s, 10.0, "middle", SUB, 400));
        }
        o.push(line(px, ybot, px + pw, ybot, INK, 0.8));
        o.push(text(px + pw / 2.0, ybot + 28.0, "wall time, s (log scale)", 10.0, "middle", INK, 400));
        for (ci, (case, _, _)) in CASES.iter().enumerate() {
            let cy = top + rh * ci as f64 + rh / 2.0;
            if pi == 0 {
                o.push(text(x0 - 10.0, cy + 3.5, case, 10.0, "end", INK, 400));
            }
            // the case without threads (faidx) appears in panel A only
            let want = if *th == "1" { ["1", "0"] } else { ["4", "4"] };
            for (tool, c, dy) in [("gc-io", GOLD, -2.5), ("original", GREY, 2.5)] {
                for r in runs.rows.iter().filter(|r| r["case"] == *case && want.contains(&r["threads"].as_str()) && r["tool"] == tool) {
                    let v: f64 = r["wall_s"].parse().unwrap();
                    o.push(format!(r#"<circle cx="{:.1}" cy="{:.1}" r="2.2" fill="{c}"/>"#, x(v), cy + dy));
                }
            }
        }
    }
    let ly = h - 4.0;
    o.push(format!(r#"<circle cx="{:.1}" cy="{:.1}" r="3" fill="{GOLD}"/>"#, x0 + 4.0, ly - 3.5));
    o.push(text(x0 + 12.0, ly, "gc-io", 10.0, "start", INK, 400));
    o.push(format!(r#"<circle cx="{:.1}" cy="{:.1}" r="3" fill="{GREY}"/>"#, x0 + 70.0, ly - 3.5));
    o.push(text(x0 + 78.0, ly, "original (htslib 1.19 tools)", 10.0, "start", INK, 400));
    svg(w, h, &o)
}

/// [@a, @b] -> [1, 2] in order of first citation; the numbered list replaces «refs»
fn cite(page: &str) -> String {
    let mut order: Vec<String> = vec![];
    let mut out = String::new();
    let mut rest = page;
    while let Some(i) = rest.find("[@") {
        let j = rest[i..].find(']').expect("unclosed citation") + i;
        out.push_str(&rest[..i]);
        let nums: Vec<String> = rest[i + 1..j]
            .split(',')
            .map(|k| {
                let k = k.trim().trim_start_matches('@').to_string();
                assert!(REFS.iter().any(|r| r.0 == k), "unknown reference {k}");
                if !order.contains(&k) {
                    order.push(k.clone());
                }
                (order.iter().position(|x| *x == k).unwrap() + 1).to_string()
            })
            .collect();
        out.push_str(&format!("[{}]", nums.join(", ")));
        rest = &rest[j + 1..];
    }
    out.push_str(rest);
    for r in REFS {
        assert!(order.iter().any(|k| k == r.0), "reference {} is never cited", r.0);
    }
    let list: Vec<String> = order.iter().map(|k| format!("+ {}", REFS.iter().find(|r| r.0 == k).unwrap().1.replace('*', "\\*"))).collect();
    out.replace("«refs»", &format!("#set text(size: 7.4pt)\n#set enum(numbering: \"1.\")\n{}", list.join("\n")))
}

fn fill(tpl: &str, v: &HashMap<String, String>) -> String {
    let mut out = String::new();
    let mut rest = tpl;
    while let Some(i) = rest.find('«') {
        out.push_str(&rest[..i]);
        let j = rest[i..].find('»').expect("unclosed «") + i;
        let k = &rest[i + '«'.len_utf8()..j];
        if k == "refs" {
            out.push_str("«refs»");
        } else {
            out.push_str(v.get(k).unwrap_or_else(|| panic!("no value for «{k}»")));
        }
        rest = &rest[j + '»'.len_utf8()..];
    }
    out.push_str(rest);
    out
}

fn f(x: &str, d: usize) -> String {
    format!("{:.*}", d, x.parse::<f64>().unwrap_or_else(|_| panic!("not a number: {x}")))
}

/// table 1: every case with both programs at one and four threads
fn speed_table(s: &Tsv) -> String {
    let mut t = String::from("table(columns: (auto, auto, auto, auto, auto, auto, auto, auto, auto), align: (left, left, right, right, right, right, right, right, left),\n  table.header([Case], [Original], [gc-io 1], [orig. 1], [×], [gc-io 4], [orig. 4], [×], [Same]),\n");
    for (case, _, orig) in CASES {
        let one = if s.rows.iter().any(|r| r["case"] == case && r["threads"] == "1") { "1" } else { "0" };
        let a = s.get(case, one);
        let four = s.rows.iter().find(|r| r["case"] == case && r["threads"] == "4");
        let same = s.rows.iter().filter(|r| r["case"] == case).all(|r| r["identical"] == "true");
        let c4 = match four {
            Some(b) => format!("[{}], [{}], [{}]", f(&b["gcio_wall_s"], 2), f(&b["orig_wall_s"], 2), f(&b["speedup"], 2)),
            None => "[–], [–], [–]".into(),
        };
        t.push_str(&format!(
            "  [`{}`], [{}], [{}], [{}], [{}], {c4}, [{}],\n",
            case,
            orig,
            f(&a["gcio_wall_s"], 2),
            f(&a["orig_wall_s"], 2),
            f(&a["speedup"], 2),
            if same { "yes" } else { "no" }
        ));
    }
    t.push(')');
    t
}

fn values(res: &str, version: &str, date: &str, doi: &str) -> (HashMap<String, String>, Tsv, Tsv) {
    let mut v: HashMap<String, String> = HashMap::new();
    v.insert("title".into(), TITLE.into());
    v.insert("version".into(), version.into());
    v.insert("date".into(), date.into());
    v.insert("doi".into(), doi.into());
    let s = Tsv::load(&format!("{res}/cloud-x86/summary.tsv"));
    let runs = Tsv::load(&format!("{res}/cloud-x86/runs.tsv"));
    for r in &s.rows {
        let p = format!("{}_{}", r["case"], r["threads"]);
        v.insert(format!("{p}_g"), f(&r["gcio_wall_s"], 2));
        v.insert(format!("{p}_o"), f(&r["orig_wall_s"], 2));
        v.insert(format!("{p}_x"), f(&r["speedup"], 1));
        v.insert(format!("{p}_gc"), f(&r["gcio_cpu_s"], 2));
        v.insert(format!("{p}_oc"), f(&r["orig_cpu_s"], 2));
        v.insert(format!("{p}_gm"), f(&r["gcio_rss_mb"], 0));
        v.insert(format!("{p}_om"), f(&r["orig_rss_mb"], 0));
    }
    let n = s.rows.len();
    let ident = s.rows.iter().filter(|r| r["identical"] == "true").count();
    v.insert("n_rows".into(), n.to_string());
    v.insert("n_ident".into(), ident.to_string());
    v.insert("n_cases".into(), CASES.len().to_string());
    for th in ["1", "4"] {
        let mut x: Vec<f64> = s.rows.iter().filter(|r| r["threads"] == th || (th == "1" && r["threads"] == "0")).map(|r| r["speedup"].parse().unwrap()).collect();
        x.sort_by(|a, b| a.total_cmp(b));
        v.insert(format!("faster_{th}"), x.iter().filter(|&&y| y > 1.0).count().to_string());
        v.insert(format!("cases_{th}"), x.len().to_string());
        v.insert(format!("min_{th}"), format!("{:.2}", x[0]));
        v.insert(format!("max_{th}"), format!("{:.1}", x[x.len() - 1]));
        v.insert(format!("med_{th}"), format!("{:.1}", x[x.len() / 2]));
        let cpu: f64 = s.rows.iter().filter(|r| r["threads"] == th || (th == "1" && r["threads"] == "0")).map(|r| r["gcio_cpu_s"].parse::<f64>().unwrap()).sum();
        let ocpu: f64 = s.rows.iter().filter(|r| r["threads"] == th || (th == "1" && r["threads"] == "0")).map(|r| r["orig_cpu_s"].parse::<f64>().unwrap()).sum();
        v.insert(format!("cpu_sum_{th}_g"), format!("{cpu:.0}"));
        v.insert(format!("cpu_sum_{th}_o"), format!("{ocpu:.0}"));
    }
    v.insert("cases_slow".into(), s.rows.iter().filter(|r| r["speedup"].parse::<f64>().unwrap() < 1.0).count().to_string());
    v.insert("repeats".into(), s.rows[0]["repeats"].clone());
    let ver = read(&format!("{res}/cloud-x86/versions.tsv"));
    for l in ver.lines().skip(1) {
        let (k, x) = l.split_once('\t').unwrap();
        v.insert(format!("ver_{k}"), x.replace('#', "\\#"));
    }
    v.insert("table_speed".into(), speed_table(&s));
    (v, s, runs)
}

pub fn main(a: &[&str]) {
    let (mut version, mut date, mut doi, mut html) = (gc_io::VERSION.to_string(), "December 2026".to_string(), "on Zenodo with the first release".to_string(), None);
    let mut i = 0;
    while i < a.len() {
        let v = a.get(i + 1).map(|s| s.to_string()).unwrap_or_else(|| panic!("{} needs a value", a[i]));
        match a[i] {
            "--version" => version = v,
            "--date" => date = v,
            "--doi" => doi = v,
            "--html" => html = Some(v),
            o => panic!("unknown option {o}"),
        }
        i += 2;
    }
    let res = std::env::var("GCIO_RESULTS").unwrap_or_else(|_| format!("{}/validation/results", env!("CARGO_MANIFEST_DIR")));
    let (v, _, runs) = values(&res, &version, &date, &doi);
    let src = cite(&fill(MAIN, &v));
    let figs = vec![("fig1.svg".to_string(), fig_schema().into_bytes()), ("fig2.svg".to_string(), fig_runs(&runs).into_bytes())];
    let (pdf, pages) = pdf_bytes(&src, &figs);
    if let Some(p) = html {
        std::fs::write(&p, html_page(&v["title"], &version, &pages, &figs)).expect("write .html");
    }
    use std::io::Write;
    std::io::stdout().write_all(&pdf).unwrap();
}

#[cfg(feature = "paper")]
fn pdf_bytes(src: &str, figs: &[(String, Vec<u8>)]) -> (Vec<u8>, Vec<String>) {
    crate::typ::pdf(src, figs, (2026, 12, 12))
}

#[cfg(not(feature = "paper"))]
fn pdf_bytes(_: &str, _: &[(String, Vec<u8>)]) -> (Vec<u8>, Vec<String>) {
    eprintln!("the report needs the Typst feature: cargo build --release --features paper");
    std::process::exit(2)
}

/// IBM Plex Mono for the HTML version (Latin subset): Typst keeps every figure as an SVG image with
/// live text, and an SVG image may use only fonts it carries itself
const FONT400: &[u8] = include_bytes!("../../fonts/plex-mono-400.woff2");
const FONT500: &[u8] = include_bytes!("../../fonts/plex-mono-500.woff2");

fn b64(d: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(d.len() / 3 * 4 + 4);
    for c in d.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            o.push(if i <= c.len() { A[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    o
}

fn font_face() -> String {
    [(400, FONT400), (500, FONT500)]
        .iter()
        .map(|(w, f)| format!("@font-face{{font-family:'IBM Plex Mono';font-weight:{w};font-style:normal;src:url(data:font/woff2;base64,{}) format('woff2')}}", b64(f)))
        .collect()
}

/// the HTML version: the same pages as the PDF, one SVG per page; every figure gets the fonts inside
/// its own SVG, the page text is drawn as outlines by Typst
fn html_page(title: &str, version: &str, pages: &[String], figs: &[(String, Vec<u8>)]) -> String {
    let ff = font_face();
    let mut h = format!(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n<title>{title}</title>\n<meta name=\"description\" content=\"gc-io software report, version {version}. Peter Jungwirth, PJ Labs.\">\n<style>{ff}body{{margin:0;background:#e8e6dc;font-family:'IBM Plex Mono',monospace}}header{{max-width:860px;margin:0 auto;padding:16px;font-size:13px;color:#141413}}header a{{color:#8a6d00}}.page{{max-width:860px;margin:0 auto 24px;background:#fff;box-shadow:0 1px 4px rgba(0,0,0,.2)}}.page svg{{display:block;width:100%;height:auto}}@media print{{header{{display:none}}.page{{box-shadow:none;margin:0;break-after:page}}}}</style>\n</head>\n<body>\n<header>{title} · version {version} · <a href=\"gc-io-report.pdf\">PDF</a></header>\n"
    );
    let swap: Vec<(String, String)> = figs
        .iter()
        .map(|(n, f)| {
            let s = String::from_utf8(f.clone()).expect("figure is UTF-8");
            let i = s.find('>').unwrap_or_else(|| panic!("{n}: no <svg> tag")) + 1;
            (b64(f), b64(format!("{}<style>{ff}</style>{}", &s[..i], &s[i..]).as_bytes()))
        })
        .collect();
    let mut seen = vec![false; swap.len()];
    for p in pages {
        let mut p = p.find("<svg").map_or(p.as_str(), |i| &p[i..]).to_string();
        for (k, (a, b)) in swap.iter().enumerate() {
            if p.contains(a.as_str()) {
                p = p.replace(a.as_str(), b);
                seen[k] = true;
            }
        }
        h.push_str("<div class=\"page\">");
        h.push_str(&p);
        h.push_str("</div>\n");
    }
    for (k, s) in seen.iter().enumerate() {
        assert!(*s, "{} not found in the pages of the HTML version", figs[k].0);
    }
    h.push_str("</body>\n</html>\n");
    h
}
