//! VCF-Kopf: Meta-Zeilen lesen, Wörterbücher wie htslib (`IDX`) aufbauen, Text erzeugen.

use std::collections::HashMap as StdMap;
use std::hash::{BuildHasherDefault, Hasher};

/// Schneller Hasher für kurze Schlüssel (FNV-1a); SipHash kostete beim Kodieren ~5 %.
#[derive(Default)]
pub struct Fnv(u64);

impl Hasher for Fnv {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, b: &[u8]) {
        let mut h = if self.0 == 0 {
            0xcbf2_9ce4_8422_2325
        } else {
            self.0
        };
        for &x in b {
            h ^= x as u64;
            h = h.wrapping_mul(0x100_0000_01b3);
        }
        self.0 = h;
    }
}

pub type HashMap<K, V> = StdMap<K, V, BuildHasherDefault<Fnv>>;
use std::io;

use crate::fehler::{fehler, Code};

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Value {
    /// `##key=value`
    Generic(String),
    /// `##key=<k=v,...>` (Werte roh, mit Anführungszeichen wie in der Datei)
    Structured(Vec<(String, String)>),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Line {
    pub key: String,
    pub value: Value,
}

impl Line {
    pub fn get(&self, k: &str) -> Option<&str> {
        match &self.value {
            Value::Structured(v) => v.iter().find(|(a, _)| a == k).map(|(_, b)| b.as_str()),
            Value::Generic(_) => None,
        }
    }

    pub fn id(&self) -> Option<&str> {
        self.get("ID")
    }

    fn format(&self, with_idx: Option<usize>) -> String {
        match &self.value {
            Value::Generic(v) => format!("##{}={}\n", self.key, v),
            Value::Structured(kv) => {
                let mut s = format!("##{}=<", self.key);
                let mut first = true;
                for (k, v) in kv {
                    if k == "IDX" {
                        continue;
                    }
                    if !first {
                        s.push(',');
                    }
                    first = false;
                    s.push_str(k);
                    s.push('=');
                    s.push_str(v);
                }
                if let Some(i) = with_idx {
                    s.push_str(&format!(",IDX={i}"));
                }
                s.push_str(">\n");
                s
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Type {
    Integer,
    Float,
    Flag,
    Character,
    String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Number {
    Fixed(u32),
    A,
    R,
    G,
    Var,
}

/// Definitions by their dictionary index: a plain array, because BCF decoding looks one up for
/// every INFO field of every record (a hash map cost 8 % of BCF to VCF on HG002).
#[derive(Clone, Debug, Default)]
pub struct IdxMap(Vec<Option<Def>>);

impl IdxMap {
    #[inline]
    pub fn get(&self, k: &usize) -> Option<&Def> {
        self.0.get(*k).and_then(|d| d.as_ref())
    }
    pub fn insert(&mut self, k: usize, d: Def) {
        if self.0.len() <= k {
            self.0.resize(k + 1, None);
        }
        self.0[k] = Some(d);
    }
    pub fn clear(&mut self) {
        self.0.clear();
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Def {
    pub ty: Type,
    pub number: Number,
    pub idx: usize,
}

/// Ein VCF/BCF-Kopf.
#[derive(Clone, Debug, Default)]
pub struct Header {
    pub lines: Vec<Line>,
    pub samples: Vec<String>,
    /// Gemeinsames Wörterbuch für FILTER/INFO/FORMAT (Index = BCF-Schlüssel).
    pub dict: Vec<Option<String>>,
    dict_map: HashMap<String, usize>,
    pub info: HashMap<String, Def>,
    pub format: HashMap<String, Def>,
    pub filter: HashMap<String, usize>,
    pub contigs: Vec<Option<String>>,
    contig_map: HashMap<String, usize>,
    /// Kontiglängen nach Index (0 = unbekannt).
    pub contig_len: Vec<u64>,
    /// Index im Wörterbuch → Info/Format-Typ für schnellen Zugriff.
    pub info_by_idx: IdxMap,
    pub format_by_idx: IdxMap,
}

fn parse_structured(s: &str) -> Option<Vec<(String, String)>> {
    // s ohne < >
    let b = s.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let ks = i;
        while i < b.len() && b[i] != b'=' && b[i] != b',' {
            i += 1;
        }
        let key = s[ks..i].trim().to_string();
        if i >= b.len() || b[i] == b',' {
            // Schlüssel ohne Wert: htslib verwirft die Zeile nicht, wir nehmen leer.
            out.push((key, String::new()));
            i += 1;
            continue;
        }
        i += 1; // '='
        let vs = i;
        if i < b.len() && b[i] == b'"' {
            i += 1;
            while i < b.len() && b[i] != b'"' {
                if b[i] == b'\\' {
                    i += 1;
                }
                i += 1;
            }
            i += 1;
        } else {
            while i < b.len() && b[i] != b',' {
                i += 1;
            }
        }
        let v = s[vs..i.min(b.len())].to_string();
        out.push((key, v));
        // bis zum Komma springen
        while i < b.len() && b[i] != b',' {
            i += 1;
        }
        i += 1;
    }
    Some(out)
}

fn parse_type(s: &str) -> Type {
    match s {
        "Integer" => Type::Integer,
        "Float" => Type::Float,
        "Flag" => Type::Flag,
        "Character" => Type::Character,
        _ => Type::String,
    }
}

fn parse_number(s: &str) -> Number {
    match s {
        "A" => Number::A,
        "R" => Number::R,
        "G" => Number::G,
        "." => Number::Var,
        n => n.parse().map(Number::Fixed).unwrap_or(Number::Var),
    }
}

const PASS_LINE: &str = "FILTER=<ID=PASS,Description=\"All filters passed\">";

impl Header {
    /// Liest den Kopftext (alle `##`-Zeilen und die `#CHROM`-Zeile).
    pub fn parse(text: &str) -> io::Result<Header> {
        let mut h = Header::default();
        let mut have_chrom = false;
        for raw in text.split('\n') {
            let l = raw.strip_suffix('\r').unwrap_or(raw);
            if l.is_empty() || l == "\0" {
                continue;
            }
            if let Some(m) = l.strip_prefix("##") {
                h.add_meta(m)?;
            } else if let Some(c) = l.strip_prefix("#CHROM") {
                let cols: Vec<&str> = c.split('\t').collect();
                if cols.len() > 9 {
                    h.samples = cols[9..].iter().map(|s| s.to_string()).collect();
                }
                have_chrom = true;
            }
        }
        if !have_chrom {
            return Err(fehler(Code::V001, "line #CHROM missing"));
        }
        h.ensure_pass();
        h.build_dicts();
        Ok(h)
    }

    /// Leerer Kopf mit Format-Zeile (für Schreiber).
    pub fn new(fileformat: &str) -> Header {
        let mut h = Header::default();
        h.lines.push(Line {
            key: "fileformat".into(),
            value: Value::Generic(fileformat.into()),
        });
        h.ensure_pass();
        h.build_dicts();
        h
    }

    fn add_meta(&mut self, m: &str) -> io::Result<()> {
        let (k, v) = m
            .split_once('=')
            .ok_or_else(|| fehler(Code::V001, format!("meta line without '=': ##{m}")))?;
        let value = if v.starts_with('<') && v.ends_with('>') {
            Value::Structured(parse_structured(&v[1..v.len() - 1]).unwrap())
        } else {
            Value::Generic(v.to_string())
        };
        let line = Line {
            key: k.to_string(),
            value,
        };
        // Gleiche strukturierte Zeile (Schlüssel + ID) zweimal: htslib behält die erste.
        if let Some(id) = line.id() {
            if matches!(line.key.as_str(), "INFO" | "FORMAT" | "FILTER" | "contig")
                && self
                    .lines
                    .iter()
                    .any(|x| x.key == line.key && x.id() == Some(id))
            {
                return Ok(());
            }
        }
        if line.key == "fileformat" {
            if let Some(i) = self.lines.iter().position(|x| x.key == "fileformat") {
                self.lines[i] = line;
                return Ok(());
            }
            self.lines.insert(0, line);
            return Ok(());
        }
        self.lines.push(line);
        Ok(())
    }

    /// Fügt eine Meta-Zeile hinzu (`key=value` oder `key=<...>`), ohne `##`.
    pub fn push_meta(&mut self, m: &str) -> io::Result<()> {
        self.add_meta(m)?;
        self.build_dicts();
        Ok(())
    }

    fn ensure_pass(&mut self) {
        if self
            .lines
            .iter()
            .any(|l| l.key == "FILTER" && l.id() == Some("PASS"))
        {
            return;
        }
        let m = PASS_LINE;
        let (k, v) = m.split_once('=').unwrap();
        let line = Line {
            key: k.into(),
            value: Value::Structured(parse_structured(&v[1..v.len() - 1]).unwrap()),
        };
        let at = if self
            .lines
            .first()
            .map(|l| l.key == "fileformat")
            .unwrap_or(false)
        {
            1
        } else {
            0
        };
        self.lines.insert(at, line);
    }

    /// Baut FILTER/INFO/FORMAT- und Contig-Wörterbuch wie htslib (PASS = 0, dann in
    /// Reihenfolge der Kopfzeilen; vorhandenes `IDX=` hat Vorrang).
    fn build_dicts(&mut self) {
        self.dict.clear();
        self.dict_map.clear();
        self.info.clear();
        self.format.clear();
        self.filter.clear();
        self.contigs.clear();
        self.contig_map.clear();
        self.contig_len.clear();
        self.info_by_idx.clear();
        self.format_by_idx.clear();
        let lines = self.lines.clone();
        // PASS immer 0
        self.dict_id("PASS", Some(0));
        for l in &lines {
            let Some(id) = l.id() else { continue };
            let want = l.get("IDX").and_then(|s| s.parse::<usize>().ok());
            match l.key.as_str() {
                "FILTER" => {
                    let i = self.dict_id(id, want);
                    self.filter.insert(id.to_string(), i);
                }
                "INFO" | "FORMAT" => {
                    let i = self.dict_id(id, want);
                    let d = Def {
                        ty: parse_type(l.get("Type").unwrap_or("String")),
                        number: parse_number(l.get("Number").unwrap_or(".")),
                        idx: i,
                    };
                    if l.key == "INFO" {
                        self.info.insert(id.to_string(), d);
                        self.info_by_idx.insert(i, d);
                    } else {
                        self.format.insert(id.to_string(), d);
                        self.format_by_idx.insert(i, d);
                    }
                }
                "contig" => {
                    if self.contig_map.contains_key(id) {
                        continue;
                    }
                    let i = want.unwrap_or(self.contigs.len());
                    if self.contigs.len() <= i {
                        self.contigs.resize(i + 1, None);
                        self.contig_len.resize(i + 1, 0);
                    }
                    self.contigs[i] = Some(id.to_string());
                    self.contig_len[i] = l.get("length").and_then(|s| s.parse().ok()).unwrap_or(0);
                    self.contig_map.insert(id.to_string(), i);
                }
                _ => {}
            }
        }
    }

    fn dict_id(&mut self, id: &str, want: Option<usize>) -> usize {
        if let Some(&i) = self.dict_map.get(id) {
            return i;
        }
        let i = want.unwrap_or(self.dict.len());
        if self.dict.len() <= i {
            self.dict.resize(i + 1, None);
        }
        self.dict[i] = Some(id.to_string());
        self.dict_map.insert(id.to_string(), i);
        i
    }

    pub fn contig_id(&self, name: &str) -> Option<usize> {
        self.contig_map.get(name).copied()
    }

    pub fn dict_index(&self, id: &str) -> Option<usize> {
        self.dict_map.get(id).copied()
    }

    /// Fügt eine fehlende Contig-Zeile hinzu (wie htslib bei unbekanntem CHROM).
    pub fn add_contig(&mut self, name: &str) -> usize {
        let line = format!("contig=<ID={name}>");
        let _ = self.add_meta(&line);
        self.build_dicts();
        self.contig_id(name).unwrap()
    }

    /// Fügt eine fehlende INFO/FORMAT-Zeile hinzu wie htslib (Number=1, Type=String,
    /// bei FORMAT/GT Type=String; Beschreibung "Dummy").
    pub fn add_dummy(&mut self, key: &str, id: &str) -> usize {
        let line = if key == "FILTER" {
            format!("FILTER=<ID={id},Description=\"Dummy\">")
        } else {
            format!("{key}=<ID={id},Number=1,Type=String,Description=\"Dummy\">")
        };
        let _ = self.add_meta(&line);
        self.build_dicts();
        self.dict_index(id).unwrap()
    }

    /// Kopf als VCF-Text (ohne IDX).
    pub fn to_vcf_text(&self) -> String {
        self.text(false)
    }

    /// Kopf als Text für BCF (mit IDX an FILTER/INFO/FORMAT/contig), ohne NUL.
    pub fn to_bcf_text(&self) -> String {
        self.text(true)
    }

    fn text(&self, idx: bool) -> String {
        let mut s = String::new();
        for l in &self.lines {
            let i = if idx {
                match (l.key.as_str(), l.id()) {
                    ("FILTER" | "INFO" | "FORMAT", Some(id)) => self.dict_index(id),
                    ("contig", Some(id)) => self.contig_id(id),
                    _ => None,
                }
            } else {
                None
            };
            s.push_str(&l.format(i));
        }
        s.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
        if !self.samples.is_empty() {
            s.push_str("\tFORMAT");
            for x in &self.samples {
                s.push('\t');
                s.push_str(x);
            }
        }
        s.push('\n');
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn woerterbuch_wie_htslib() {
        let t = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10>\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"a, b\">\n##FILTER=<ID=q10,Description=\"x\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
        let h = Header::parse(t).unwrap();
        assert_eq!(h.dict_index("PASS"), Some(0));
        assert_eq!(h.dict_index("DP"), Some(1));
        assert_eq!(h.dict_index("q10"), Some(2));
        assert_eq!(h.dict_index("GT"), Some(3));
        assert_eq!(h.samples, vec!["S1"]);
        let b = h.to_bcf_text();
        assert!(b.contains("##FILTER=<ID=PASS,Description=\"All filters passed\",IDX=0>\n##contig=<ID=chr1,length=10,IDX=0>"));
        assert!(b.contains("Description=\"a, b\",IDX=1>"));
        let back = Header::parse(&b).unwrap();
        assert_eq!(back.to_vcf_text(), h.to_vcf_text());
    }
}
