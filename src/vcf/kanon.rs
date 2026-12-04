//! Prüft, ob eine VCF-Datenzeile schon in der Form vorliegt, die htslib beim Schreiben
//! erzeugt (Kodieren als BCF und Zurückwandeln ergäbe dieselben Bytes). Solche Zeilen
//! können unverändert durchgereicht werden; das spart Kodieren und Dekodieren.
//!
//! Die Prüfung ist bewusst streng: Alles, was nicht sicher gleich bleibt (unbekannte
//! Schlüssel, fehlende Probenfelder, Zahlen in anderer Schreibweise, leere Werte …), ergibt
//! `false`, und der Aufrufer nimmt den vollen Weg. `GCIO_DURCHREICHEN=0` schaltet das
//! Durchreichen ab.

use super::bcf::fmt_g;
use super::header::{Header, Type};

/// Ob Durchreichen erlaubt ist (Schalter `GCIO_DURCHREICHEN=0` schaltet es ab).
pub fn erlaubt() -> bool {
    std::env::var("GCIO_DURCHREICHEN").as_deref() != Ok("0")
}

/// Zerlegt an einem Trennzeichen (mit memchr; schneller als `split` mit Abschluss).
#[derive(Clone)]
struct Teile<'a> {
    s: &'a [u8],
    c: u8,
    fertig: bool,
}

impl<'a> Iterator for Teile<'a> {
    type Item = &'a [u8];
    #[inline]
    fn next(&mut self) -> Option<&'a [u8]> {
        if self.fertig {
            return None;
        }
        match memchr::memchr(self.c, self.s) {
            Some(p) => {
                let t = &self.s[..p];
                self.s = &self.s[p + 1..];
                Some(t)
            }
            None => {
                self.fertig = true;
                Some(self.s)
            }
        }
    }
}

#[inline]
fn teile(s: &[u8], c: u8) -> Teile<'_> {
    Teile {
        s,
        c,
        fertig: false,
    }
}

#[inline]
fn int_ok(t: &[u8]) -> bool {
    let (neg, d) = match t.first() {
        Some(b'-') => (true, &t[1..]),
        _ => (false, t),
    };
    if d.is_empty() || d.len() > 10 || !d.iter().all(u8::is_ascii_digit) {
        return false;
    }
    if d[0] == b'0' && (d.len() > 1 || neg) {
        return false;
    }
    let mut v: i64 = 0;
    for &c in d {
        v = v * 10 + (c - b'0') as i64;
    }
    let v = if neg { -v } else { v };
    v >= i32::MIN as i64 + 8 && v <= i32::MAX as i64
}

/// Kommazahl in genau der Form von `%g` (6 Stellen), wie htslib sie schreibt.
#[inline]
fn float_ok(t: &[u8]) -> bool {
    let d = t.strip_prefix(b"-").unwrap_or(t);
    if d.is_empty() || !d[0].is_ascii_digit() {
        return false;
    }
    // Häufigster Fall: ganze Zahl mit höchstens 6 Stellen ohne führende Null.
    if d.len() <= 6 && d.iter().all(u8::is_ascii_digit) {
        return d[0] != b'0' || d.len() == 1;
    }
    if !d
        .iter()
        .all(|&c| c.is_ascii_digit() || matches!(c, b'.' | b'e' | b'+' | b'-'))
    {
        return false;
    }
    let Ok(s) = std::str::from_utf8(t) else {
        return false;
    };
    let Ok(v) = s.parse::<f64>() else {
        return false;
    };
    let mut b = Vec::with_capacity(16);
    fmt_g(&mut b, v as f32);
    b == t
}

/// Wert-Liste mit Komma; jedes Element ist "." oder erfüllt `ok`.
#[inline]
fn liste_ok(v: &[u8], ok: fn(&[u8]) -> bool) -> bool {
    !v.is_empty() && teile(v, b',').all(|x| x == b"." || ok(x))
}

fn gt_ok(g: &[u8]) -> bool {
    if g.is_empty() {
        return false;
    }
    for a in g.split(|&c| c == b'/' || c == b'|') {
        if a == b"." {
            continue;
        }
        // Allelnummer: Ziffern ohne führende Null, klein genug für die BCF-Kodierung.
        if a.is_empty() || a.len() > 6 || !a.iter().all(u8::is_ascii_digit) {
            return false;
        }
        if a[0] == b'0' && a.len() > 1 {
            return false;
        }
    }
    true
}

/// Alle Proben der Form Ziffer, `|` oder `/`, Ziffer, getrennt durch Tabs (Länge 4·n−1).
/// Je Byte ein Bereichs- und ein Gleichheitsvergleich mit festem Muster; ohne Sprünge,
/// damit der Übersetzer die 16er-Blöcke vektorisiert.
fn einfach_diploid(rest: &[u8]) -> bool {
    const LO: [u8; 4] = *b"0/0\t";
    const SPANNE: [u8; 4] = [9, 0, 9, 0];
    const ALT: [u8; 4] = *b"0|0\t";
    let pruefe = |c: u8, k: usize| -> u8 {
        let im = c.wrapping_sub(LO[k]) <= SPANNE[k];
        (im | (c == ALT[k])) as u8
    };
    let mut ok = 1u8;
    let mut bl = rest.chunks_exact(16);
    for b in &mut bl {
        let mut v = 1u8;
        for (j, &c) in b.iter().enumerate() {
            v &= pruefe(c, j & 3);
        }
        ok &= v;
    }
    for (j, &c) in bl.remainder().iter().enumerate() {
        ok &= pruefe(c, j & 3);
    }
    ok == 1
}

/// Probenspalten, die nur aus GT bestehen, in einem Durchlauf prüfen (gleiche Regeln wie
/// [`gt_ok`] je Probe, genau `ns` Proben).
fn nur_gt_ok(rest: &[u8], ns: usize) -> bool {
    // Häufigster Fall: alle Proben diploid mit einstelligen Allelen ("0|1\t…"), feste
    // Länge 4 je Probe; ohne Sprünge prüfbar (der Übersetzer vektorisiert die Schleife).
    if ns > 0 && rest.len() == 4 * ns - 1 && einfach_diploid(rest) {
        return true;
    }
    let mut proben = 1usize;
    let mut len = 0u32; // Ziffern im aktuellen Allel
    let mut erste = 0u8;
    let mut punkt = false;
    for &c in rest {
        match c {
            b'0'..=b'9' => {
                if punkt || (len > 0 && erste == b'0') || len == 6 {
                    return false;
                }
                if len == 0 {
                    erste = c;
                }
                len += 1;
            }
            b'.' => {
                if punkt || len > 0 {
                    return false;
                }
                punkt = true;
            }
            b'/' | b'|' | b'\t' => {
                if len == 0 && !punkt {
                    return false;
                }
                len = 0;
                punkt = false;
                if c == b'\t' {
                    proben += 1;
                }
            }
            _ => return false,
        }
    }
    (len > 0 || punkt) && proben == ns
}

fn str_key(k: &[u8]) -> Option<&str> {
    std::str::from_utf8(k).ok()
}

/// `true`, wenn `decode(encode(line)) == line` sicher gilt und der Kopf dabei nicht wächst.
pub fn kanonisch(h: &Header, line: &[u8]) -> bool {
    Pruefer::default().kanonisch(h, line)
}

/// Prüfer mit Zwischenspeicher für Schlüssel (aufeinanderfolgende Zeilen haben meist
/// dieselben INFO- und FORMAT-Schlüssel). Gilt für genau einen, unveränderten Kopf.
#[derive(Default)]
pub struct Pruefer {
    info: Vec<(Vec<u8>, Type)>,
    fmt: Vec<u8>,
    fmt_typen: [u8; 32],
    fmt_n: usize,
}

impl Pruefer {
    fn info_typ(&mut self, h: &Header, i: usize, k: &[u8]) -> Option<Type> {
        if let Some((ck, t)) = self.info.get(i) {
            if ck.as_slice() == k {
                return Some(*t);
            }
        }
        let t = str_key(k).and_then(|k| h.info.get(k))?.ty;
        if i < self.info.len() {
            self.info[i] = (k.to_vec(), t);
        } else if i == self.info.len() {
            self.info.push((k.to_vec(), t));
        }
        Some(t)
    }

    fn fmt_typen(&mut self, h: &Header, fmt: &[u8]) -> Option<usize> {
        if self.fmt_n > 0 && self.fmt == fmt {
            return Some(self.fmt_n);
        }
        self.fmt_n = 0;
        let mut nk = 0;
        for k in teile(fmt, b':') {
            if nk == self.fmt_typen.len() {
                return None;
            }
            let t = if k == b"GT" {
                h.format.get("GT")?;
                1
            } else {
                match str_key(k).and_then(|k| h.format.get(k)).map(|d| d.ty) {
                    Some(Type::Integer) => 2,
                    Some(Type::Float) => 3,
                    Some(Type::String) | Some(Type::Character) => 4,
                    _ => return None,
                }
            };
            self.fmt_typen[nk] = t;
            nk += 1;
        }
        self.fmt.clear();
        self.fmt.extend_from_slice(fmt);
        self.fmt_n = nk;
        Some(nk)
    }

    /// Wie [`kanonisch`].
    pub fn kanonisch(&mut self, h: &Header, line: &[u8]) -> bool {
        if line.is_empty() || memchr::memchr2(0, b'\r', line).is_some() {
            return false;
        }
        let mut it = teile(line, b'\t');
        let (
            Some(chrom),
            Some(pos),
            Some(id),
            Some(rf),
            Some(alt),
            Some(qual),
            Some(filt),
            Some(info),
        ) = (
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
        )
        else {
            return false;
        };
        if str_key(chrom).and_then(|c| h.contig_id(c)).is_none() {
            return false;
        }
        if !int_ok(pos) || pos[0] == b'-' || pos == b"0" {
            return false;
        }
        if id.is_empty() || rf.is_empty() || alt.is_empty() {
            return false;
        }
        if alt != b"." && teile(alt, b',').any(|a| a.is_empty()) {
            return false;
        }
        if qual != b"." && !float_ok(qual) {
            return false;
        }
        if filt.is_empty() {
            return false;
        }
        if filt != b"."
            && !teile(filt, b';').all(|f| str_key(f).is_some_and(|f| h.filter.contains_key(f)))
        {
            return false;
        }
        if info.is_empty() {
            return false;
        }
        if info != b"." {
            for (i, kv) in teile(info, b';').enumerate() {
                let (k, v) = match memchr::memchr(b'=', kv) {
                    Some(p) => (&kv[..p], Some(&kv[p + 1..])),
                    None => (kv, None),
                };
                let Some(ty) = self.info_typ(h, i, k) else {
                    return false;
                };
                let ok = match (ty, v) {
                    (Type::Flag, None) => true,
                    (Type::Flag, Some(_)) | (_, None) => false,
                    (Type::Integer, Some(v)) => liste_ok(v, int_ok),
                    (Type::Float, Some(v)) => liste_ok(v, float_ok),
                    (_, Some(v)) => !v.is_empty(),
                };
                if !ok {
                    return false;
                }
            }
        }
        let ns = h.samples.len();
        let Some(fmt) = it.next() else {
            return ns == 0;
        };
        if ns == 0 || fmt.is_empty() || fmt == b"." {
            return false;
        }
        // Typ je FORMAT-Schlüssel (GT gesondert).
        let Some(nk) = self.fmt_typen(h, fmt) else {
            return false;
        };
        let typen = self.fmt_typen;
        // Nur GT (z. B. 1000G mit Tausenden Proben): alle Proben in einem Durchlauf.
        if nk == 1 && typen[0] == 1 {
            return !it.fertig && nur_gt_ok(it.s, ns);
        }
        let mut n = 0;
        for s in it {
            n += 1;
            if n > ns {
                return false;
            }
            let mut fi = 0;
            for f in teile(s, b':') {
                if fi == nk {
                    return false;
                }
                let ok = match typen[fi] {
                    1 => gt_ok(f),
                    2 => liste_ok(f, int_ok),
                    3 => liste_ok(f, float_ok),
                    _ => !f.is_empty(),
                };
                if !ok {
                    return false;
                }
                fi += 1;
            }
            if fi != nk {
                return false;
            }
        }
        n == ns
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vcf::bcf;

    fn kopf(samples: &str) -> Header {
        let t = format!(
            "##fileformat=VCFv4.2\n##contig=<ID=1>\n##FILTER=<ID=q10,Description=\"\">\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"\">\n\
##INFO=<ID=AF,Number=A,Type=Float,Description=\"\">\n\
##INFO=<ID=DB,Number=0,Type=Flag,Description=\"\">\n\
##INFO=<ID=S,Number=1,Type=String,Description=\"\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">\n\
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"\">\n\
##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"\">\n\
##FORMAT=<ID=FT,Number=1,Type=String,Description=\"\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO{samples}\n"
        );
        Header::parse(&t).unwrap()
    }

    fn rund(h: &Header, l: &[u8]) -> Option<Vec<u8>> {
        let mut h2 = h.clone();
        let mut rec = Vec::new();
        bcf::encode(&mut h2, l, &mut rec).ok()?;
        let ls = u32::from_le_bytes(rec[0..4].try_into().unwrap()) as usize;
        let mut out = Vec::new();
        bcf::decode(&h2, &rec[8..8 + ls], &rec[8 + ls..], &mut out).ok()?;
        Some(out)
    }

    /// Jede Zeile, die als kanonisch gilt, muss die Rundreise unverändert überstehen.
    #[test]
    fn kanonisch_heisst_rundreise_gleich() {
        let h = kopf("\tFORMAT\tA\tB");
        let h0 = kopf("");
        let ja: &[&[u8]] = &[
            b"1\t100\t.\tA\tC\t50\tPASS\tDP=3;AF=0.5;DB;S=x\tGT:AD\t0/1:3,4\t1|1:.",
            b"1\t100\trs1\tA\t.\t.\t.\t.\tGT\t.\t./.",
            b"1\t5\t.\tAC\tA,ACC\t1.5e+06\tq10\tAF=1e-08,.\tGT:GL:FT\t0/2:-1.5,0,-3:PASS\t1:.:.",
            b"1\t7\t.\tA\tG\t0.333333\tPASS\tDP=-5\tGT\t0|1\t10/1",
        ];
        for l in ja {
            assert!(kanonisch(&h, l), "{}", String::from_utf8_lossy(l));
            assert_eq!(
                rund(&h, l).as_deref(),
                Some(*l),
                "{}",
                String::from_utf8_lossy(l)
            );
        }
        assert!(kanonisch(&h0, b"1\t1\t.\tA\tC\t.\t.\tDP=1"));
        let nein: &[&[u8]] = &[
            b"1\t100\t.\tA\tC\t50.0\tPASS\t.\tGT\t0/1\t0/1",
            b"1\t100\t.\tA\tC\t50\tPASS\tDP=03\tGT\t0/1\t0/1",
            b"1\t100\t.\tA\tC\t50\tPASS\tXX=1\tGT\t0/1\t0/1",
            b"1\t100\t.\tA\tC\t50\tPASS\t.\tGT:AD\t0/1\t0/1:1",
            b"1\t100\t.\tA\tC\t50\tPASS\t.\tGT\t0/1",
            b"1\t100\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/1\t0/1",
            b"2\t100\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/1",
            b"1\t100\t.\tA\tC\t50\tbad\t.\tGT\t0/1\t0/1",
            b"1\t100\t.\tA\tC\t50\tPASS\tDB=1\tGT\t0/1\t0/1",
            b"1\t100\t.\tA\tC\t50\tPASS\tAF=0.10\tGT\t0/1\t0/1",
            b"1\t100\t.\tA\tC\t50\tPASS\t.\tGT\t0/01\t0/1",
            b"1\t100\t.\tA\tC\t50\tPASS\t.\tGT:FT\t0/1:\t0/1:x",
            b"1\t100\t.\tA\tC,\t50\tPASS\t.\tGT\t0/1\t0/1",
            b"1\t100\t.\tA\tC\t50\tPASS\t\tGT\t0/1\t0/1",
            b"1\t0100\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/1",
            b"1\t100\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/1\r",
        ];
        for l in nein {
            assert!(!kanonisch(&h, l), "{}", String::from_utf8_lossy(l));
        }
    }

    #[test]
    fn nur_gt_wie_einzeln() {
        for (t, ok) in [
            ("0|0\t0|1\t1/1", true),
            ("0|0\t.\t./.", true),
            ("0|0\t0|01\t1/1", false),
            ("0|0\t\t1/1", false),
            ("0|0\t0|\t1/1", false),
            ("0|0\t0|1", false),
            ("0|0\t0|1\t1/1\t0", false),
            ("10|2\t0\t1234567", false),
            ("10|2\t0\t123456", true),
            ("0|0\t0:1\t1/1", false),
            ("0|0\t..\t1/1", false),
        ] {
            assert_eq!(nur_gt_ok(t.as_bytes(), 3), ok, "{t}");
            let einzeln = t.split('\t').count() == 3 && t.split('\t').all(|g| gt_ok(g.as_bytes()));
            assert_eq!(einzeln, ok, "{t}");
        }
    }

    #[test]
    fn kommazahlen() {
        for (t, ok) in [
            ("50", true),
            ("0", true),
            ("-0", true),
            ("05", false),
            ("1234567", false),
            ("1.23457e+06", true),
            ("0.000199681", true),
            ("0.1", true),
            ("0.10", false),
            ("1e-08", true),
            ("1e-8", false),
            ("nan", false),
        ] {
            assert_eq!(float_ok(t.as_bytes()), ok, "{t}");
        }
    }
}
