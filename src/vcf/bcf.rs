//! BCF 2.2: Datensätze kodieren (VCF-Zeile → BCF) und dekodieren (BCF → VCF-Zeile)
//! wie htslib 1.19 `vcf_parse` / `vcf_format`, geprüft gegen `bcftools view`.

use std::io;

use super::header::{Header, Type};
use crate::fehler::{fehler, Code};

pub const BT_NULL: u8 = 0;
pub const BT_INT8: u8 = 1;
pub const BT_INT16: u8 = 2;
pub const BT_INT32: u8 = 3;
pub const BT_FLOAT: u8 = 5;
pub const BT_CHAR: u8 = 7;

pub const FLOAT_MISSING: u32 = 0x7F80_0001;
pub const FLOAT_EOV: u32 = 0x7F80_0002;
pub const I32_MISSING: i32 = i32::MIN;
pub const I32_EOV: i32 = i32::MIN + 1;

fn enc_size(o: &mut Vec<u8>, n: usize, ty: u8) {
    if n < 15 {
        o.push(((n as u8) << 4) | ty);
    } else {
        o.push(0xf0 | ty);
        enc_int1(o, n as i32);
    }
}

/// Eine einzelne Ganzzahl mit kleinstem Typ (htslib `bcf_enc_int1`).
fn enc_int1(o: &mut Vec<u8>, x: i32) {
    if x == I32_EOV {
        o.extend_from_slice(&[0x11, 0x81]);
    } else if x == I32_MISSING {
        o.extend_from_slice(&[0x11, 0x80]);
    } else if (-120..=127).contains(&x) {
        o.push(0x11);
        o.push(x as i8 as u8);
    } else if (-32760..=32767).contains(&x) {
        o.push(0x12);
        o.extend_from_slice(&(x as i16).to_le_bytes());
    } else {
        o.push(0x13);
        o.extend_from_slice(&x.to_le_bytes());
    }
}

/// Kleinster Ganzzahltyp für die Werte (ohne fehlend/Ende), wie `bcf_enc_vint`.
fn int_type(v: &[i32]) -> u8 {
    let mut min = i32::MAX;
    let mut max = i32::MIN;
    for &x in v {
        if x == I32_MISSING || x == I32_EOV {
            continue;
        }
        min = min.min(x);
        max = max.max(x);
    }
    if max == i32::MIN {
        return BT_INT8;
    }
    if max <= 127 && min >= -120 {
        BT_INT8
    } else if max <= 32767 && min >= -32760 {
        BT_INT16
    } else {
        BT_INT32
    }
}

fn put_ints(o: &mut Vec<u8>, v: &[i32], ty: u8) {
    for &x in v {
        match ty {
            BT_INT8 => o.push(match x {
                I32_MISSING => 0x80,
                I32_EOV => 0x81,
                _ => x as i8 as u8,
            }),
            BT_INT16 => o.extend_from_slice(
                &(match x {
                    I32_MISSING => i16::MIN,
                    I32_EOV => i16::MIN + 1,
                    _ => x as i16,
                })
                .to_le_bytes(),
            ),
            _ => o.extend_from_slice(&x.to_le_bytes()),
        }
    }
}

fn enc_vint(o: &mut Vec<u8>, v: &[i32]) {
    let ty = int_type(v);
    enc_size(o, v.len(), ty);
    put_ints(o, v, ty);
}

fn enc_vchar(o: &mut Vec<u8>, s: &[u8]) {
    enc_size(o, s.len(), BT_CHAR);
    o.extend_from_slice(s);
}

fn enc_vfloat(o: &mut Vec<u8>, v: &[u32]) {
    enc_size(o, v.len(), BT_FLOAT);
    for x in v {
        o.extend_from_slice(&x.to_le_bytes());
    }
}

/// strtol-artig: Zahl am Anfang; `None` bei "." oder ohne Ziffern.
fn parse_i32(s: &[u8]) -> Option<i32> {
    if s.is_empty() || s == b"." {
        return None;
    }
    let mut i = 0;
    let neg = match s[0] {
        b'-' => {
            i = 1;
            true
        }
        b'+' => {
            i = 1;
            false
        }
        _ => false,
    };
    let st = i;
    let mut v: i64 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = (v * 10 + (s[i] - b'0') as i64).min(1 << 40);
        i += 1;
    }
    if i == st {
        return None;
    }
    let v = if neg { -v } else { v };
    Some(v.clamp(i32::MIN as i64 + 8, i32::MAX as i64) as i32)
}

fn parse_f32(s: &[u8]) -> u32 {
    if s.is_empty() || s == b"." {
        return FLOAT_MISSING;
    }
    let t = std::str::from_utf8(s).unwrap_or("");
    match t.parse::<f64>() {
        Ok(v) => (v as f32).to_bits(),
        Err(_) => {
            // strtod liest so viel wie möglich; z. B. "nan", "inf" sind oben enthalten.
            let mut end = 0;
            for k in (1..=t.len()).rev() {
                if t.is_char_boundary(k) && t[..k].parse::<f64>().is_ok() {
                    end = k;
                    break;
                }
            }
            if end == 0 {
                FLOAT_MISSING
            } else {
                (t[..end].parse::<f64>().unwrap() as f32).to_bits()
            }
        }
    }
}

/// Zerlegt an einem Trennzeichen (memchr; gleiche Teile wie `slice::split`).
fn split(s: &[u8], c: u8) -> Teile<'_> {
    Teile {
        s,
        c,
        fertig: false,
    }
}

pub(crate) struct Teile<'a> {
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

/// Kodiert eine VCF-Datenzeile (ohne Zeilenende) als BCF-Datensatz inklusive der beiden
/// Längenfelder. Fehlende Kopfzeilen werden wie bei htslib ergänzt (`hdr` ändert sich).
pub fn encode(hdr: &mut Header, line: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    encode_mit(hdr, line, out, schnell_gt())
}

/// Schalter `GCIO_GT_FAST=0`: Zeilen mit FORMAT `GT` und nur `d|d`/`d/d` nehmen den
/// allgemeinen Weg.
fn schnell_gt() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("GCIO_GT_FAST").map_or(true, |x| x != "0"))
}

/// Probenteil einer Zeile mit FORMAT `GT`, wenn jede Probe genau `d|d` oder `d/d` mit einer
/// Ziffer ist (1000 Genomes): die BCF-Werte als int8, 2 je Probe, wie der allgemeine Weg sie
/// schreibt ((Allel + 1) << 1 | phasiert). Sonst `None`. 1000G chr22 VCF→BCF mit 1 Faden
/// verbrachte vorher die meiste Zeit im Zerlegen der 2504 Probenfelder je Zeile.
fn gt_kompakt(r: &[u8], n: usize) -> Option<Vec<u8>> {
    if n == 0 || r.len() != 4 * n - 1 {
        return None;
    }
    let mut v = vec![0u8; 2 * n];
    let mut ok = true;
    for (i, w) in v.chunks_exact_mut(2).enumerate() {
        let g = &r[4 * i..4 * i + 3];
        let (a, sep, b) = (g[0].wrapping_sub(b'0'), g[1], g[2].wrapping_sub(b'0'));
        let tab = 4 * i + 3 >= r.len() || r[4 * i + 3] == b'\t';
        ok &= a < 10 && b < 10 && (sep == b'|' || sep == b'/') && tab;
        w[0] = (a.wrapping_add(1)) << 1;
        w[1] = ((b.wrapping_add(1)) << 1) | (sep == b'|') as u8;
    }
    ok.then_some(v)
}

fn encode_mit(hdr: &mut Header, line: &[u8], out: &mut Vec<u8>, schnell: bool) -> io::Result<()> {
    let mut cols: Vec<&[u8]> = Vec::with_capacity(10 + hdr.samples.len());
    let mut teile = split(line, b'\t');
    cols.extend(teile.by_ref().take(9));
    let mut gt = None;
    if !teile.fertig {
        let rest = teile.s;
        if schnell && cols[8] == b"GT" {
            gt = gt_kompakt(rest, hdr.samples.len());
        }
        if gt.is_none() {
            cols.extend(teile);
        }
    }
    if cols.len() < 8 {
        return Err(fehler(Code::V002, format!("only {} columns", cols.len())));
    }
    let chrom = std::str::from_utf8(cols[0]).map_err(|_| fehler(Code::V002, "CHROM not UTF-8"))?;
    let tid = match hdr.contig_id(chrom) {
        Some(t) => t,
        None => hdr.add_contig(chrom),
    };
    let pos = parse_i32(cols[1]).ok_or_else(|| fehler(Code::V002, "POS not a number"))? - 1;
    let ref_ = cols[3];
    let mut rlen = ref_.len() as i32;
    let qual = if cols[5] == b"." {
        FLOAT_MISSING
    } else {
        parse_f32(cols[5])
    };
    out.clear();
    out.extend_from_slice(&[0u8; 8]);
    let shared_start = out.len();
    out.extend_from_slice(&(tid as i32).to_le_bytes());
    out.extend_from_slice(&pos.to_le_bytes());
    out.extend_from_slice(&0i32.to_le_bytes()); // rlen, später
    out.extend_from_slice(&qual.to_le_bytes());
    out.extend_from_slice(&[0u8; 8]); // n_info/n_allele, n_sample/n_fmt
                                      // ID
    if cols[2] == b"." {
        enc_vchar(out, b"");
    } else {
        enc_vchar(out, cols[2]);
    }
    // Allele
    enc_vchar(out, ref_);
    let mut n_allele = 1u32;
    if cols[4] != b"." {
        for a in split(cols[4], b',') {
            enc_vchar(out, a);
            n_allele += 1;
        }
    }
    // FILTER
    if cols[6] == b"." {
        enc_size(out, 0, BT_NULL);
    } else {
        let mut ids = Vec::new();
        for f in split(cols[6], b';') {
            let name = std::str::from_utf8(f).unwrap_or("");
            let i = match hdr.filter.get(name) {
                Some(&i) => i,
                None => hdr.add_dummy("FILTER", name),
            };
            ids.push(i as i32);
        }
        enc_vint(out, &ids);
    }
    // INFO
    let mut n_info = 0u32;
    let mut ints: Vec<i32> = Vec::new();
    if cols[7] != b"." && !cols[7].is_empty() {
        for kv in split(cols[7], b';') {
            if kv.is_empty() {
                continue;
            }
            let (k, v) = match kv.iter().position(|&c| c == b'=') {
                Some(p) => (&kv[..p], Some(&kv[p + 1..])),
                None => (kv, None),
            };
            let key = std::str::from_utf8(k).unwrap_or("");
            let def = match hdr.info.get(key) {
                Some(d) => *d,
                None => {
                    hdr.add_dummy("INFO", key);
                    hdr.info[key]
                }
            };
            enc_int1(out, def.idx as i32);
            n_info += 1;
            match (def.ty, v) {
                (Type::Flag, _) | (_, None) => enc_size(out, 0, BT_NULL),
                (Type::Integer, Some(v)) => {
                    let mut ib = std::mem::take(&mut ints);
                    ib.clear();
                    ib.extend(split(v, b',').map(|x| parse_i32(x).unwrap_or(I32_MISSING)));
                    let vals = &ib;
                    if key == "END" {
                        if let Some(&e) = vals.first() {
                            if e != I32_MISSING && e > pos {
                                rlen = e - pos;
                            }
                        }
                    }
                    enc_vint(out, vals);
                    ints = ib;
                }
                (Type::Float, Some(v)) => {
                    if !v.contains(&b',') {
                        enc_vfloat(out, &[parse_f32(v)]);
                    } else {
                        let vals: Vec<u32> = split(v, b',').map(parse_f32).collect();
                        enc_vfloat(out, &vals);
                    }
                }
                (_, Some(v)) => enc_vchar(out, v),
            }
        }
    }
    let n_sample = hdr.samples.len();
    let mut n_fmt = 0u32;
    let shared_len = out.len() - shared_start;
    if let Some(g) = &gt {
        let def = match hdr.format.get("GT") {
            Some(d) => *d,
            None => {
                hdr.add_dummy("FORMAT", "GT");
                hdr.format["GT"]
            }
        };
        n_fmt = 1;
        enc_int1(out, def.idx as i32);
        enc_size(out, 2, BT_INT8);
        out.extend_from_slice(g);
    } else if n_sample > 0 && cols.len() > 8 && cols[8] != b"." {
        let keys: Vec<&[u8]> = split(cols[8], b':').collect();
        let nk = keys.len();
        // Feldgrenzen aller Proben flach ablegen (keine Zuteilung je Probe: 1000G hat
        // 2504 Proben je Zeile). (start, ende); fehlend = (usize::MAX, 0).
        let mut sf: Vec<(usize, usize)> = vec![(usize::MAX, 0); n_sample * nk];
        for s in 0..n_sample {
            let Some(c) = cols.get(9 + s) else { continue };
            let base = c.as_ptr() as usize - line.as_ptr() as usize;
            let mut st = 0;
            let mut k = 0;
            while k < nk {
                let e = memchr::memchr(b':', &c[st..])
                    .map(|x| st + x)
                    .unwrap_or(c.len());
                sf[s * nk + k] = (base + st, base + e);
                k += 1;
                if e >= c.len() {
                    break;
                }
                st = e + 1;
            }
        }
        let field = |s: usize, fi: usize| -> Option<&[u8]> {
            let (a, b) = sf[s * nk + fi];
            if a == usize::MAX {
                None
            } else {
                Some(&line[a..b])
            }
        };
        let mut flat: Vec<i32> = Vec::new();
        for (fi, k) in keys.iter().enumerate() {
            let key = std::str::from_utf8(k).unwrap_or("");
            let def = match hdr.format.get(key) {
                Some(d) => *d,
                None => {
                    hdr.add_dummy("FORMAT", key);
                    hdr.format[key]
                }
            };
            n_fmt += 1;
            enc_int1(out, def.idx as i32);
            let count = |f: Option<&[u8]>, seps: &[u8]| -> usize {
                match f {
                    Some(f) => 1 + f.iter().filter(|c| seps.contains(c)).count(),
                    None => 1,
                }
            };
            if key == "GT" {
                let maxp = (0..n_sample)
                    .map(|s| count(field(s, fi), b"/|"))
                    .max()
                    .unwrap_or(1)
                    .max(1);
                flat.clear();
                flat.resize(maxp * n_sample, I32_EOV);
                for s in 0..n_sample {
                    let row = &mut flat[s * maxp..(s + 1) * maxp];
                    let Some(g) = field(s, fi) else {
                        // Feld fehlt in der Probe: htslib speichert "fehlend" (0x80).
                        row[0] = I32_MISSING;
                        continue;
                    };
                    let mut phased = false;
                    let mut i = 0;
                    let mut j = 0;
                    loop {
                        let st = i;
                        while i < g.len() && g[i] != b'/' && g[i] != b'|' {
                            i += 1;
                        }
                        let a = &g[st..i];
                        let al = if a == b"." || a.is_empty() {
                            -1
                        } else {
                            parse_i32(a).unwrap_or(-1)
                        };
                        row[j] = ((al + 1) << 1) | phased as i32;
                        j += 1;
                        if i >= g.len() {
                            break;
                        }
                        phased = g[i] == b'|';
                        i += 1;
                    }
                }
                let ty = int_type(&flat);
                enc_size(out, maxp, ty);
                put_ints(out, &flat, ty);
                continue;
            }
            match def.ty {
                Type::Integer => {
                    let maxn = (0..n_sample)
                        .map(|s| count(field(s, fi), b","))
                        .max()
                        .unwrap_or(1)
                        .max(1);
                    flat.clear();
                    flat.resize(maxn * n_sample, I32_EOV);
                    for s in 0..n_sample {
                        let row = &mut flat[s * maxn..(s + 1) * maxn];
                        match field(s, fi) {
                            Some(f) => {
                                for (j, x) in split(f, b',').enumerate() {
                                    row[j] = parse_i32(x).unwrap_or(I32_MISSING);
                                }
                            }
                            None => row[0] = I32_MISSING,
                        }
                    }
                    let ty = int_type(&flat);
                    enc_size(out, maxn, ty);
                    put_ints(out, &flat, ty);
                }
                Type::Float => {
                    let maxn = (0..n_sample)
                        .map(|s| count(field(s, fi), b","))
                        .max()
                        .unwrap_or(1)
                        .max(1);
                    enc_size(out, maxn, BT_FLOAT);
                    for s in 0..n_sample {
                        let mut j = 0;
                        if let Some(f) = field(s, fi) {
                            for x in split(f, b',') {
                                out.extend_from_slice(&parse_f32(x).to_le_bytes());
                                j += 1;
                            }
                        } else {
                            out.extend_from_slice(&FLOAT_MISSING.to_le_bytes());
                            j = 1;
                        }
                        for _ in j..maxn {
                            out.extend_from_slice(&FLOAT_EOV.to_le_bytes());
                        }
                    }
                }
                _ => {
                    // htslib zählt das Trennzeichen mit (Länge + 1); "." und fehlende Felder
                    // zählen nicht (gemessen mit bcftools 1.19, siehe Test).
                    let maxn = (0..n_sample)
                        .filter_map(|s| field(s, fi))
                        .filter(|v| *v != b".")
                        .map(|v| v.len() + 1)
                        .max()
                        .unwrap_or(1)
                        .max(1);
                    enc_size(out, maxn, BT_CHAR);
                    for s in 0..n_sample {
                        let v = field(s, fi).unwrap_or(b".");
                        out.extend_from_slice(v);
                        out.extend(std::iter::repeat_n(0u8, maxn - v.len()));
                    }
                }
            }
        }
    }
    let indiv_len = out.len() - shared_start - shared_len;
    out[0..4].copy_from_slice(&(shared_len as u32).to_le_bytes());
    out[4..8].copy_from_slice(&(indiv_len as u32).to_le_bytes());
    let s = shared_start;
    out[s + 8..s + 12].copy_from_slice(&rlen.to_le_bytes());
    out[s + 16..s + 20].copy_from_slice(&(n_info | (n_allele << 16)).to_le_bytes());
    out[s + 20..s + 24].copy_from_slice(&((n_sample as u32) | (n_fmt << 24)).to_le_bytes());
    Ok(())
}

// ---------------------------------------------------------------- Dekodieren

struct Rd<'a> {
    b: &'a [u8],
    p: usize,
}

#[cold]
#[inline(never)]
fn abgeschnitten() -> io::Error {
    fehler(Code::C001, "record truncated")
}

#[cold]
#[inline(never)]
fn kein_int(ty: u8) -> io::Error {
    fehler(Code::C001, format!("type {ty} is not an integer"))
}

impl<'a> Rd<'a> {
    // The readers run for every field of every record; inline and with the error paths out of
    // line they cost a third less (BCF to VCF HG002, 1 thread).
    #[inline]
    fn need(&self, n: usize) -> io::Result<()> {
        if self.p + n > self.b.len() {
            return Err(abgeschnitten());
        }
        Ok(())
    }
    #[inline]
    fn u8(&mut self) -> io::Result<u8> {
        self.need(1)?;
        self.p += 1;
        Ok(self.b[self.p - 1])
    }
    #[inline]
    fn bytes(&mut self, n: usize) -> io::Result<&'a [u8]> {
        self.need(n)?;
        self.p += n;
        Ok(&self.b[self.p - n..self.p])
    }
    #[inline]
    fn i32(&mut self) -> io::Result<i32> {
        Ok(i32::from_le_bytes(self.bytes(4)?.try_into().unwrap()))
    }
    #[inline]
    fn u32(&mut self) -> io::Result<u32> {
        Ok(u32::from_le_bytes(self.bytes(4)?.try_into().unwrap()))
    }
    /// Typbeschreibung → (Anzahl, Typ)
    #[inline]
    fn size(&mut self) -> io::Result<(usize, u8)> {
        let d = self.u8()?;
        let ty = d & 0xf;
        let n = (d >> 4) as usize;
        if n == 15 {
            return self.long_size(ty);
        }
        Ok((n, ty))
    }
    #[inline(never)]
    fn long_size(&mut self, ty: u8) -> io::Result<(usize, u8)> {
        let v = self.typed_int()?;
        if v < 0 {
            return Err(fehler(Code::C001, "negative length"));
        }
        Ok((v as usize, ty))
    }
    #[inline]
    fn typed_int(&mut self) -> io::Result<i32> {
        let (n, ty) = self.size()?;
        if n != 1 {
            return Err(fehler(Code::C001, "integer expected"));
        }
        self.int(ty)
    }
    #[inline]
    fn int(&mut self, ty: u8) -> io::Result<i32> {
        Ok(match ty {
            BT_INT8 => {
                let x = self.u8()? as i8;
                match x {
                    -128 => I32_MISSING,
                    -127 => I32_EOV,
                    _ => x as i32,
                }
            }
            BT_INT16 => {
                let x = i16::from_le_bytes(self.bytes(2)?.try_into().unwrap());
                match x {
                    i16::MIN => I32_MISSING,
                    x if x == i16::MIN + 1 => I32_EOV,
                    _ => x as i32,
                }
            }
            BT_INT32 => self.i32()?,
            _ => return Err(kein_int(ty)),
        })
    }
}

#[cold]
#[inline(never)]
fn typ_unbekannt(ty: u8) -> io::Error {
    fehler(Code::C001, format!("unknown type {ty}"))
}

#[inline]
fn type_size(ty: u8) -> io::Result<usize> {
    Ok(match ty {
        BT_NULL => 0,
        BT_INT8 | BT_CHAR => 1,
        BT_INT16 => 2,
        BT_INT32 | BT_FLOAT => 4,
        _ => return Err(typ_unbekannt(ty)),
    })
}

/// Formatiert eine Kommazahl wie htslib (`%g`, 6 Stellen).
pub fn fmt_g(out: &mut Vec<u8>, v: f32) {
    let v = v as f64;
    if v.is_nan() {
        out.extend_from_slice(b"nan");
        return;
    }
    if v.is_infinite() {
        out.extend_from_slice(if v > 0.0 { b"inf" } else { b"-inf" });
        return;
    }
    if v == 0.0 {
        out.extend_from_slice(if v.is_sign_negative() { b"-0" } else { b"0" });
        return;
    }
    if schnell_g() && g_schnell(out, v) {
        return;
    }
    fmt_g_langsam(out, v);
}

fn schnell_g() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("GCIO_FMT_G").map_or(true, |x| x != "0"))
}

/// `%g` ohne Formatiermaschinerie für Werte mit Zehnerexponent -4..5 (fast alle Werte in
/// VCF/SAM): `v * 10^(5-X)` exakt als Ganzzahl gerundet (halb auf gerade, wie printf),
/// daraus sechs Ziffern mit Komma. Sonst `false` und der allgemeine Weg.
fn g_schnell(out: &mut Vec<u8>, v: f64) -> bool {
    let f = v as f32;
    let bits = f.to_bits();
    let be = ((bits >> 23) & 0xff) as i32;
    if be == 0 || be == 255 {
        return false;
    }
    let m = ((bits & 0x7f_ffff) | 0x80_0000) as u128;
    let e2 = be - 150; // |v| = m * 2^e2
    let a = v.abs();
    let mut x = a.log10().floor() as i32;
    let rund = |x: i32| -> Option<u128> {
        if !(-4..=5).contains(&x) {
            return None;
        }
        let n = m * 10u128.pow((5 - x) as u32);
        Some(if e2 >= 0 {
            n << e2
        } else {
            let sh = (-e2) as u32;
            if sh >= 120 {
                return None;
            }
            let q = n >> sh;
            let r = n - (q << sh);
            let half = 1u128 << (sh - 1);
            if r > half || (r == half && q & 1 == 1) {
                q + 1
            } else {
                q
            }
        })
    };
    let mut r = match rund(x) {
        Some(r) => r,
        None => return false,
    };
    if r < 100_000 {
        x -= 1;
        r = match rund(x) {
            Some(r) => r,
            None => return false,
        };
    }
    if r >= 1_000_000 {
        x += 1;
        r = match rund(x) {
            Some(r) => r,
            None => return false,
        };
    }
    if !(100_000..1_000_000).contains(&r) {
        return false;
    }
    // r hat sechs Ziffern; Komma nach 1 + x Ziffern (x < 0: führende Nullen).
    let mut d = [0u8; 6];
    let mut t = r as u32;
    for k in (0..6).rev() {
        d[k] = b'0' + (t % 10) as u8;
        t /= 10;
    }
    if v < 0.0 {
        out.push(b'-');
    }
    let ganz = x + 1;
    let mut nach: &[u8];
    if ganz > 0 {
        out.extend_from_slice(&d[..ganz as usize]);
        nach = &d[ganz as usize..];
    } else {
        out.push(b'0');
        nach = &d[..];
    }
    while let [rest @ .., b'0'] = nach {
        nach = rest;
    }
    if !nach.is_empty() || ganz <= 0 {
        out.push(b'.');
        for _ in 0..(-ganz).max(0) {
            out.push(b'0');
        }
        out.extend_from_slice(nach);
    }
    true
}

fn fmt_g_langsam(out: &mut Vec<u8>, v: f64) {
    let e = format!("{:.5e}", v);
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    if !(-4..6).contains(&exp) {
        let m = trim_zeros(mant);
        out.extend_from_slice(m.as_bytes());
        out.push(b'e');
        out.push(if exp < 0 { b'-' } else { b'+' });
        let a = exp.abs();
        if a < 10 {
            out.push(b'0');
        }
        out.extend_from_slice(a.to_string().as_bytes());
    } else {
        let prec = (5 - exp).max(0) as usize;
        let f = format!("{:.*}", prec, v);
        out.extend_from_slice(trim_zeros(&f).as_bytes());
    }
}

fn trim_zeros(s: &str) -> &str {
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.')
    } else {
        s
    }
}

#[inline]
fn push_int(out: &mut Vec<u8>, x: i32) {
    if (0..10).contains(&x) {
        out.push(b'0' + x as u8);
        return;
    }
    let mut buf = [0u8; 12];
    let mut i = buf.len();
    let neg = x < 0;
    let mut v = (x as i64).unsigned_abs();
    while v > 0 {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
    }
    if neg {
        i -= 1;
        buf[i] = b'-';
    }
    out.extend_from_slice(&buf[i..]);
}

/// Wandelt einen BCF-Datensatz (ab l_shared, ohne die zwei Längenfelder: `shared` und
/// `indiv`) in eine VCF-Zeile ohne Zeilenende.
pub fn decode(hdr: &Header, shared: &[u8], indiv: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    let mut r = Rd { b: shared, p: 0 };
    let tid = r.i32()?;
    let pos = r.i32()?;
    let _rlen = r.i32()?;
    let qual = r.u32()?;
    let na = r.u32()?;
    let ns = r.u32()?;
    let n_info = (na & 0xffff) as usize;
    let n_allele = (na >> 16) as usize;
    let n_sample = (ns & 0xff_ffff) as usize;
    let n_fmt = (ns >> 24) as usize;
    let name = hdr
        .contigs
        .get(tid as usize)
        .and_then(|x| x.as_deref())
        .ok_or_else(|| fehler(Code::C002, format!("contig #{tid} not in the header")))?;
    out.extend_from_slice(name.as_bytes());
    out.push(b'\t');
    push_int(out, pos + 1);
    out.push(b'\t');
    let (n, ty) = r.size()?;
    let id = r.bytes(n * type_size(ty)?)?;
    let id = strip_nul(id);
    if id.is_empty() {
        out.push(b'.');
    } else {
        out.extend_from_slice(id);
    }
    out.push(b'\t');
    for a in 0..n_allele {
        let (n, ty) = r.size()?;
        let s = strip_nul(r.bytes(n * type_size(ty)?)?);
        if a == 1 {
            out.push(b'\t');
        } else if a > 1 {
            out.push(b',');
        }
        out.extend_from_slice(s);
    }
    if n_allele <= 1 {
        if n_allele == 0 {
            out.push(b'.');
        }
        out.extend_from_slice(b"\t.");
    }
    out.push(b'\t');
    if qual == FLOAT_MISSING {
        out.push(b'.');
    } else {
        fmt_g(out, f32::from_bits(qual));
    }
    out.push(b'\t');
    let (n, ty) = r.size()?;
    if n == 0 {
        out.push(b'.');
    } else {
        for i in 0..n {
            let x = r.int(ty)?;
            if i > 0 {
                out.push(b';');
            }
            let nm = hdr
                .dict
                .get(x as usize)
                .and_then(|x| x.as_deref())
                .ok_or_else(|| fehler(Code::C002, format!("FILTER #{x} not in the header")))?;
            out.extend_from_slice(nm.as_bytes());
        }
    }
    out.push(b'\t');
    if n_info == 0 {
        out.push(b'.');
    }
    for i in 0..n_info {
        let k = r.typed_int()?;
        let key = hdr
            .dict
            .get(k as usize)
            .and_then(|x| x.as_deref())
            .ok_or_else(|| fehler(Code::C002, format!("INFO #{k} not in the header")))?;
        if i > 0 {
            out.push(b';');
        }
        out.extend_from_slice(key.as_bytes());
        let (n, ty) = r.size()?;
        if n == 0 || ty == BT_NULL {
            continue;
        }
        let is_flag = hdr
            .info_by_idx
            .get(&(k as usize))
            .map(|d| d.ty == Type::Flag)
            .unwrap_or(false);
        if is_flag {
            r.bytes(n * type_size(ty)?)?;
            continue;
        }
        out.push(b'=');
        write_vec(&mut r, n, ty, out, b',')?;
    }
    if n_fmt > 0 && n_sample > 0 {
        let mut ir = Rd { b: indiv, p: 0 };
        // Felder einlesen: (key, n, ty, start)
        let mut fields = Vec::with_capacity(n_fmt);
        for _ in 0..n_fmt {
            let k = ir.typed_int()?;
            let (n, ty) = ir.size()?;
            let sz = n * type_size(ty)?;
            let start = ir.p;
            ir.bytes(sz * n_sample)?;
            let key = hdr
                .dict
                .get(k as usize)
                .and_then(|x| x.as_deref())
                .ok_or_else(|| fehler(Code::C002, format!("FORMAT #{k} not in the header")))?;
            fields.push((key, n, ty, start, sz));
        }
        out.push(b'\t');
        for (i, f) in fields.iter().enumerate() {
            if i > 0 {
                out.push(b':');
            }
            out.extend_from_slice(f.0.as_bytes());
        }
        for s in 0..n_sample {
            out.push(b'\t');
            for (i, &(key, n, ty, start, sz)) in fields.iter().enumerate() {
                if i > 0 {
                    out.push(b':');
                }
                let mut sr = Rd {
                    b: indiv,
                    p: start + s * sz,
                };
                if key == "GT" && ty == BT_INT8 && n == 2 {
                    // häufigster Fall: diploid, int8
                    let a = indiv[start + s * 2] as i8 as i32;
                    let b = indiv[start + s * 2 + 1] as i8 as i32;
                    if a >= 2 && b >= 2 && a < 22 && b < 22 && a & 1 == 0 {
                        out.push(b'0' + ((a >> 1) - 1) as u8);
                        out.push(if b & 1 == 1 { b'|' } else { b'/' });
                        out.push(b'0' + ((b >> 1) - 1) as u8);
                        continue;
                    }
                }
                if key == "GT" {
                    let mut first = true;
                    let mut any = false;
                    for _ in 0..n {
                        let x = sr.int(ty)?;
                        if x == I32_EOV {
                            break;
                        }
                        if x == I32_MISSING {
                            // ganz fehlender GT-Wert
                            if first {
                                out.push(b'.');
                                any = true;
                            }
                            break;
                        }
                        if !first {
                            out.push(if x & 1 == 1 { b'|' } else { b'/' });
                        }
                        let al = (x >> 1) - 1;
                        if al < 0 {
                            out.push(b'.');
                        } else {
                            push_int(out, al);
                        }
                        first = false;
                        any = true;
                    }
                    if !any {
                        out.push(b'.');
                    }
                } else {
                    write_vec(&mut sr, n, ty, out, b',')?;
                }
            }
        }
    }
    Ok(())
}

fn strip_nul(s: &[u8]) -> &[u8] {
    match memchr::memchr(0, s) {
        Some(p) => &s[..p],
        None => s,
    }
}

/// Schreibt einen Vektor (bis Ende-Marke); leer → ".".
fn write_vec(r: &mut Rd, n: usize, ty: u8, out: &mut Vec<u8>, sep: u8) -> io::Result<()> {
    let start_len = out.len();
    match ty {
        BT_CHAR => {
            let s = strip_nul(r.bytes(n)?);
            out.extend_from_slice(s);
        }
        BT_FLOAT => {
            let mut k = 0;
            let mut ended = false;
            for _ in 0..n {
                let x = r.u32()?;
                if ended {
                    continue;
                }
                if x == FLOAT_EOV {
                    ended = true;
                    continue;
                }
                if k > 0 {
                    out.push(sep);
                }
                if x == FLOAT_MISSING {
                    out.push(b'.');
                } else {
                    fmt_g(out, f32::from_bits(x));
                }
                k += 1;
            }
        }
        BT_INT8 | BT_INT16 | BT_INT32 => {
            let mut k = 0;
            let mut ended = false;
            for _ in 0..n {
                let x = r.int(ty)?;
                if ended {
                    continue;
                }
                if x == I32_EOV {
                    ended = true;
                    continue;
                }
                if k > 0 {
                    out.push(sep);
                }
                if x == I32_MISSING {
                    out.push(b'.');
                } else {
                    push_int(out, x);
                }
                k += 1;
            }
        }
        BT_NULL => {}
        _ => return Err(fehler(Code::C001, format!("unknown type {ty}"))),
    }
    if out.len() == start_len {
        out.push(b'.');
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn g_format_wie_printf() {
        let cases: [(f32, &str); 9] = [
            (0.333_333_34, "0.333333"),
            (1e-8, "1e-08"),
            (1000.0, "1000"),
            (30.5, "30.5"),
            (0.000_199_681, "0.000199681"),
            (123456.0, "123456"),
            (1234567.0, "1.23457e+06"),
            (-1.5, "-1.5"),
            (0.0001, "0.0001"),
        ];
        for (v, s) in cases {
            let mut o = Vec::new();
            fmt_g(&mut o, v);
            assert_eq!(std::str::from_utf8(&o).unwrap(), s, "{v}");
        }
    }
}

#[cfg(test)]
mod g_test {
    use super::*;

    fn beide(v: f32) {
        let mut a = Vec::new();
        let mut b = Vec::new();
        if g_schnell(&mut a, v as f64) {
            fmt_g_langsam(&mut b, v as f64);
            assert_eq!(
                String::from_utf8_lossy(&a),
                String::from_utf8_lossy(&b),
                "Wert {v:e} (Bits {:#x})",
                v.to_bits()
            );
        }
    }

    /// Schneller `%g`-Weg gleich dem allgemeinen: Zufallsbits, Dezimalwerte, Grenzen.
    #[test]
    fn g_schnell_wie_printf() {
        let n: u32 = std::env::var("GCIO_FUZZ_N")
            .ok()
            .and_then(|x| x.parse().ok())
            .unwrap_or(300_000);
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        for _ in 0..n {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            beide(f32::from_bits(x as u32));
            // Bereich 1e-5..1e7 dicht abdecken
            let e = (x >> 40) as i32 % 13 - 6;
            let m = (x >> 8) as u32 % 2_000_000;
            beide(m as f32 * 10f32.powi(e));
            beide(-(m as f32) * 10f32.powi(e));
        }
        for k in -6..8 {
            let p = 10f64.powi(k);
            for d in [-1i32, 0, 1] {
                let v = (p as f32).to_bits() as i64 + d as i64;
                beide(f32::from_bits(v as u32));
            }
            for w in [0.5f64, 9.999995, 9.999994, 9.999996, 1.000005, 0.999999] {
                beide((w * p) as f32);
            }
        }
    }

    /// GT-Schnellweg gleich dem allgemeinen: Zufallszeilen mit d|d und d/d, dazu Zeilen, die
    /// zurückfallen müssen (fehlendes Allel, haploid, zwei Ziffern, weitere FORMAT-Felder,
    /// falsche Probenzahl, Zeilenende mit \r).
    #[test]
    fn gt_schnell_wie_allgemein() {
        let n = 7;
        let mut h = String::from("##fileformat=VCFv4.2\n##contig=<ID=22>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        for i in 0..n {
            h.push_str(&format!("\tS{i}"));
        }
        let mut x: u64 = 0x2545_f491_4f6c_dd1d;
        let mut zufall = |m: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % m
        };
        let mut zeilen: Vec<String> = Vec::new();
        for z in 0..400 {
            let mut l = format!("22\t{}\t.\tA\tC,G\t.\tPASS\tAC=1\tGT", 100 + z);
            for _ in 0..n {
                let sep = if zufall(2) == 0 { '|' } else { '/' };
                l.push_str(&format!("\t{}{sep}{}", zufall(10), zufall(10)));
            }
            zeilen.push(l);
        }
        let base = zeilen[0].clone();
        for probe in ["./.", "1", "10|1", "0|.", "0||1"] {
            let mut p: Vec<&str> = base.split('\t').collect();
            p[9] = probe;
            zeilen.push(p.join("\t"));
        }
        zeilen.push(format!("{base}\r"));
        zeilen.push(base.rsplit_once('\t').unwrap().0.to_string());
        zeilen.push(format!("{base}\t0|0"));
        zeilen.push(base.replace("\tGT\t", "\tGT:DP\t"));
        let mut s = base.clone();
        s.truncate(s.len() - 2);
        zeilen.push(s);
        for l in &zeilen {
            let mut h1 = Header::parse(&h).unwrap();
            let mut h2 = Header::parse(&h).unwrap();
            let (mut a, mut b) = (Vec::new(), Vec::new());
            let ra = encode_mit(&mut h1, l.as_bytes(), &mut a, true);
            let rb = encode_mit(&mut h2, l.as_bytes(), &mut b, false);
            assert_eq!(ra.is_ok(), rb.is_ok(), "{l}");
            assert!(a == b, "{l}");
            assert_eq!(h1.to_bcf_text(), h2.to_bcf_text(), "{l}");
        }
    }
}
