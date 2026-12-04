//! Mehrallelische Stellen in zweiallelische Zeilen aufteilen wie `bcftools norm -m-`
//! (1.19, `split_multiallelic_to_biallelics`, Vorgabe `--multi-overlaps 0`).
//!
//! Arbeitet auf VCF-Text. Wo bcftools im BCF-Puffer an Ort und Stelle umschreibt, wird das
//! hier Feld für Feld nachgestellt, damit die Ausgabe auch in den Sonderfällen gleich bleibt
//! (z. B. fehlende Float-Werte bei Number=A/R, fehlende Proben bei Number=G-Zeichenketten).

use std::io;

use super::header::{Header, Number, Type};
use crate::fehler::{fehler, Code};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Tok<'a> {
    V(&'a [u8]),
    Miss,
    End,
}

fn gt_idx(a: usize, b: usize) -> usize {
    let (a, b) = if a > b { (b, a) } else { (a, b) };
    b * (b + 1) / 2 + a
}

fn falsch(
    was: &str,
    tag: &str,
    chrom: &[u8],
    pos: &[u8],
    erwartet: usize,
    gefunden: usize,
) -> io::Error {
    fehler(
        Code::V003,
        format!(
            "falsche Anzahl Werte in {was}/{tag} an {}:{}, erwartet {erwartet}, gefunden {gefunden}",
            String::from_utf8_lossy(chrom),
            String::from_utf8_lossy(pos)
        ),
    )
}

/// STR_MOVE_NTH: n-tes Feld (durch Komma getrennt) ab `start`, Suche endet an NUL oder `end`.
/// Liefert (Anfang, Ende) oder None, wenn es so viele Felder nicht gibt.
fn nth(s: &[u8], start: usize, end: usize, n: usize) -> Option<(usize, usize)> {
    let (mut ss, mut se, mut j) = (start, start, 0usize);
    while se < end && se < s.len() && s[se] != 0 {
        if s[se] == b',' {
            if j == n {
                break;
            }
            j += 1;
            ss = se + 1;
        }
        se += 1;
    }
    if j == n {
        Some((ss, se))
    } else {
        None
    }
}

/// Zeichenkette nach Number=A/R/G aufteilen (split_info_string). None = Feld weglassen.
fn split_str(s: &[u8], number: Number, ialt: usize) -> Option<Vec<u8>> {
    let end = s.len();
    let mut out = Vec::new();
    match number {
        Number::A => {
            let (a, b) = nth(s, 0, end, ialt)?;
            out.extend_from_slice(&s[a..b]);
        }
        Number::R => {
            let (a, b) = nth(s, 0, end, 0)?;
            out.extend_from_slice(&s[a..b]);
            out.push(b',');
            let (c, d) = nth(s, b + 1, end, ialt)?;
            out.extend_from_slice(&s[c.min(end)..d.min(end).max(c.min(end))]);
        }
        Number::G => {
            let i0a = gt_idx(0, ialt + 1);
            let iaa = gt_idx(ialt + 1, ialt + 1);
            let (a, b) = nth(s, 0, end, 0)?;
            out.extend_from_slice(&s[a..b]);
            out.push(b',');
            let (c, d) = nth(s, b + 1, end, i0a - 1)?;
            out.extend_from_slice(&s[c.min(end)..d.min(end).max(c.min(end))]);
            out.push(b',');
            let (e, f) = nth(s, d + 1, end, iaa - i0a - 1)?;
            out.extend_from_slice(&s[e.min(end)..f.min(end).max(e.min(end))]);
        }
        _ => out.extend_from_slice(s),
    }
    Some(out)
}

fn split_info(
    h: &Header,
    info: &[u8],
    ialt: usize,
    n_allele: usize,
    chrom: &[u8],
    pos: &[u8],
    out: &mut Vec<u8>,
) -> io::Result<()> {
    let start = out.len();
    if info != b"." {
        for e in info.split(|&c| c == b';') {
            if e.is_empty() {
                continue;
            }
            let (k, v) = match e.iter().position(|&c| c == b'=') {
                Some(p) => (&e[..p], Some(&e[p + 1..])),
                None => (e, None),
            };
            let tag = std::str::from_utf8(k).unwrap_or("");
            // Nicht deklarierte Felder legt htslib als Number=1, Type=String an.
            let (ty, number) = h
                .info
                .get(tag)
                .map(|d| (d.ty, d.number))
                .unwrap_or((Type::String, Number::Fixed(1)));
            let neu: Option<Vec<u8>> = match (ty, v) {
                (Type::Flag, _) | (_, None) => Some(Vec::new()),
                (Type::Integer | Type::Float, Some(v)) => {
                    let vals: Vec<&[u8]> = v.split(|&c| c == b',').collect();
                    let n = vals.len();
                    let pick: Vec<&[u8]> = match number {
                        Number::A => {
                            if n != n_allele - 1 {
                                return Err(falsch("INFO", tag, chrom, pos, n_allele - 1, n));
                            }
                            vec![vals[ialt]]
                        }
                        Number::R => {
                            if n != n_allele {
                                return Err(falsch("INFO", tag, chrom, pos, n_allele, n));
                            }
                            vec![vals[0], vals[ialt + 1]]
                        }
                        Number::G => {
                            let g = n_allele * (n_allele + 1) / 2;
                            if n != g {
                                return Err(falsch("INFO", tag, chrom, pos, g, n));
                            }
                            vec![
                                vals[0],
                                vals[gt_idx(0, ialt + 1)],
                                vals[gt_idx(ialt + 1, ialt + 1)],
                            ]
                        }
                        _ => vals,
                    };
                    Some(pick.join(&b","[..]))
                }
                (_, Some(v)) => split_str(v, number, ialt),
            };
            let Some(neu) = neu else { continue };
            if out.len() > start {
                out.push(b';');
            }
            out.extend_from_slice(k);
            if v.is_some() && ty != Type::Flag {
                out.push(b'=');
                out.extend_from_slice(&neu);
            }
        }
    }
    if out.len() == start {
        out.push(b'.');
    }
    Ok(())
}

fn tok(v: &[u8]) -> Tok<'_> {
    if v == b"." {
        Tok::Miss
    } else {
        Tok::V(v)
    }
}

/// split_format_numeric auf einem flachen Puffer (nsmpl × Breite), an Ort und Stelle wie bcftools.
/// Liefert die neue Breite je Probe.
#[allow(clippy::too_many_arguments)]
fn split_numeric(
    vals: &mut [Tok],
    nsmpl: usize,
    w: usize,
    number: Number,
    float: bool,
    ialt: usize,
    n_allele: usize,
    ctx: (&str, &[u8], &[u8]),
) -> io::Result<usize> {
    let nvals = vals.len();
    if nvals == nsmpl {
        return Ok(1);
    }
    let miss = |t: Tok| t == Tok::Miss;
    let end = |t: Tok| t == Tok::End;
    match number {
        Number::A => {
            if nvals != (n_allele - 1) * nsmpl {
                return Err(falsch(
                    "FORMAT",
                    ctx.0,
                    ctx.1,
                    ctx.2,
                    (n_allele - 1) * nsmpl,
                    nvals,
                ));
            }
            for i in 0..nsmpl {
                let (s, d) = (i * w, i);
                let t = vals[s + ialt];
                if miss(t) || end(t) {
                    // bcftools setzt bei Float den Quellwert statt des Ziels auf fehlend.
                    if float {
                        vals[s] = Tok::Miss;
                    } else {
                        vals[d] = Tok::Miss;
                    }
                } else {
                    vals[d] = t;
                }
            }
            Ok(1)
        }
        Number::R => {
            if nvals != n_allele * nsmpl {
                return Err(falsch(
                    "FORMAT",
                    ctx.0,
                    ctx.1,
                    ctx.2,
                    n_allele * nsmpl,
                    nvals,
                ));
            }
            for i in 0..nsmpl {
                let (s, d) = (i * w, i * 2);
                vals[d] = vals[s];
                let t = vals[s + ialt + 1];
                if end(t) {
                    if float {
                        vals[s + 1] = Tok::Miss;
                    } else {
                        vals[d + 1] = Tok::Miss;
                    }
                } else {
                    vals[d + 1] = t;
                }
            }
            Ok(2)
        }
        Number::G => {
            let g = n_allele * (n_allele + 1) / 2;
            if nvals != g * nsmpl && nvals != n_allele * nsmpl {
                return Err(falsch("FORMAT", ctx.0, ctx.1, ctx.2, g * nsmpl, nvals));
            }
            let all_haploid = w == n_allele;
            let dw = if all_haploid { 2 } else { 3 };
            for i in 0..nsmpl {
                let (s, d) = (i * w, i * dw);
                let haploid = all_haploid || vals[s..s + w].iter().any(|&t| end(t));
                let s0 = vals[s];
                if haploid {
                    let t = vals[s + ialt + 1];
                    vals[d] = s0;
                    vals[d + 1] = t;
                    if !all_haploid {
                        vals[d + 2] = Tok::End;
                    }
                } else {
                    let a = vals[s + gt_idx(0, ialt + 1)];
                    let b = vals[s + gt_idx(ialt + 1, ialt + 1)];
                    vals[d] = s0;
                    vals[d + 1] = a;
                    vals[d + 2] = b;
                }
            }
            Ok(dw)
        }
        _ => Ok(w),
    }
}

/// split_format_string auf dem Zeichenpuffer (nsmpl × blen, mit NUL aufgefüllt).
/// Liefert den neuen Puffer und die neue Breite, None = Feld weglassen.
fn split_fmt_str(
    buf: &mut Vec<u8>,
    nsmpl: usize,
    blen: usize,
    number: Number,
    ialt: usize,
    n_allele: usize,
    ctx: (&str, &[u8], &[u8]),
) -> io::Result<Option<usize>> {
    if !matches!(number, Number::A | Number::R | Number::G) {
        return Ok(Some(blen));
    }
    let mut maxlen = 0usize;
    let mut ptr = 0usize;
    let i0a = gt_idx(0, ialt + 1);
    let iaa = gt_idx(ialt + 1, ialt + 1);
    // Verschiebt das n-te Feld ab `src` nach `dst`; liefert neues src und Länge.
    fn mv(buf: &mut [u8], dst: usize, src: usize, end: usize, n: usize) -> Option<(usize, usize)> {
        let (a, b) = nth(buf, src, end, n)?;
        let a = a.min(end);
        let b = b.max(a);
        buf.copy_within(a..b, dst);
        Some((b, b - a))
    }
    for _ in 0..nsmpl {
        let end = ptr + blen;
        let len;
        match number {
            Number::A => match mv(buf, ptr, ptr, end, ialt) {
                Some((_, n)) => len = n,
                None => return Ok(None),
            },
            Number::R => {
                let Some((src, n)) = mv(buf, ptr, ptr, end, 0) else {
                    return Ok(None);
                };
                let mut l = n;
                buf[ptr + l] = b',';
                l += 1;
                match mv(buf, ptr + l, src + 1, end, ialt) {
                    Some((_, n)) => len = l + n,
                    None => return Ok(None),
                }
            }
            _ => {
                let mut nf = 1usize;
                let mut se = ptr;
                while se < end && buf[se] != 0 {
                    if buf[se] == b',' {
                        nf += 1;
                    }
                    se += 1;
                }
                if nf == 1 && se - ptr == 1 && buf[ptr] == b'.' {
                    // bcftools geht hier nicht zur nächsten Probe weiter (ptr bleibt).
                    continue;
                }
                if nf != n_allele * (n_allele + 1) / 2 && nf != n_allele {
                    return Err(falsch(
                        "FORMAT",
                        ctx.0,
                        ctx.1,
                        ctx.2,
                        n_allele * (n_allele + 1) / 2,
                        nf,
                    ));
                }
                let Some((src, n)) = mv(buf, ptr, ptr, end, 0) else {
                    return Ok(None);
                };
                let mut l = n;
                buf[ptr + l] = b',';
                l += 1;
                if nf == n_allele {
                    match mv(buf, ptr + l, src + 1, end, ialt) {
                        Some((_, n)) => l += n,
                        None => return Ok(None),
                    }
                } else {
                    let Some((src2, n2)) = mv(buf, ptr + l, src + 1, end, i0a - 1) else {
                        return Ok(None);
                    };
                    l += n2;
                    buf[ptr + l] = b',';
                    l += 1;
                    match mv(buf, ptr + l, src2 + 1, end, iaa - i0a - 1) {
                        Some((_, n)) => l += n,
                        None => return Ok(None),
                    }
                }
                len = l;
            }
        }
        maxlen = maxlen.max(len);
        ptr += blen;
    }
    if maxlen < blen {
        for i in 0..nsmpl {
            buf.copy_within(i * blen..i * blen + maxlen, i * maxlen);
        }
    }
    if buf.len() < nsmpl * maxlen {
        buf.resize(nsmpl * maxlen, 0);
    }
    Ok(Some(maxlen))
}

/// GT einer Probe für ALT `ialt` umschreiben (`--multi-overlaps 0`).
fn split_gt(g: &[u8], ialt: usize, out: &mut Vec<u8>) {
    let mut i = 0;
    while i < g.len() {
        let c = g[i];
        if c == b'/' || c == b'|' || c == b'.' {
            out.push(c);
            i += 1;
            continue;
        }
        let st = i;
        while i < g.len() && g[i].is_ascii_digit() {
            i += 1;
        }
        if st == i {
            out.push(c);
            i += 1;
            continue;
        }
        let a: usize = std::str::from_utf8(&g[st..i])
            .unwrap()
            .parse()
            .unwrap_or(usize::MAX);
        out.push(if a == ialt + 1 { b'1' } else { b'0' });
    }
}

/// Teilt eine VCF-Zeile mit mehr als einem ALT auf. Liefert false, wenn nichts zu teilen ist.
pub fn split_line(h: &Header, line: &[u8], out: &mut Vec<Vec<u8>>) -> io::Result<bool> {
    // Schnell: ALT (5. Spalte) ohne Komma heißt nichts zu teilen; erst dann alles zerlegen.
    {
        let mut it = line.splitn(6, |&c| c == b'\t');
        let alt = it.nth(4);
        let rest = it.next();
        if let (Some(alt), Some(rest)) = (alt, rest) {
            if (alt == b"." || memchr::memchr(b',', alt).is_none())
                && memchr::memchr_iter(b'\t', rest).take(2).count() >= 2
            {
                return Ok(false);
            }
        }
    }
    let f: Vec<&[u8]> = line.split(|&c| c == b'\t').collect();
    if f.len() < 8 {
        return Err(fehler(Code::V002, "zu wenige Spalten"));
    }
    if f[4] == b"." || !f[4].contains(&b',') {
        return Ok(false);
    }
    let alts: Vec<&[u8]> = f[4].split(|&c| c == b',').collect();
    let n_allele = alts.len() + 1;
    let (chrom, pos) = (f[0], f[1]);
    let nsmpl = f.len().saturating_sub(9);
    // FORMAT-Spalten: je Schlüssel die Werte aller Proben (fehlend = ".").
    let keys: Vec<&[u8]> = if f.len() > 9 {
        f[8].split(|&c| c == b':').collect()
    } else {
        Vec::new()
    };
    let samples: Vec<Vec<&[u8]>> = f
        .get(9..)
        .unwrap_or(&[])
        .iter()
        .map(|s| s.split(|&c| c == b':').collect())
        .collect();
    let feld = |s: usize, k: usize| -> &[u8] { samples[s].get(k).copied().unwrap_or(b".") };

    for (ialt, alt) in alts.iter().enumerate() {
        let mut l = Vec::with_capacity(line.len());
        for (i, x) in f[..4].iter().enumerate() {
            if i > 0 {
                l.push(b'\t');
            }
            l.extend_from_slice(x);
        }
        l.push(b'\t');
        l.extend_from_slice(alt);
        l.push(b'\t');
        l.extend_from_slice(f[5]);
        l.push(b'\t');
        l.extend_from_slice(f[6]);
        l.push(b'\t');
        split_info(h, f[7], ialt, n_allele, chrom, pos, &mut l)?;
        if nsmpl > 0 {
            // Je Schlüssel die neuen Probenwerte; None = Feld fällt weg.
            let mut cols: Vec<(&[u8], Vec<Vec<u8>>)> = Vec::with_capacity(keys.len());
            for (k, key) in keys.iter().enumerate() {
                let tag = std::str::from_utf8(key).unwrap_or("");
                let ctx = (tag, chrom, pos);
                if *key == b"GT" {
                    let v = (0..nsmpl)
                        .map(|s| {
                            let mut o = Vec::new();
                            split_gt(feld(s, k), ialt, &mut o);
                            o
                        })
                        .collect();
                    cols.push((key, v));
                    continue;
                }
                let (ty, number) = h
                    .format
                    .get(tag)
                    .map(|d| (d.ty, d.number))
                    .unwrap_or((Type::String, Number::Fixed(1)));
                match ty {
                    Type::Integer | Type::Float => {
                        let per: Vec<Vec<Tok>> = (0..nsmpl)
                            .map(|s| feld(s, k).split(|&c| c == b',').map(tok).collect())
                            .collect();
                        let w = per.iter().map(|v| v.len()).max().unwrap_or(1);
                        let mut flat = vec![Tok::End; nsmpl * w];
                        for (s, v) in per.iter().enumerate() {
                            flat[s * w..s * w + v.len()].copy_from_slice(v);
                        }
                        let dw = split_numeric(
                            &mut flat,
                            nsmpl,
                            w,
                            number,
                            ty == Type::Float,
                            ialt,
                            n_allele,
                            ctx,
                        )?;
                        let v = (0..nsmpl)
                            .map(|s| {
                                let mut o = Vec::new();
                                for (j, t) in flat[s * dw..s * dw + dw].iter().enumerate() {
                                    match t {
                                        Tok::End => break,
                                        _ if j > 0 => o.push(b','),
                                        _ => {}
                                    }
                                    match t {
                                        Tok::V(x) => o.extend_from_slice(x),
                                        Tok::Miss => o.push(b'.'),
                                        Tok::End => {}
                                    }
                                }
                                o
                            })
                            .collect();
                        cols.push((key, v));
                    }
                    _ => {
                        let blen = (0..nsmpl).map(|s| feld(s, k).len()).max().unwrap_or(0);
                        // Etwas Reserve: bcftools schreibt in Sonderfällen ein Komma hinter den Block.
                        let mut buf = vec![0u8; nsmpl * blen + 2 * nsmpl + 4];
                        for s in 0..nsmpl {
                            let x = feld(s, k);
                            buf[s * blen..s * blen + x.len()].copy_from_slice(x);
                        }
                        if blen == 0 {
                            continue;
                        }
                        let Some(nb) =
                            split_fmt_str(&mut buf, nsmpl, blen, number, ialt, n_allele, ctx)?
                        else {
                            continue;
                        };
                        if nb == 0 {
                            continue;
                        }
                        let v = (0..nsmpl)
                            .map(|s| {
                                let b = &buf[s * nb..s * nb + nb];
                                let e = b.iter().position(|&c| c == 0).unwrap_or(nb);
                                b[..e].to_vec()
                            })
                            .collect();
                        cols.push((key, v));
                    }
                }
            }
            l.push(b'\t');
            if cols.is_empty() {
                l.push(b'.');
            }
            for (i, (k, _)) in cols.iter().enumerate() {
                if i > 0 {
                    l.push(b':');
                }
                l.extend_from_slice(k);
            }
            for s in 0..nsmpl {
                l.push(b'\t');
                for (i, (_, v)) in cols.iter().enumerate() {
                    if i > 0 {
                        l.push(b':');
                    }
                    l.extend_from_slice(&v[s]);
                }
            }
        } else if f.len() > 8 {
            l.push(b'\t');
            l.extend_from_slice(f[8]);
        }
        out.push(l);
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kopf() -> Header {
        Header::parse(
            "##fileformat=VCFv4.2\n\
             ##INFO=<ID=AC,Number=A,Type=Integer,Description=\"\">\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"\">\n\
             ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"\">\n\
             ##INFO=<ID=XS,Number=R,Type=String,Description=\"\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">\n\
             ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"\">\n\
             ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"\">\n\
             ##contig=<ID=1>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n",
        )
        .unwrap()
    }

    #[test]
    fn teilt_info_und_format() {
        let h = kopf();
        // Erwartung aus bcftools 1.19 norm -m- (fehlendes AD wird zu ".,.").
        let l = b"1\t100\trs1\tA\tC,G\t50\tPASS\tAC=1,2;AF=0.25,0.5;DP=9;XS=r,c,g\tGT:AD:PL\t0/1:3,4,5:0,1,2,3,4,5\t1|2:.:.";
        let mut out = Vec::new();
        assert!(split_line(&h, l, &mut out).unwrap());
        assert_eq!(
            String::from_utf8(out[0].clone()).unwrap(),
            "1\t100\trs1\tA\tC\t50\tPASS\tAC=1;AF=0.25;DP=9;XS=r,c\tGT:AD:PL\t0/1:3,4:0,1,2\t1|0:.,.:."
        );
        assert_eq!(
            String::from_utf8(out[1].clone()).unwrap(),
            "1\t100\trs1\tA\tG\t50\tPASS\tAC=2;AF=0.5;DP=9;XS=r,g\tGT:AD:PL\t0/0:3,5:0,3,5\t0|1:.,.:."
        );
    }

    #[test]
    fn falsche_anzahl_ist_fehler() {
        let h = kopf();
        let l = b"1\t100\t.\tA\tC,G\t.\t.\tAC=1";
        let e = split_line(&h, l, &mut Vec::new()).unwrap_err();
        assert!(e.to_string().contains("GCIO-V003"));
    }
}
