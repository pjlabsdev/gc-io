//! Adaptiver arithmetischer Kodierer (CRAM 3.1, Methode 6), Dekodierung wie htscodecs.

use std::io;

use super::rans16::{pack_meta, unpack, var_u32};
use crate::fehler::{fehler, Code};

const PACK: u8 = 0x80;
const RLE: u8 = 0x40;
const CAT: u8 = 0x20;
const NOSZ: u8 = 0x10;
const STRIPE: u8 = 0x08;
const EXT: u8 = 0x04;

const MAX_FREQ: u32 = (1 << 16) - 17;
const STEP: u16 = 16;
const TOP: u32 = 1 << 24;
const MAX_RUN: usize = 4;

pub(crate) fn kaputt(was: &str) -> io::Error {
    fehler(Code::R001, format!("arith: {was}"))
}

/// Bereichsdekodierer (c_range_coder.h).
pub(crate) struct Rc<'a> {
    d: &'a [u8],
    p: usize,
    code: u32,
    range: u32,
}

impl<'a> Rc<'a> {
    pub(crate) fn new(d: &'a [u8]) -> Self {
        let mut r = Rc {
            d,
            p: 0,
            code: 0,
            range: 0xFFFF_FFFF,
        };
        if d.len() < 5 {
            r.p = d.len();
            return r;
        }
        for _ in 0..5 {
            r.code = (r.code << 8) | d[r.p] as u32;
            r.p += 1;
        }
        r
    }
    #[inline]
    fn get_freq(&mut self, tot: u32) -> u32 {
        if tot != 0 && self.range >= tot {
            self.range /= tot;
            self.code / self.range
        } else {
            0
        }
    }
    #[inline]
    fn decode(&mut self, cum: u32, f: u32) -> io::Result<()> {
        self.code = self.code.wrapping_sub(cum.wrapping_mul(self.range));
        self.range = self.range.wrapping_mul(f);
        while self.range < TOP {
            let Some(&b) = self.d.get(self.p) else {
                return Err(kaputt("data too short"));
            };
            self.p += 1;
            self.code = (self.code << 8).wrapping_add(b as u32);
            self.range <<= 8;
        }
        Ok(())
    }
}

/// Einfaches Häufigkeitsmodell (c_simple_model.h) mit N Symbolen.
/// Feld: [Wächter, F[0..N], F[N] (=0), Abschluss], je (Häufigkeit, Symbol).
#[derive(Clone)]
pub(crate) struct Model {
    tot: u32,
    f: Vec<(u16, u16)>,
}

impl Model {
    pub(crate) fn new(nsym: usize, max_sym: usize) -> Self {
        let mut f = vec![(0u16, 0u16); nsym + 3];
        let tot = init(&mut f, max_sym);
        Model { tot, f }
    }
    #[inline]
    pub(crate) fn decode(&mut self, rc: &mut Rc) -> io::Result<u16> {
        dec(&mut self.f, &mut self.tot, rc)
    }
}

/// Belegt ein Modellfeld (Länge NSYM+3) wie SIMPLE_MODEL_init; liefert TotFreq.
pub(crate) fn init(f: &mut [(u16, u16)], max_sym: usize) -> u32 {
    let n = f.len() - 3;
    f[0] = (MAX_FREQ as u16, 0);
    for i in 0..n {
        f[i + 1] = (u16::from(i < max_sym), i as u16);
    }
    f[n + 1] = (0, 0);
    f[n + 2] = (MAX_FREQ as u16, 0);
    max_sym as u32
}

fn normalize(f: &mut [(u16, u16)], tot: &mut u32) {
    *tot = 0;
    for s in f[1..].iter_mut() {
        if s.0 == 0 {
            break;
        }
        s.0 -= s.0 >> 1;
        *tot += s.0 as u32;
    }
}

/// SIMPLE_MODEL_decodeSymbol auf einem Modellfeld.
#[inline]
pub(crate) fn dec(f: &mut [(u16, u16)], tot: &mut u32, rc: &mut Rc) -> io::Result<u16> {
    let freq = rc.get_freq(*tot);
    if freq > MAX_FREQ {
        return Ok(0);
    }
    let n = f.len() - 3;
    let mut i = 1;
    let mut acc = 0u32;
    loop {
        acc += f[i].0 as u32;
        if acc > freq || i == n + 2 {
            break;
        }
        i += 1;
    }
    if i - 1 > n {
        return Ok(0);
    }
    acc -= f[i].0 as u32;
    rc.decode(acc, f[i].0 as u32)?;
    f[i].0 += STEP;
    *tot += STEP as u32;
    if *tot > MAX_FREQ {
        normalize(f, tot);
    }
    if f[i].0 > f[i - 1].0 {
        f.swap(i, i - 1);
        return Ok(f[i - 1].1);
    }
    Ok(f[i].1)
}

fn o0(d: &[u8], out_sz: usize) -> io::Result<Vec<u8>> {
    let m = if d[0] == 0 { 256 } else { d[0] as usize };
    let mut model = Model::new(256, m);
    let mut rc = Rc::new(&d[1..]);
    let mut out = Vec::with_capacity(out_sz);
    for _ in 0..out_sz {
        out.push(model.decode(&mut rc)? as u8);
    }
    Ok(out)
}

fn o1(d: &[u8], out_sz: usize) -> io::Result<Vec<u8>> {
    let m = if d[0] == 0 { 256 } else { d[0] as usize };
    let mut models = vec![Model::new(256, m); 256];
    let mut rc = Rc::new(&d[1..]);
    let mut out = Vec::with_capacity(out_sz);
    let mut last = 0usize;
    for _ in 0..out_sz {
        let c = models[last].decode(&mut rc)? as u8;
        out.push(c);
        last = c as usize;
    }
    Ok(out)
}

fn rle(d: &[u8], out_sz: usize, order1: bool) -> io::Result<Vec<u8>> {
    const NSYM: usize = 258;
    let m = if d[0] == 0 { 256 } else { d[0] as usize };
    let mut models = vec![Model::new(256, m); if order1 { 256 } else { 1 }];
    let mut runs = vec![Model::new(NSYM, MAX_RUN); NSYM];
    let mut rc = Rc::new(&d[1..]);
    let mut out = vec![0u8; out_sz];
    let mut last = 0u8;
    let mut i = 0usize;
    while i < out_sz {
        let ctx = if order1 { last as usize } else { 0 };
        let c = models[ctx].decode(&mut rc)? as u8;
        out[i] = c;
        last = c;
        let mut run = 0usize;
        let mut rctx = c as usize;
        loop {
            let r = runs[rctx].decode(&mut rc)? as usize;
            if rctx == last as usize {
                rctx = 256;
            } else {
                rctx += usize::from(rctx < NSYM - 1);
            }
            run += r;
            if !(r == MAX_RUN - 1 && run < out_sz) {
                break;
            }
        }
        while run > 0 && i + 1 < out_sz {
            run -= 1;
            i += 1;
            out[i] = last;
        }
        i += 1;
    }
    Ok(out)
}

/// Wie arith_uncompress_to; `known` ist die vorgegebene Ausgabelänge (Puffergröße).
pub fn uncompress(d: &[u8], known: Option<usize>) -> io::Result<Vec<u8>> {
    let first = *d.first().ok_or_else(|| kaputt("empty"))?;
    if first & STRIPE != 0 {
        let mut p = 1usize;
        let ulen = var_u32(d, &mut p) as usize;
        if p >= d.len() {
            return Err(kaputt("STRIPE header too short"));
        }
        let n = d[p] as usize;
        p += 1;
        if n == 0 {
            return Err(kaputt("STRIPE without streams"));
        }
        match known {
            None if ulen >= i32::MAX as usize => return Err(kaputt("output too large")),
            Some(k) if k != ulen => return Err(kaputt("STRIPE length does not fit")),
            _ => {}
        }
        let mut clen = Vec::with_capacity(n);
        let mut tot = 0usize;
        for _ in 0..n {
            let c = var_u32(d, &mut p) as usize;
            tot += c;
            if p > d.len() || c > d.len() || c < 1 {
                return Err(kaputt("STRIPE length invalid"));
            }
            clen.push(c);
        }
        if p + tot > d.len() {
            return Err(kaputt("STRIPE streams truncated"));
        }
        let end = p + tot;
        let mut parts = Vec::with_capacity(n);
        for (i, &c) in clen.iter().enumerate() {
            let ul = ulen / n + usize::from(ulen % n > i);
            let v = uncompress(&d[p..end], Some(ul))?;
            if v.len() != ul {
                return Err(kaputt("STRIPE length does not fit"));
            }
            parts.push(v);
            p += c;
        }
        let mut out = vec![0u8; ulen];
        for (i, o) in out.iter_mut().enumerate() {
            *o = parts[i % n][i / n];
        }
        return Ok(out);
    }
    let order = first & 3;
    let mut p = 1usize;
    let osz = if first & NOSZ != 0 {
        known.ok_or_else(|| kaputt("length missing"))?
    } else {
        var_u32(d, &mut p) as usize
    };
    if osz >= i32::MAX as usize {
        return Err(kaputt("output too large"));
    }
    if let Some(k) = known {
        if k < osz {
            return Err(kaputt("output larger than buffer"));
        }
    }
    let mut tmp1_size = osz;
    let (mut map, mut nsym) = ([0u8; 16], 1u32);
    if first & PACK != 0 {
        (map, nsym) = pack_meta(d, &mut p)?;
        let s = var_u32(d, &mut p) as usize;
        if s > tmp1_size {
            return Err(kaputt("PACK length too large"));
        }
        tmp1_size = s;
    }
    let rest = &d[p.min(d.len())..];
    let tmp1 = if rest.is_empty() {
        Vec::new()
    } else if first & CAT != 0 {
        if tmp1_size > rest.len() || tmp1_size > osz {
            return Err(kaputt("CAT too short"));
        }
        rest[..tmp1_size].to_vec()
    } else if first & EXT != 0 {
        let mut v = Vec::new();
        let mut r = bzip2_rs::DecoderReader::new(rest);
        io::Read::read_to_end(&mut r, &mut v).map_err(|_| kaputt("bzip2 damaged"))?;
        if v.len() > tmp1_size {
            return Err(kaputt("bzip2 too long"));
        }
        v
    } else if first & RLE != 0 {
        rle(rest, tmp1_size, order == 1)?
    } else if order == 1 {
        o1(rest, tmp1_size)?
    } else {
        o0(rest, tmp1_size)?
    };
    if first & PACK != 0 {
        let ul = if nsym == 1 { tmp1.len() } else { osz };
        return unpack(&tmp1, ul, nsym, &map);
    }
    Ok(tmp1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn modell_startet_gleichverteilt() {
        let m = Model::new(256, 4);
        assert_eq!(m.tot, 4);
        assert_eq!(m.f.len(), 259);
    }
}
