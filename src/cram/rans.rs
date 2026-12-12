//! rANS 4x8 (CRAM 3.0, Methode 4): Ordnung 0 und 1, vier verschränkte Zustände.

use std::io;

use crate::fehler::{fehler, Code};

const TF_SHIFT: u32 = 12;
const TOTFREQ: u32 = 1 << TF_SHIFT;
const MASK: u32 = TOTFREQ - 1;
const L: u32 = 1 << 23;

fn kaputt(was: &str) -> io::Error {
    fehler(Code::R001, format!("rANS4x8: {was}"))
}

struct Inp<'a> {
    d: &'a [u8],
    p: usize,
}

impl Inp<'_> {
    #[inline]
    fn byte(&mut self) -> io::Result<u8> {
        let b = *self.d.get(self.p).ok_or_else(|| kaputt("data too short"))?;
        self.p += 1;
        Ok(b)
    }
    #[inline]
    fn peek(&self) -> io::Result<u8> {
        self.d
            .get(self.p)
            .copied()
            .ok_or_else(|| kaputt("data too short"))
    }
    fn u32le(&mut self) -> io::Result<u32> {
        let mut v = 0u32;
        for i in 0..4 {
            v |= (self.byte()? as u32) << (8 * i);
        }
        Ok(v)
    }
    #[inline]
    fn renorm(&mut self, x: &mut u32) {
        while *x < L && self.p < self.d.len() {
            *x = (*x << 8) | self.d[self.p] as u32;
            self.p += 1;
        }
    }
    fn freq(&mut self) -> io::Result<u32> {
        let f = self.byte()? as u32;
        Ok(if f >= 128 {
            ((f & 127) << 8) | self.byte()? as u32
        } else {
            f
        })
    }
}

/// Liest eine Häufigkeitstabelle (Symbole mit Lauflängen-Kürzel) und ruft `f(sym, freq)`.
fn read_table(
    inp: &mut Inp,
    mut f: impl FnMut(u8, u32) -> io::Result<()>,
    null_ist_voll: bool,
) -> io::Result<()> {
    let mut rle = 0u32;
    let mut j = inp.byte()? as u32;
    loop {
        let mut fr = inp.freq()?;
        if null_ist_voll && fr == 0 {
            fr = TOTFREQ;
        }
        f(j as u8, fr)?;
        if rle == 0 && j + 1 == inp.peek()? as u32 {
            j = inp.byte()? as u32;
            rle = inp.byte()? as u32;
        } else if rle > 0 {
            rle -= 1;
            j += 1;
            if j > 255 {
                return Err(kaputt("symbol above 255"));
            }
        } else {
            j = inp.byte()? as u32;
        }
        if j == 0 {
            return Ok(());
        }
    }
}

pub fn uncompress(d: &[u8]) -> io::Result<Vec<u8>> {
    if d.len() < 9 {
        return Err(kaputt("header too short"));
    }
    let order = d[0];
    let in_sz = u32::from_le_bytes(d[1..5].try_into().unwrap()) as usize;
    let out_sz = u32::from_le_bytes(d[5..9].try_into().unwrap()) as usize;
    if in_sz != d.len() - 9 {
        return Err(kaputt("length does not fit"));
    }
    if out_sz >= i32::MAX as usize {
        return Err(kaputt("output too large"));
    }
    match order {
        0 => o0(&d[9..], out_sz),
        1 => o1(&d[9..], out_sz),
        _ => Err(kaputt("unknown order")),
    }
}

fn o0(d: &[u8], out_sz: usize) -> io::Result<Vec<u8>> {
    let mut inp = Inp { d, p: 0 };
    let mut sym = vec![0u8; TOTFREQ as usize + 1];
    let mut start = [0u32; 256];
    let mut freq = [0u32; 256];
    let mut x = 0u32;
    read_table(
        &mut inp,
        |j, f| {
            if x + f > TOTFREQ {
                return Err(kaputt("frequencies above 4096"));
            }
            sym[x as usize..(x + f) as usize].fill(j);
            start[j as usize] = x;
            freq[j as usize] = f;
            x += f;
            Ok(())
        },
        false,
    )?;
    if x < TOTFREQ - 1 {
        return Err(kaputt("frequencies below 4095"));
    }
    if x != TOTFREQ {
        sym[x as usize] = sym[x as usize - 1];
    }
    let mut r = [0u32; 4];
    for s in r.iter_mut() {
        *s = inp.u32le()?;
        if *s < L {
            return Err(kaputt("start state too small"));
        }
    }
    let mut out = vec![0u8; out_sz];
    let end4 = out_sz & !3;
    let mut i = 0;
    while i < end4 {
        for k in 0..4 {
            let m = r[k] & MASK;
            let c = sym[m as usize];
            let (s0, f0) = (start[c as usize], freq[c as usize]);
            r[k] = f0
                .wrapping_mul(r[k] >> TF_SHIFT)
                .wrapping_add(m.wrapping_sub(s0));
            inp.renorm(&mut r[k]);
            out[i + k] = c;
        }
        i += 4;
    }
    for k in 0..(out_sz & 3) {
        out[end4 + k] = sym[(r[k] & MASK) as usize];
    }
    Ok(out)
}

/// Eintrag je Slot: Symbol (8 Bit), Häufigkeit−1 (12 Bit), Slot−Start (12 Bit).
#[inline(always)]
fn pack(sym: u8, f: u32, bias: u32) -> u32 {
    sym as u32 | ((f - 1) << 8) | (bias << 20)
}

fn o1(d: &[u8], out_sz: usize) -> io::Result<Vec<u8>> {
    let mut inp = Inp { d, p: 0 };
    // Kontexte werden dicht nummeriert (wie htslib), um Speicher klein zu halten.
    let mut map = [u8::MAX; 256];
    let mut tabs: Vec<[u32; TOTFREQ as usize]> = Vec::new();
    let mut rle_i = 0u32;
    let mut i = inp.byte()? as u32;
    loop {
        if map[i as usize] == u8::MAX {
            map[i as usize] = tabs.len() as u8;
            tabs.push([0u32; TOTFREQ as usize]);
        }
        let m = map[i as usize] as usize;
        let mut x = 0u32;
        {
            let tab = &mut tabs[m];
            read_table(
                &mut inp,
                |j, f| {
                    if x + f > TOTFREQ {
                        return Err(kaputt("frequencies above 4096"));
                    }
                    for (b, t) in tab[x as usize..(x + f) as usize].iter_mut().enumerate() {
                        *t = pack(j, f, b as u32);
                    }
                    x += f;
                    Ok(())
                },
                true,
            )?;
            if x < TOTFREQ - 1 {
                return Err(kaputt("frequencies below 4095"));
            }
            if x < TOTFREQ {
                // Wie htslib: letzter Slot gehört zum Vorgänger-Symbol.
                let e = tab[x as usize - 1];
                tab[x as usize] = (e & 0xfffff) | (((e >> 20) + 1) << 20);
            }
        }
        if rle_i == 0 && i + 1 == inp.peek()? as u32 {
            i = inp.byte()? as u32;
            rle_i = inp.byte()? as u32;
        } else if rle_i > 0 {
            rle_i -= 1;
            i += 1;
            if i > 255 {
                return Err(kaputt("context above 255"));
            }
        } else {
            i = inp.byte()? as u32;
        }
        if i == 0 {
            break;
        }
    }
    // Kontexte ohne Tabelle: leere Tabelle (Symbol 0, Häufigkeit 1), nur bei kaputten Daten erreicht.
    if map.contains(&u8::MAX) {
        let leer = tabs.len() as u8;
        tabs.push([pack(0, 1, 0); TOTFREQ as usize]);
        for v in map.iter_mut().filter(|v| **v == u8::MAX) {
            *v = leer;
        }
    }
    let mut r = [0u32; 4];
    for s in r.iter_mut() {
        *s = inp.u32le()?;
        if *s < L {
            return Err(kaputt("start state too small"));
        }
    }
    let mut out = vec![0u8; out_sz];
    let q = out_sz >> 2;
    let mut last = [map[0] as usize; 4];
    let d = inp.d;
    let mut p = inp.p;
    #[inline(always)]
    fn step(r: &mut u32, last: &mut usize, tabs: &[[u32; 4096]], map: &[u8; 256]) -> u8 {
        let m = *r & MASK;
        let e = tabs[*last][m as usize];
        let c = e as u8;
        *r = (((e >> 8) & 0xfff) + 1)
            .wrapping_mul(*r >> TF_SHIFT)
            .wrapping_add(e >> 20);
        *last = map[c as usize] as usize;
        c
    }
    let (o0, rest) = out.split_at_mut(q);
    let (o1, rest) = rest.split_at_mut(q);
    let (o2, rest) = rest.split_at_mut(q);
    let (o3, o4) = rest.split_at_mut(q);
    for n in 0..q {
        o0[n] = step(&mut r[0], &mut last[0], &tabs, &map);
        o1[n] = step(&mut r[1], &mut last[1], &tabs, &map);
        o2[n] = step(&mut r[2], &mut last[2], &tabs, &map);
        o3[n] = step(&mut r[3], &mut last[3], &tabs, &map);
        if p + 8 <= d.len() {
            for x in r.iter_mut() {
                if *x < L {
                    *x = (*x << 8) | d[p] as u32;
                    p += 1;
                    if *x < L {
                        *x = (*x << 8) | d[p] as u32;
                        p += 1;
                    }
                }
            }
        } else {
            for x in r.iter_mut() {
                while *x < L && p < d.len() {
                    *x = (*x << 8) | d[p] as u32;
                    p += 1;
                }
            }
        }
    }
    for o in o4.iter_mut() {
        *o = step(&mut r[3], &mut last[3], &tabs, &map);
        while r[3] < L && p < d.len() {
            r[3] = (r[3] << 8) | d[p] as u32;
            p += 1;
        }
    }
    Ok(out)
}
