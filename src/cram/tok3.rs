//! Namens-Tokenisierer tok3 (CRAM 3.1, Methode 8), Dekodierung wie htscodecs 1.6.

use std::io;

use super::rans16::var_u32;
use crate::fehler::{fehler, Code};

const MAX_TOKENS: usize = 128;
const MAX_TBLOCKS: usize = MAX_TOKENS << 4;

const N_ALPHA: u8 = 1;
const N_CHAR: u8 = 2;
const N_DIGITS0: u8 = 3;
const N_DZLEN: u8 = 4;
const N_DUP: u8 = 5;
const N_DIGITS: u8 = 7;
const N_DDELTA: u8 = 8;
const N_DDELTA0: u8 = 9;
const N_MATCH: u8 = 10;
const N_NOP: u8 = 11;
const N_END: u8 = 12;

fn kaputt(was: &str) -> io::Error {
    fehler(Code::R001, format!("tok3: {was}"))
}

#[derive(Default, Clone)]
struct Desc {
    buf: Option<Vec<u8>>,
    l: usize,
}

impl Desc {
    fn a(&self) -> usize {
        self.buf.as_ref().map_or(0, |b| b.len())
    }
}

#[derive(Clone, Copy, Default)]
struct Tok {
    typ: u8,
    int: u32,
    str_: u32,
}

#[derive(Default, Clone, Copy)]
struct Last {
    name: usize,
    ntok: usize,
    /// Beginn der Token dieses Namens in `Ctx::toks`.
    off: usize,
}

struct Ctx {
    desc: Vec<Desc>,
    max_tok: usize,
    lc: Vec<Last>,
    toks: Vec<Tok>,
    counter: usize,
    max_names: usize,
}

impl Ctx {
    fn typ(&mut self, ntok: usize) -> i32 {
        let d = &mut self.desc[ntok << 4];
        if d.l >= d.a() {
            return -1;
        }
        let v = d.buf.as_ref().unwrap()[d.l];
        d.l += 1;
        v as i32
    }
    fn int(&mut self, ntok: usize, t: u8) -> Option<u32> {
        let d = &mut self.desc[(ntok << 4) | t as usize];
        if d.l + 4 > d.a() {
            return None;
        }
        let b = &d.buf.as_ref().unwrap()[d.l..d.l + 4];
        d.l += 4;
        Some(u32::from_le_bytes(b.try_into().unwrap()))
    }
    fn int1(&mut self, ntok: usize, t: u8) -> Option<u32> {
        let d = &mut self.desc[(ntok << 4) | t as usize];
        if d.l >= d.a() {
            return None;
        }
        let v = d.buf.as_ref().unwrap()[d.l];
        d.l += 1;
        Some(v as u32)
    }
}

fn fixed(out: &mut Vec<u8>, mut i: u32, l: u32) {
    // Wie append_uint32_fixed: höchstens neun Stellen.
    const P: [u32; 9] = [
        1, 10, 100, 1000, 10000, 100000, 1000000, 10000000, 100000000,
    ];
    if l == 0 {
        return;
    }
    let l = l as usize;
    for k in (1..l).rev() {
        out.push((i / P[k]) as u8 + b'0');
        i %= P[k];
    }
    out.push((i as u8).wrapping_add(b'0'));
}

fn var(out: &mut Vec<u8>, i: u32) {
    if i == 0 {
        // append_uint32_var schreibt für 0 nichts.
        return;
    }
    let mut b = itoa_buf(i);
    out.append(&mut b);
}

fn itoa_buf(mut i: u32) -> Vec<u8> {
    let mut t = [0u8; 10];
    let mut n = 0;
    while i > 0 {
        t[n] = (i % 10) as u8 + b'0';
        i /= 10;
        n += 1;
    }
    t[..n].reverse();
    t[..n].to_vec()
}

/// Liefert -1 (Fehler), 0 (Ende) oder die geschriebene Länge inkl. NUL.
fn decode_name(c: &mut Ctx, out: &mut Vec<u8>, name_len: usize) -> i64 {
    let t0 = c.typ(0);
    let cnum = c.counter;
    c.counter += 1;
    if cnum >= c.max_names {
        return -1;
    }
    if t0 < 0 || t0 as usize >= c.max_tok * 16 {
        return 0;
    }
    let dist = match c.int(0, t0 as u8) {
        Some(d) if d as usize <= cnum => d as usize,
        _ => return -1,
    };
    let pnum = cnum - dist;
    let start = out.len();

    if t0 as u8 == N_DUP {
        if pnum == cnum {
            return -1;
        }
        let ps = c.lc[pnum].name;
        let pe = ps
            + out[ps..]
                .iter()
                .position(|&b| b == 0)
                .unwrap_or(out.len() - ps);
        if pe - ps + 1 >= name_len {
            return -1;
        }
        out.extend_from_within(ps..pe);
        out.push(0);
        let Last { ntok, off, .. } = c.lc[pnum];
        c.lc[cnum] = Last {
            name: start,
            ntok,
            off,
        };
        return (pe - ps + 1) as i64;
    }

    let mut last = [Tok::default(); MAX_TOKENS];
    let mut ntok = 1;
    let mut len = 0usize;
    macro_rules! pl {
        () => {
            &c.lc[pnum]
        };
    }
    while ntok < MAX_TOKENS && ntok < c.max_tok {
        let tok = c.typ(ntok);
        c.lc[cnum].ntok = 0;
        // Ab hier gilt pnum's ntok; bei pnum == cnum ist er jetzt 0.
        match tok {
            t if t == N_CHAR as i32 => {
                if len + 1 >= name_len {
                    return -1;
                }
                let Some(v) = c.int1(ntok, N_CHAR) else {
                    return -1;
                };
                out.push(v as u8);
                len += 1;
                last[ntok] = Tok {
                    typ: N_CHAR,
                    int: v,
                    str_: 0,
                };
            }
            t if t == N_ALPHA as i32 => {
                let max = name_len - len;
                let d = &mut c.desc[(ntok << 4) | N_ALPHA as usize];
                if d.l >= d.a() {
                    return -1;
                }
                let buf = d.buf.as_ref().unwrap();
                let mut n = 0usize;
                loop {
                    let ch = buf[d.l];
                    d.l += 1;
                    out.push(ch);
                    n += 1;
                    if !(ch != 0 && n < max && d.l < buf.len()) {
                        break;
                    }
                }
                let l2 = n - 1;
                // Nur l2 Bytes zählen; der Rest wird überschrieben.
                out.truncate(start + len + l2);
                last[ntok] = Tok {
                    typ: N_ALPHA,
                    int: l2 as u32,
                    str_: len as u32,
                };
                len += l2;
            }
            t if t == N_DIGITS0 as i32 => {
                let Some(vl) = c.int1(ntok, N_DZLEN) else {
                    return -1;
                };
                let Some(v) = c.int(ntok, N_DIGITS0) else {
                    return -1;
                };
                // htslib schreibt bei mehr als 9 Stellen Unbestimmtes; hier Fehler.
                if len + 20 + vl as usize >= name_len || vl > 9 {
                    return -1;
                }
                fixed(out, v, vl);
                len += vl as usize;
                last[ntok] = Tok {
                    typ: N_DIGITS0,
                    int: v,
                    str_: vl,
                };
            }
            t if t == N_DDELTA0 as i32 => {
                if ntok >= pl!().ntok {
                    return -1;
                }
                let Some(d) = c.int1(ntok, N_DDELTA0) else {
                    return -1;
                };
                let p = c.toks[pl!().off + ntok];
                let v = d.wrapping_add(p.int);
                if len + p.str_ as usize + 1 >= name_len {
                    return -1;
                }
                fixed(out, v, p.str_);
                len += p.str_ as usize;
                last[ntok] = Tok {
                    typ: N_DIGITS0,
                    int: v,
                    str_: p.str_,
                };
            }
            t if t == N_DIGITS as i32 => {
                let Some(v) = c.int(ntok, N_DIGITS) else {
                    return -1;
                };
                if len + 20 >= name_len {
                    return -1;
                }
                let b = out.len();
                var(out, v);
                len += out.len() - b;
                last[ntok] = Tok {
                    typ: N_DIGITS,
                    int: v,
                    str_: 0,
                };
            }
            t if t == N_DDELTA as i32 => {
                if ntok >= pl!().ntok {
                    return -1;
                }
                let Some(d) = c.int1(ntok, N_DDELTA) else {
                    return -1;
                };
                let v = d.wrapping_add(c.toks[pl!().off + ntok].int);
                if len + 20 >= name_len {
                    return -1;
                }
                let b = out.len();
                var(out, v);
                len += out.len() - b;
                last[ntok] = Tok {
                    typ: N_DIGITS,
                    int: v,
                    str_: 0,
                };
            }
            t if t == N_NOP as i32 => {
                last[ntok].typ = N_NOP;
            }
            t if t == N_MATCH as i32 => {
                if ntok >= pl!().ntok {
                    return -1;
                }
                let p = c.toks[pl!().off + ntok];
                match p.typ {
                    N_CHAR => {
                        if len + 1 >= name_len {
                            return -1;
                        }
                        out.push(p.int as u8);
                        len += 1;
                        last[ntok] = Tok {
                            typ: N_CHAR,
                            int: p.int,
                            str_: 0,
                        };
                    }
                    N_ALPHA => {
                        if (p.int as i32) < 0 || len + p.int as usize >= name_len {
                            return -1;
                        }
                        let s = pl!().name + p.str_ as usize;
                        out.extend_from_within(s..s + p.int as usize);
                        last[ntok] = Tok {
                            typ: N_ALPHA,
                            int: p.int,
                            str_: len as u32,
                        };
                        len += p.int as usize;
                    }
                    N_DIGITS => {
                        if len + 20 >= name_len {
                            return -1;
                        }
                        let b = out.len();
                        var(out, p.int);
                        len += out.len() - b;
                        last[ntok] = Tok {
                            typ: N_DIGITS,
                            int: p.int,
                            str_: 0,
                        };
                    }
                    N_DIGITS0 => {
                        if len + p.str_ as usize >= name_len {
                            return -1;
                        }
                        fixed(out, p.int, p.str_);
                        len += p.str_ as usize;
                        last[ntok] = p;
                    }
                    _ => return -1,
                }
            }
            _ => {
                // N_END oder ein weggelassenes Ende.
                if len + 1 >= name_len {
                    return -1;
                }
                out.push(0);
                len += 1;
                last[ntok].typ = N_END;
                let off = c.toks.len();
                c.toks.extend_from_slice(&last[..=ntok]);
                c.lc[cnum] = Last {
                    name: start,
                    ntok,
                    off,
                };
                return len as i64;
            }
        }
        ntok += 1;
    }
    -1
}

/// Ein Strom: var_u32 clen, danach rANSNx16 oder arith. Liefert verbrauchte Bytes.
fn strom(use_arith: bool, d: &[u8], ulen: usize) -> io::Result<(usize, Vec<u8>)> {
    let mut p = 0;
    let clen = var_u32(d, &mut p) as usize;
    let v = if use_arith {
        super::arith::uncompress(&d[p..], Some(ulen))?
    } else {
        super::rans16::uncompress(&d[p..], Some(ulen))?
    };
    Ok((clen + p, v))
}

fn ulen_von(d: &[u8]) -> usize {
    let mut p = 0;
    var_u32(d, &mut p);
    p += 1;
    var_u32(d, &mut p) as usize
}

pub fn uncompress(d: &[u8]) -> io::Result<Vec<u8>> {
    if d.len() < 9 {
        return Err(kaputt("header too short"));
    }
    let ulen = u32::from_le_bytes(d[0..4].try_into().unwrap()) as usize;
    if ulen >= i32::MAX as usize - 1024 {
        return Err(kaputt("length invalid"));
    }
    let nreads = u32::from_le_bytes(d[4..8].try_into().unwrap()) as i32;
    if nreads <= 0 || nreads > 10_000_000 {
        return Err(kaputt("number of names invalid"));
    }
    let nreads = nreads as usize;
    let use_arith = d[8] != 0;
    let mut c = Ctx {
        desc: vec![Desc::default(); MAX_TBLOCKS],
        max_tok: 0,
        lc: vec![Last::default(); nreads + 1],
        toks: Vec::new(),
        counter: 0,
        max_names: nreads + 1,
    };
    let mut o = 9;
    let mut tnum: i64 = -1;
    let typ_strom = |t: u8| {
        let mut b = vec![N_MATCH; nreads];
        b[0] = t;
        b
    };
    while o < d.len() {
        let ttype = d[o];
        o += 1;
        if ttype & 128 != 0 {
            tnum += 1;
            if tnum as usize >= MAX_TOKENS {
                return Err(kaputt("too many tokens"));
            }
            c.max_tok = tnum as usize + 1;
            for k in 0..16 {
                c.desc[((tnum as usize) << 4) + k] = Desc::default();
            }
        }
        if ttype & 15 != 0 && ttype & 128 != 0 {
            c.desc[(tnum as usize) << 4] = Desc {
                buf: Some(typ_strom(ttype & 15)),
                l: 0,
            };
        }
        if tnum < 0 {
            return Err(kaputt("stream before first token"));
        }
        let i = ((tnum as usize) << 4) | (ttype & 15) as usize;
        if ttype & 64 != 0 {
            if o + 2 > d.len() {
                return Err(kaputt("copy truncated"));
            }
            let j = ((d[o] as usize) << 4) + d[o + 1] as usize;
            o += 2;
            if j >= i {
                return Err(kaputt("forward copy"));
            }
            let Some(b) = c.desc[j].buf.clone() else {
                return Err(kaputt("copy of a missing stream"));
            };
            c.desc[i] = Desc { buf: Some(b), l: 0 };
            continue;
        }
        let ul = ulen_von(&d[o..]);
        if ul >= i32::MAX as usize {
            return Err(kaputt("stream length invalid"));
        }
        let (n, v) = strom(use_arith, &d[o..], ul)?;
        if v.len() != ul {
            return Err(kaputt("stream length does not fit"));
        }
        c.desc[i] = Desc { buf: Some(v), l: 0 };
        o += n;
    }
    let mut out = Vec::with_capacity(ulen + 16);
    let mut rest = ulen + 1024;
    loop {
        let r = decode_name(&mut c, &mut out, rest);
        if r < 0 {
            return Err(kaputt("name cannot be decoded"));
        }
        if r == 0 {
            break;
        }
        rest -= r as usize;
    }
    Ok(out)
}
