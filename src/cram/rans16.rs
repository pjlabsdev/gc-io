//! rANS Nx16 (CRAM 3.1, Methode 5): 4 oder 32 Zustände, Ordnung 0/1, dazu die
//! Umformungen STRIPE, PACK, RLE und CAT wie in htscodecs.

use std::io;

use crate::fehler::{fehler, Code};

const L: u32 = 1 << 15;
const PACK: u8 = 0x80;
const RLE: u8 = 0x40;
const CAT: u8 = 0x20;
const NOSZ: u8 = 0x10;
const STRIPE: u8 = 0x08;
const X32: u8 = 0x04;

pub(crate) fn kaputt(was: &str) -> io::Error {
    fehler(Code::R001, format!("rANSNx16: {was}"))
}

/// 7-Bit-Varint, höchstwertige Gruppe zuerst (htscodecs `var_get_u32`).
pub(crate) fn var_u32(d: &[u8], p: &mut usize) -> u32 {
    let mut j = 0u32;
    let mut n = 0;
    while *p < d.len() && n < 6 {
        let c = d[*p];
        *p += 1;
        n += 1;
        j = (j << 7) | (c & 0x7f) as u32;
        if c & 0x80 == 0 {
            break;
        }
    }
    j
}

fn byte(d: &[u8], p: &mut usize) -> io::Result<u8> {
    let b = *d.get(*p).ok_or_else(|| kaputt("data too short"))?;
    *p += 1;
    Ok(b)
}

/// Alphabet: Symbolliste mit Lauflängen-Kürzel, endet mit 0.
fn alphabet(d: &[u8], p: &mut usize) -> io::Result<[bool; 256]> {
    let mut a = [false; 256];
    let mut rle = 0u32;
    let mut j = byte(d, p)? as u32;
    loop {
        a[j as usize] = true;
        if rle == 0 && *p < d.len() && j + 1 == d[*p] as u32 {
            j = byte(d, p)? as u32;
            rle = byte(d, p)? as u32;
        } else if rle > 0 {
            rle -= 1;
            j += 1;
            if j > 255 {
                return Err(kaputt("alphabet above 255"));
            }
        } else {
            j = byte(d, p)? as u32;
        }
        if j == 0 {
            return Ok(a);
        }
    }
}

fn normalise_shift(f: &mut [u32; 256], mut size: u32, max_tot: u32) {
    if size == 0 || size == max_tot {
        return;
    }
    let mut shift = 0;
    while size < max_tot {
        size *= 2;
        shift += 1;
    }
    for x in f.iter_mut() {
        *x <<= shift;
    }
}

/// Tabelle je Slot: Symbol (8 Bit), Häufigkeit (bis 13 Bit) und Slot−Start (12 Bit) gepackt in u64.
type Tab = Vec<u64>;

#[inline(always)]
fn pk(sym: u8, f: u32, bias: u32) -> u64 {
    sym as u64 | ((f as u64) << 8) | ((bias as u64) << 24)
}

fn build(f: &[u32; 256], shift: u32) -> io::Result<Tab> {
    let tot = 1u32 << shift;
    let mut t = vec![0u64; tot as usize];
    let mut x = 0u32;
    for (j, &fj) in f.iter().enumerate() {
        if fj == 0 {
            continue;
        }
        if fj > tot - x {
            return Err(kaputt("frequencies too large"));
        }
        for y in 0..fj {
            t[(x + y) as usize] = pk(j as u8, fj, y);
        }
        x += fj;
    }
    if x != tot {
        return Err(kaputt("frequencies do not sum to 2^shift"));
    }
    Ok(t)
}

struct St<'a> {
    d: &'a [u8],
    p: usize,
}

impl St<'_> {
    #[inline(always)]
    fn renorm(&mut self, r: &mut u32) {
        if *r < L && self.p + 1 < self.d.len() {
            *r = (*r << 16) | u16::from_le_bytes([self.d[self.p], self.d[self.p + 1]]) as u32;
            self.p += 2;
        }
    }
}

#[inline(always)]
fn adv(r: &mut u32, e: u64, shift: u32) -> u8 {
    let f = ((e >> 8) & 0xffff) as u32;
    let b = (e >> 24) as u32;
    *r = f.wrapping_mul(*r >> shift).wrapping_add(b);
    e as u8
}

fn init_states(d: &[u8], p: &mut usize, n: usize) -> io::Result<Vec<u32>> {
    if d.len() < *p + 4 * n {
        return Err(kaputt("start states missing"));
    }
    let mut r = Vec::with_capacity(n);
    for _ in 0..n {
        let v = u32::from_le_bytes(d[*p..*p + 4].try_into().unwrap());
        *p += 4;
        if v < L {
            return Err(kaputt("start state too small"));
        }
        r.push(v);
    }
    Ok(r)
}

fn o0(d: &[u8], out_sz: usize, n: usize) -> io::Result<Vec<u8>> {
    let mut p = 0usize;
    let a = alphabet(d, &mut p)?;
    let mut f = [0u32; 256];
    let mut sum = 0u32;
    for (j, &on) in a.iter().enumerate() {
        if on {
            f[j] = var_u32(d, &mut p);
            sum = sum.wrapping_add(f[j]);
        }
    }
    normalise_shift(&mut f, sum, 1 << 12);
    let t = build(&f, 12)?;
    let mut r = init_states(d, &mut p, n)?;
    let mut st = St { d, p };
    let mut out = vec![0u8; out_sz];
    // In Runden zu n Zuständen statt `i % n` je Symbol (Division).
    for ch in out.chunks_mut(n) {
        for (o, rz) in ch.iter_mut().zip(r.iter_mut()) {
            let e = t[(*rz & 4095) as usize];
            *o = adv(rz, e, 12);
            st.renorm(rz);
        }
    }
    Ok(out)
}

fn o1(d: &[u8], out_sz: usize, n: usize) -> io::Result<Vec<u8>> {
    let mut p = 0usize;
    let first = *d.first().ok_or_else(|| kaputt("data too short"))?;
    let shift = (first >> 4) as u32;
    if shift != 10 && shift != 12 {
        return Err(kaputt("order-1 shift invalid"));
    }
    p += 1;
    // Häufigkeitstabellen, optional selbst mit O0 gepackt
    let packed;
    let (tabd, mut tp, tab_end): (&[u8], usize, Option<usize>) = if first & 1 != 0 {
        let u = var_u32(d, &mut p) as usize;
        let c = var_u32(d, &mut p) as usize;
        if c > d.len() - p {
            return Err(kaputt("packed table too long"));
        }
        packed = o0(&d[p..p + c], u, 4)?;
        (&packed[..], 0, Some(p + c))
    } else {
        (d, p, None)
    };
    let a = alphabet(tabd, &mut tp)?;
    let tot = 1u32 << shift;
    // Alle Tabellen hintereinander in einem Feld; Zusammenhänge ohne Tabelle zeigen auf
    // eine Nulltabelle am Anfang (wie vorher `leer`). Spart je Block bis zu 256 Vec-Anlagen
    // und die Verzweigung je Symbol.
    let tsz = 1usize << shift;
    let mut flach: Vec<u64> = vec![0u64; tsz];
    let mut start = [0u32; 256];
    for i in 0..256 {
        if !a[i] {
            continue;
        }
        let mut f = [0u32; 256];
        let mut sum = 0u32;
        let mut dz = 0u32;
        for j in 0..256 {
            if !a[j] {
                continue;
            }
            if tp >= tabd.len() {
                break;
            }
            let v = if dz > 0 {
                dz -= 1;
                0
            } else {
                let v = var_u32(tabd, &mut tp);
                if v == 0 {
                    dz = byte(tabd, &mut tp)? as u32;
                }
                v
            };
            f[j] = v;
            sum = sum.wrapping_add(v);
        }
        if sum == 0 {
            continue;
        }
        normalise_shift(&mut f, sum, tot);
        start[i] = flach.len() as u32;
        flach.extend_from_slice(&build(&f, shift)?);
    }
    p = tab_end.unwrap_or(tp);
    let mut r = init_states(d, &mut p, n)?;
    let mut st = St { d, p };
    let mut out = vec![0u8; out_sz];
    let q = out_sz / n;
    let mask = tot - 1;
    let mut last = vec![0usize; n];
    for k in 0..q {
        for z in 0..n {
            let e = flach[start[last[z]] as usize + (r[z] & mask) as usize];
            let c = adv(&mut r[z], e, shift);
            out[z * q + k] = c;
            last[z] = c as usize;
            st.renorm(&mut r[z]);
        }
    }
    let z = n - 1;
    for o in out[n * q..].iter_mut() {
        let e = flach[start[last[z]] as usize + (r[z] & mask) as usize];
        let c = adv(&mut r[z], e, shift);
        *o = c;
        last[z] = c as usize;
        st.renorm(&mut r[z]);
    }
    Ok(out)
}

pub(crate) fn unpack(
    data: &[u8],
    out_len: usize,
    nsym: u32,
    map: &[u8; 16],
) -> io::Result<Vec<u8>> {
    match nsym {
        1 => Ok(data.to_vec()),
        0 => Ok(vec![map[0]; out_len]),
        2 | 4 | 8 => {
            let per = nsym as usize;
            let bits = 8 / per;
            let m = (1u8 << bits).wrapping_sub(1);
            if out_len.div_ceil(per) > data.len() {
                return Err(kaputt("PACK data too short"));
            }
            // Tabelle je Eingangsbyte: die `per` Ausgabebytes als ein Wort, dann wortweise
            // schreiben (vorher Byte für Byte mit Division, ~13 % der CRAM-Zeit).
            let mut tab = [0u64; 256];
            for (v, t) in tab.iter_mut().enumerate() {
                let mut w = 0u64;
                for k in 0..per {
                    let c = (v >> (k * bits)) as u8 & m;
                    w |= (map[c as usize] as u64) << (8 * k);
                }
                *t = w;
            }
            let full = out_len / per;
            let mut out = vec![0u8; full * per + 8];
            for (i, &c) in data[..full].iter().enumerate() {
                out[i * per..i * per + 8].copy_from_slice(&tab[c as usize].to_le_bytes());
            }
            out.truncate(full * per);
            if full * per < out_len {
                let w = tab[data[full] as usize].to_le_bytes();
                out.extend_from_slice(&w[..out_len - full * per]);
            }
            Ok(out)
        }
        _ => Err(kaputt("PACK width invalid")),
    }
}

fn rle_decode(lit: &[u8], run: &[u8], syms: &[u8], out_len: usize) -> io::Result<Vec<u8>> {
    let mut saved = [false; 256];
    for &s in syms {
        saved[s as usize] = true;
    }
    let mut out = Vec::with_capacity(out_len);
    let mut rp = 0usize;
    for &b in lit {
        if out.len() >= out_len {
            return Err(kaputt("RLE too long"));
        }
        if saved[b as usize] {
            let n = var_u32(run, &mut rp) as usize;
            if out.len() + n >= out_len && n > 0 {
                return Err(kaputt("RLE too long"));
            }
            out.resize(out.len() + n + 1, b);
        } else {
            out.push(b);
        }
    }
    Ok(out)
}

/// Entpackt einen rANSNx16-Strom. `known` ist die Ausgabelänge, falls NOSZ gesetzt ist.
/// PACK-Kopf: Anzahl Symbole und Zuordnung; liefert (map, Symbole je Byte-Teil).
pub(crate) fn pack_meta(d: &[u8], p: &mut usize) -> io::Result<([u8; 16], u32)> {
    let mut map = [0u8; 16];
    let k = *d.get(*p).ok_or_else(|| kaputt("PACK header missing"))? as u32;
    let k = if k == 0 { 256 } else { k };
    let nsym = match k {
        0..=1 => 0,
        2 => 8,
        3..=4 => 4,
        5..=16 => 2,
        _ => 1,
    };
    *p += 1;
    if nsym != 1 {
        for m in map.iter_mut().take(k as usize) {
            *m = byte(d, p)?;
        }
    }
    Ok((map, nsym))
}

pub fn uncompress(d: &[u8], known: Option<usize>) -> io::Result<Vec<u8>> {
    let first = *d.first().ok_or_else(|| kaputt("empty"))?;
    if first & STRIPE != 0 {
        let mut p = 1usize;
        let ulen = var_u32(d, &mut p) as usize;
        let n = byte(d, &mut p)? as usize;
        if n == 0 {
            return Err(kaputt("STRIPE without streams"));
        }
        let mut clen = Vec::with_capacity(n);
        for _ in 0..n {
            let c = var_u32(d, &mut p) as usize;
            if c == 0 || c > d.len() {
                return Err(kaputt("STRIPE length invalid"));
            }
            clen.push(c);
        }
        let mut parts = Vec::with_capacity(n);
        for (i, &c) in clen.iter().enumerate() {
            let ul = ulen / n + usize::from(ulen % n > i);
            let s = d
                .get(p..p + c)
                .ok_or_else(|| kaputt("STRIPE stream truncated"))?;
            let v = uncompress(s, Some(ul))?;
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
    let mut p = 1usize;
    let order = first & 1;
    let n = if first & X32 != 0 { 32 } else { 4 };
    let osz = if first & NOSZ != 0 {
        known.ok_or_else(|| kaputt("length missing"))?
    } else {
        var_u32(d, &mut p) as usize
    };
    if osz >= i32::MAX as usize {
        return Err(kaputt("output too large"));
    }
    let mut tmp1_size = osz;
    let mut map = [0u8; 16];
    let mut nsym = 1u32;
    if first & PACK != 0 {
        (map, nsym) = pack_meta(d, &mut p)?;
        let s = var_u32(d, &mut p) as usize;
        if s > tmp1_size {
            return Err(kaputt("PACK length too large"));
        }
        tmp1_size = s;
    }
    let mut meta: Vec<u8> = Vec::new();
    if first & RLE != 0 {
        let u_meta = var_u32(d, &mut p) as usize;
        let rle_len = var_u32(d, &mut p) as usize;
        if rle_len > tmp1_size {
            return Err(kaputt("RLE length too large"));
        }
        if u_meta & 1 != 0 {
            let m = (u_meta / 2).min(d.len().saturating_sub(p));
            meta = d[p..p + m].to_vec();
            p += m;
        } else {
            let c = var_u32(d, &mut p) as usize;
            let s = d
                .get(p..p + c)
                .ok_or_else(|| kaputt("RLE header truncated"))?;
            meta = if n == 32 {
                o0(s, u_meta / 2, 32)?
            } else {
                o0(s, u_meta / 2, 4)?
            };
            p += c;
        }
        tmp1_size = rle_len;
    }
    let rest = &d[p.min(d.len())..];
    let tmp1 = if rest.is_empty() {
        Vec::new()
    } else if first & CAT != 0 {
        if tmp1_size > rest.len() || tmp1_size > osz {
            return Err(kaputt("CAT too short"));
        }
        rest[..tmp1_size].to_vec()
    } else if order == 1 {
        o1(rest, tmp1_size, n)?
    } else {
        o0(rest, tmp1_size, n)?
    };
    let mut cur = tmp1;
    if first & RLE != 0 {
        if meta.is_empty() {
            return Err(kaputt("RLE header empty"));
        }
        let ns = if meta[0] == 0 { 256 } else { meta[0] as usize };
        if meta.len() < 1 + ns {
            return Err(kaputt("RLE header too short"));
        }
        cur = rle_decode(&cur, &meta[1 + ns..], &meta[1..1 + ns], osz)?;
    }
    if first & PACK != 0 {
        let ul = if nsym == 1 { cur.len() } else { osz };
        cur = unpack(&cur, ul, nsym, &map)?;
    }
    Ok(cur)
}
