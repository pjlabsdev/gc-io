//! CRAM-Kodierungen (EXTERNAL, HUFFMAN, BETA, GAMMA, SUBEXP, BYTE_ARRAY_LEN,
//! BYTE_ARRAY_STOP) und die Blöcke eines Slice, aus denen sie lesen.

use std::io;

use super::{itf8, kaputt};

/// Eine Kodierung, wie sie im Kompressionskopf steht. `External` hält die Inhalts-ID.
#[derive(Clone, Debug)]
pub enum Codec {
    External(i32),
    Huffman(Huff),
    Beta { offset: i32, nbits: u32 },
    Gamma { offset: i32 },
    Subexp { offset: i32, k: i32 },
    ByteArrayLen(Box<Codec>, Box<Codec>),
    ByteArrayStop { stop: u8, id: i32 },
}

#[derive(Clone, Debug)]
pub struct Huff {
    /// Sortiert nach (Länge, Symbol): (Symbol, Länge, Code, p).
    codes: Vec<(i64, u32, u32, i32)>,
}

impl Codec {
    /// Liest eine Kodierung (ID und Parameterbytes) aus dem Kompressionskopf.
    pub fn parse(enc: i32, p: &[u8]) -> io::Result<Codec> {
        let mut i = 0usize;
        let c = match enc {
            1 => Codec::External(itf8(p, &mut i)?),
            3 => {
                let n = itf8(p, &mut i)?;
                if !(0..=1 << 20).contains(&n) {
                    return Err(kaputt("HUFFMAN: number of symbols invalid"));
                }
                let mut syms = Vec::with_capacity(n as usize);
                for _ in 0..n {
                    syms.push(itf8(p, &mut i)? as i64);
                }
                if itf8(p, &mut i)? != n {
                    return Err(kaputt("HUFFMAN: number of lengths does not fit"));
                }
                let mut codes = Vec::with_capacity(n as usize);
                let mut max_len = 0;
                for s in syms {
                    let l = itf8(p, &mut i)?;
                    if l < 0 {
                        return Err(kaputt("HUFFMAN: negative length"));
                    }
                    max_len = max_len.max(l);
                    codes.push((s, l as u32, 0u32, 0i32));
                }
                if n > 0 && (max_len >= n || max_len > 31) {
                    return Err(kaputt("HUFFMAN: length too large"));
                }
                codes.sort_by(|a, b| a.1.cmp(&b.1).then(a.0.cmp(&b.0)));
                let mut val: i64 = -1;
                let mut last_len = 0u32;
                let mut max_val: i64 = 0;
                for c in codes.iter_mut() {
                    val += 1;
                    if val > max_val {
                        return Err(kaputt("HUFFMAN: codes invalid"));
                    }
                    if c.1 > last_len {
                        val <<= c.1 - last_len;
                        last_len = c.1;
                        max_val = (1i64 << c.1) - 1;
                    }
                    c.2 = val as u32;
                }
                let mut last_len = 0u32;
                let mut j = 0i32;
                for (k, c) in codes.iter_mut().enumerate() {
                    if c.1 > last_len {
                        j = c.2 as i32 - k as i32;
                        last_len = c.1;
                    }
                    c.3 = j;
                }
                Codec::Huffman(Huff { codes })
            }
            4 => {
                let e1 = itf8(p, &mut i)?;
                let s1 = itf8(p, &mut i)? as usize;
                let a = Codec::parse(
                    e1,
                    p.get(i..i + s1)
                        .ok_or_else(|| kaputt("BYTE_ARRAY_LEN too short"))?,
                )?;
                i += s1;
                let e2 = itf8(p, &mut i)?;
                let s2 = itf8(p, &mut i)? as usize;
                let b = Codec::parse(
                    e2,
                    p.get(i..i + s2)
                        .ok_or_else(|| kaputt("BYTE_ARRAY_LEN too short"))?,
                )?;
                i += s2;
                Codec::ByteArrayLen(Box::new(a), Box::new(b))
            }
            5 => {
                let stop = *p.first().ok_or_else(|| kaputt("BYTE_ARRAY_STOP too short"))?;
                i = 1;
                Codec::ByteArrayStop {
                    stop,
                    id: itf8(p, &mut i)?,
                }
            }
            6 => {
                let offset = itf8(p, &mut i)?;
                let nbits = itf8(p, &mut i)?;
                if !(0..=32).contains(&nbits) {
                    return Err(kaputt("BETA: bit count invalid"));
                }
                Codec::Beta {
                    offset,
                    nbits: nbits as u32,
                }
            }
            7 => {
                let offset = itf8(p, &mut i)?;
                let k = itf8(p, &mut i)?;
                if k < 0 {
                    return Err(kaputt("SUBEXP: k invalid"));
                }
                Codec::Subexp { offset, k }
            }
            9 => Codec::Gamma {
                offset: itf8(p, &mut i)?,
            },
            _ => return Err(super::nicht_unterstuetzt(&format!("encoding {enc}"))),
        };
        if i != p.len() {
            return Err(kaputt("encoding parameters have wrong length"));
        }
        Ok(c)
    }
}

/// Die Datenblöcke eines Slice: CORE als Bitstrom, die übrigen nach Inhalts-ID.
pub struct Blocks {
    pub core: Vec<u8>,
    byte: usize,
    bit: i32,
    pub ext: Vec<(i32, Vec<u8>, usize)>,
    /// Schnellzugriff für kleine IDs.
    small: [u16; 256],
}

const KEIN: u16 = u16::MAX;

impl Blocks {
    pub fn new(core: Vec<u8>, ext: Vec<(i32, Vec<u8>, usize)>) -> Blocks {
        let mut small = [KEIN; 256];
        for (k, e) in ext.iter().enumerate().rev() {
            if (0..256).contains(&e.0) {
                small[e.0 as usize] = k as u16;
            }
        }
        Blocks {
            core,
            byte: 0,
            bit: 7,
            ext,
            small,
        }
    }

    #[inline]
    fn find(&self, id: i32) -> Option<usize> {
        if (0..256).contains(&id) {
            let k = self.small[id as usize];
            return (k != KEIN).then_some(k as usize);
        }
        self.ext.iter().position(|e| e.0 == id)
    }

    pub fn block(&self, id: i32) -> Option<&[u8]> {
        self.find(id).map(|k| &self.ext[k].1[..])
    }

    #[inline]
    fn bits_left(&self) -> u64 {
        if self.byte >= self.core.len() {
            0
        } else {
            (self.core.len() - self.byte - 1) as u64 * 8 + self.bit as u64 + 1
        }
    }

    #[inline]
    fn get_bit(&mut self) -> u32 {
        let b = (self.core[self.byte] >> self.bit) & 1;
        self.bit -= 1;
        if self.bit < 0 {
            self.bit = 7;
            self.byte += 1;
        }
        b as u32
    }

    fn need(&self, n: u64) -> io::Result<()> {
        if self.bits_left() < n {
            Err(kaputt("CORE block too short"))
        } else {
            Ok(())
        }
    }

    fn ext_mut(&mut self, id: i32) -> Option<&mut (i32, Vec<u8>, usize)> {
        let k = self.find(id)?;
        Some(&mut self.ext[k])
    }

    fn take(&mut self, id: i32, n: usize) -> io::Result<&[u8]> {
        let Some(e) = self.ext_mut(id) else {
            return if n == 0 {
                Ok(&[])
            } else {
                Err(kaputt("external block missing"))
            };
        };
        if e.1.len() - e.2 < n {
            return Err(kaputt("external block too short"));
        }
        let s = e.2;
        e.2 += n;
        Ok(&e.1[s..s + n])
    }

    fn ext_itf8(&mut self, id: i32) -> io::Result<i32> {
        let e = self
            .ext_mut(id)
            .ok_or_else(|| kaputt("external block missing"))?;
        let mut p = e.2;
        let v = itf8(&e.1, &mut p)?;
        e.2 = p;
        Ok(v)
    }

    fn huff(&mut self, h: &Huff) -> io::Result<i64> {
        let codes = &h.codes;
        if codes.is_empty() {
            return Err(kaputt("HUFFMAN without symbols used"));
        }
        if codes[0].1 == 0 {
            return Ok(codes[0].0);
        }
        let (mut idx, mut val, mut len, mut last_len) = (0usize, 0i64, 0u32, 0u32);
        loop {
            let dlen = codes[idx].1 - last_len;
            self.need(dlen as u64)?;
            len += dlen;
            last_len = len;
            for _ in 0..dlen {
                val = (val << 1) | self.get_bit() as i64;
            }
            let ni = val - codes[idx].3 as i64;
            if ni < 0 || ni >= codes.len() as i64 {
                return Err(kaputt("HUFFMAN: code invalid"));
            }
            idx = ni as usize;
            if codes[idx].2 as i64 == val && codes[idx].1 == len {
                return Ok(codes[idx].0);
            }
        }
    }

    fn bits(&mut self, n: u32) -> u32 {
        let mut v = 0u32;
        for _ in 0..n {
            v = (v << 1) | self.get_bit();
        }
        v
    }

    /// Eine ganze Zahl (Datenreihen vom Typ Int).
    pub fn int(&mut self, c: &Codec) -> io::Result<i32> {
        match c {
            Codec::External(id) => self.ext_itf8(*id),
            Codec::Huffman(h) => Ok(self.huff(h)? as i32),
            Codec::Beta { offset, nbits } => {
                self.need(*nbits as u64)?;
                Ok((self.bits(*nbits) as i32).wrapping_sub(*offset))
            }
            Codec::Gamma { offset } => {
                let nz = self.count(false)?;
                self.need(nz as u64)?;
                let mut v = 1u32;
                for _ in 0..nz {
                    v = (v << 1) | self.get_bit();
                }
                Ok((v as i32).wrapping_sub(*offset))
            }
            Codec::Subexp { offset, k } => {
                let i = self.count(true)?;
                let k = *k as u32;
                let tail = if i > 0 { i + k - 1 } else { k };
                self.need(tail as u64)?;
                let mut v = self.bits(tail) as i32;
                if i > 0 {
                    v = v.wrapping_add(1 << (i + k - 1));
                }
                Ok(v.wrapping_sub(*offset))
            }
            _ => Err(kaputt("encoding gives no number")),
        }
    }

    /// Zählt gleiche Bits bis zum ersten anderen (das mitgelesen wird).
    fn count(&mut self, eins: bool) -> io::Result<u32> {
        let mut n = 0;
        loop {
            if self.byte >= self.core.len() {
                return Err(kaputt("CORE block too short"));
            }
            let b = self.get_bit() == 1;
            if b != eins {
                return Ok(n);
            }
            n += 1;
        }
    }

    /// Ein Byte (Datenreihen vom Typ Byte).
    #[inline]
    pub fn byte(&mut self, c: &Codec) -> io::Result<u8> {
        match c {
            Codec::External(id) => Ok(self.take(*id, 1)?.first().copied().unwrap_or(0)),
            Codec::Huffman(h) => Ok(self.huff(h)? as u8),
            Codec::Beta { offset, nbits } => {
                self.need(*nbits as u64)?;
                Ok((self.bits(*nbits) as i32).wrapping_sub(*offset) as u8)
            }
            _ => Err(kaputt("encoding gives no byte")),
        }
    }

    /// `n` Bytes anhängen (Datenreihen vom Typ Byte mit fester Anzahl).
    pub fn bytes_n(&mut self, c: &Codec, n: usize, out: &mut Vec<u8>) -> io::Result<()> {
        match c {
            Codec::External(id) => {
                let s = self.take(*id, n)?;
                out.extend_from_slice(s);
            }
            _ => {
                for _ in 0..n {
                    let b = self.byte(c)?;
                    out.push(b);
                }
            }
        }
        Ok(())
    }

    /// Ein Byte-Feld (BYTE_ARRAY_LEN/STOP) anhängen; gibt die Länge zurück.
    pub fn array(&mut self, c: &Codec, out: &mut Vec<u8>) -> io::Result<usize> {
        match c {
            Codec::ByteArrayLen(l, v) => {
                let n = self.int(l)?;
                if n < 0 {
                    return Err(kaputt("negative field length"));
                }
                self.bytes_n(v, n as usize, out)?;
                Ok(n as usize)
            }
            Codec::ByteArrayStop { stop, id } => {
                let e = self
                    .ext_mut(*id)
                    .ok_or_else(|| kaputt("external block missing"))?;
                if e.2 >= e.1.len() {
                    return Err(kaputt("external block too short"));
                }
                let s = e.2;
                let n = memchr::memchr(*stop, &e.1[s..]).unwrap_or(e.1.len() - s);
                out.extend_from_slice(&e.1[s..s + n]);
                e.2 = s + n + 1;
                Ok(n)
            }
            _ => {
                self.bytes_n(c, 1, out)?;
                Ok(1)
            }
        }
    }
}
