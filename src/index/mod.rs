//! Positionsindizes: TBI, CSI und BAI bauen, lesen, schreiben und abfragen.
//!
//! Der Aufbau folgt htslib `hts_idx_push`/`hts_idx_finish` Schritt für Schritt
//! (Bins, lineare Liste, Zusammenlegen kleiner Bins, Meta-Bin), damit der Index
//! nach dem Entpacken byte-gleich zu htslib 1.19 ist.

pub mod khash;
pub mod tabix;

use std::io::{self, Read, Write};

use crate::bgzf;
use crate::fehler::{fehler, Code};
use khash::KhMap;

/// Kleinster Abstand in Byte (gepackt), ab dem ein Bin nicht in sein Elternbin wandert.
const MIN_MARKER_DIST: u64 = 0x10000;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Tbi,
    Csi,
    Bai,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Chunk {
    pub beg: u64,
    pub end: u64,
}

#[derive(Clone, Debug, Default)]
pub struct Bins {
    pub loff: u64,
    pub chunks: Vec<Chunk>,
}

#[derive(Default)]
pub struct RefIndex {
    pub bins: Option<KhMap<Bins>>,
    /// Lineare Liste (TBI/BAI); beim Bauen mit `u64::MAX` = leer.
    pub lin: Vec<u64>,
}

pub fn bin_first(l: u32) -> u32 {
    ((1u32 << (3 * l)) - 1) / 7
}

pub fn bin_parent(b: u32) -> u32 {
    (b - 1) >> 3
}

fn bin_level(b: u32) -> u32 {
    let mut l = 0;
    let mut b = b as i64;
    while b > 0 {
        b = (b - 1) >> 3;
        l += 1;
    }
    l
}

fn bin_bot(b: u32, n_lvls: u32) -> u64 {
    let l = bin_level(b);
    ((b - bin_first(l)) as u64) << ((n_lvls - l) * 3)
}

/// htslib `hts_reg2bin`.
pub fn reg2bin(beg: i64, end: i64, min_shift: u32, n_lvls: u32) -> u32 {
    let end = end - 1;
    let mut l = n_lvls as i64;
    let mut s = min_shift as i64;
    let mut t = ((1i64 << ((n_lvls as i64) * 3)) - 1) / 7;
    while l > 0 {
        if beg >> s == end >> s {
            return (t + (beg >> s)) as u32;
        }
        l -= 1;
        s += 3;
        t -= 1i64 << (l * 3);
    }
    0
}

/// Alle Bins, die [beg, end) überlappen (htslib `reg2bins`).
pub fn reg2bins(beg: i64, end: i64, min_shift: u32, n_lvls: u32) -> Vec<u32> {
    let mut out = Vec::new();
    if beg >= end {
        return out;
    }
    let end = end - 1;
    let mut s = (min_shift + n_lvls * 3) as i64;
    let mut t = 0i64;
    for l in 0..=n_lvls as i64 {
        let b = t + (beg >> s);
        let e = t + (end >> s);
        for i in b..=e {
            out.push(i as u32);
        }
        s -= 3;
        t += 1i64 << (l * 3);
    }
    out
}

/// Zustand beim Bauen (htslib `idx->z`).
struct Build {
    save_bin: u32,
    save_tid: i32,
    last_tid: i32,
    last_bin: u32,
    last_coor: i64,
    save_off: u64,
    last_off: u64,
    off_beg: u64,
    n_mapped: u64,
    n_unmapped: u64,
    finished: bool,
}

/// Ein Index (gebaut oder gelesen).
pub struct Index {
    pub fmt: Format,
    pub min_shift: u32,
    pub n_lvls: u32,
    pub n_bins: u32,
    pub refs: Vec<RefIndex>,
    pub n_no_coor: u64,
    /// Zusatzdaten (TBI-Kopf bzw. CSI-aux): Format, Spalten, Namen.
    pub meta: Vec<u8>,
    z: Build,
}

impl Index {
    pub fn new(fmt: Format, n: usize, offset0: u64, min_shift: u32, n_lvls: u32) -> Self {
        let mut refs = Vec::with_capacity(n);
        refs.resize_with(n, RefIndex::default);
        Index {
            fmt,
            min_shift,
            n_lvls,
            n_bins: ((1u64 << (3 * n_lvls + 3)) - 1) as u32 / 7,
            refs,
            n_no_coor: 0,
            meta: Vec::new(),
            z: Build {
                save_bin: u32::MAX,
                save_tid: -1,
                last_tid: -1,
                last_bin: u32::MAX,
                last_coor: u32::MAX as i64,
                save_off: offset0,
                last_off: offset0,
                off_beg: offset0,
                n_mapped: 0,
                n_unmapped: 0,
                finished: false,
            },
        }
    }

    fn insert_b(&mut self, tid: usize, bin: u32, beg: u64, end: u64) {
        let b = self.refs[tid].bins.get_or_insert_with(KhMap::new);
        b.entry(bin, Bins::default).chunks.push(Chunk { beg, end });
    }

    /// Trägt einen Datensatz ein (htslib `hts_idx_push`). `offset` ist der virtuelle
    /// Offset NACH dem Datensatz; [beg, end) 0-basiert.
    pub fn push(
        &mut self,
        tid: i32,
        beg: i64,
        end: i64,
        offset: u64,
        is_mapped: bool,
    ) -> io::Result<()> {
        let (mut beg, mut end) = if tid < 0 { (-1, 0) } else { (beg, end) };
        if self.z.finished {
            return Ok(());
        }
        if tid >= 0 && tid as usize >= self.refs.len() {
            self.refs.resize_with(tid as usize + 1, RefIndex::default);
        }
        if self.z.last_tid != tid || (self.z.last_tid >= 0 && tid < 0) {
            if tid >= 0 && self.n_no_coor > 0 {
                return Err(fehler(Code::I002, "Datensätze ohne Position nicht am Ende"));
            }
            if tid >= 0 && self.refs[tid as usize].bins.is_some() {
                return Err(fehler(
                    Code::I002,
                    format!("Chromosom #{tid} nicht zusammenhängend"),
                ));
            }
            self.z.last_tid = tid;
            self.z.last_bin = u32::MAX;
        } else if tid >= 0 && self.z.last_coor > beg {
            return Err(fehler(
                Code::I002,
                format!("Positionen auf Chromosom #{tid} nicht sortiert"),
            ));
        }
        if tid >= 0 {
            let t = tid as usize;
            if self.refs[t].bins.is_none() {
                self.refs[t].bins = Some(KhMap::new());
            }
            // htslib 1.19 trägt auch platzierte unkartierte Reads in die lineare Liste
            // ein (gemessen: 1000G-BAM chr20, Fenster 2818).
            {
                if beg < 0 {
                    beg = 0;
                }
                if end <= 0 {
                    end = 1;
                }
                let lo = (beg >> self.min_shift) as usize;
                let hi = ((end - 1) >> self.min_shift) as usize;
                let lin = &mut self.refs[t].lin;
                if lin.len() < hi + 1 {
                    lin.resize(hi + 1, u64::MAX);
                }
                for x in &mut lin[lo..=hi] {
                    if *x == u64::MAX {
                        *x = self.z.last_off;
                    }
                }
            }
        } else {
            self.n_no_coor += 1;
        }
        let bin = reg2bin(beg, end, self.min_shift, self.n_lvls);
        if self.z.last_bin != bin {
            if self.z.save_bin != u32::MAX {
                let (st, sb, so, lo) = (
                    self.z.save_tid as usize,
                    self.z.save_bin,
                    self.z.save_off,
                    self.z.last_off,
                );
                self.insert_b(st, sb, so, lo);
            }
            if self.z.last_bin == u32::MAX && self.z.save_bin != u32::MAX {
                let st = self.z.save_tid as usize;
                let meta = self.n_bins + 1;
                let (ob, lo, nm, nu) = (
                    self.z.off_beg,
                    self.z.last_off,
                    self.z.n_mapped,
                    self.z.n_unmapped,
                );
                self.insert_b(st, meta, ob, lo);
                self.insert_b(st, meta, nm, nu);
                self.z.n_mapped = 0;
                self.z.n_unmapped = 0;
                self.z.off_beg = lo;
            }
            self.z.save_off = self.z.last_off;
            self.z.save_bin = bin;
            self.z.last_bin = bin;
            self.z.save_tid = tid;
            if tid < 0 {
                self.finish(offset);
                return Ok(());
            }
        }
        if is_mapped {
            self.z.n_mapped += 1;
        } else {
            self.z.n_unmapped += 1;
        }
        self.z.last_off = offset;
        self.z.last_coor = beg;
        Ok(())
    }

    /// Schließt den Bau ab (htslib `hts_idx_finish`).
    pub fn finish(&mut self, final_offset: u64) {
        if self.z.finished {
            return;
        }
        if self.z.save_tid >= 0 {
            let st = self.z.save_tid as usize;
            let (sb, so, ob, nm, nu) = (
                self.z.save_bin,
                self.z.save_off,
                self.z.off_beg,
                self.z.n_mapped,
                self.z.n_unmapped,
            );
            let meta = self.n_bins + 1;
            self.insert_b(st, sb, so, final_offset);
            self.insert_b(st, meta, ob, final_offset);
            self.insert_b(st, meta, nm, nu);
        }
        for i in 0..self.refs.len() {
            self.update_loff(i);
            self.compress_binning(i);
        }
        self.z.finished = true;
    }

    fn update_loff(&mut self, i: usize) {
        let n_bins = self.n_bins;
        let n_lvls = self.n_lvls;
        let is_csi = self.fmt == Format::Csi;
        let r = &mut self.refs[i];
        let mut l;
        if let Some(b) = &r.bins {
            let off0 = b.get(n_bins + 1).map(|x| x.chunks[0].beg).unwrap_or(0);
            l = 0;
            while l < r.lin.len() && r.lin[l] == u64::MAX {
                r.lin[l] = off0;
                l += 1;
            }
        } else {
            l = 1;
        }
        // htslib 1.19 füllt Lücken von hinten: ein leeres Fenster bekommt den Offset
        // des nächsten Datensatzes (gemessen: HG002-TBI sonst ab Fenster 39 anders).
        let _ = l;
        for j in (1..r.lin.len()).rev() {
            if r.lin[j - 1] == u64::MAX {
                r.lin[j - 1] = r.lin[j];
            }
        }
        let lin = std::mem::take(&mut r.lin);
        if let Some(b) = r.bins.as_mut() {
            for k in b.keys_in_order() {
                let v = b.get_mut(k).unwrap();
                if k < n_bins {
                    let bot = bin_bot(k, n_lvls) as usize;
                    v.loff = if bot < lin.len() { lin[bot] } else { 0 };
                } else {
                    v.loff = 0;
                }
            }
        }
        if !is_csi {
            r.lin = lin;
        }
    }

    fn compress_binning(&mut self, i: usize) {
        let n_bins = self.n_bins;
        let n_lvls = self.n_lvls;
        let Some(b) = self.refs[i].bins.as_mut() else {
            return;
        };
        for l in (1..=n_lvls).rev() {
            let start = bin_first(l);
            for k in b.keys_in_order() {
                if k >= n_bins || k < start {
                    continue;
                }
                let Some(p) = b.get_mut(k) else { continue };
                if l < n_lvls && p.chunks.len() > 1 {
                    p.chunks.sort_by_key(|c| c.beg);
                }
                let span = (p.chunks.last().unwrap().end >> 16).wrapping_sub(p.chunks[0].beg >> 16);
                if span < MIN_MARKER_DIST {
                    let parent = bin_parent(k);
                    if b.get(parent).is_none() {
                        continue;
                    }
                    let moved = b.remove(k).unwrap();
                    b.get_mut(parent).unwrap().chunks.extend(moved.chunks);
                }
            }
        }
        if let Some(p) = b.get_mut(0) {
            p.chunks.sort_by_key(|c| c.beg);
        }
        for k in b.keys_in_order() {
            if k >= n_bins {
                continue;
            }
            let p = b.get_mut(k).unwrap();
            let c = &mut p.chunks;
            let mut m = 0;
            for l in 1..c.len() {
                if c[m].end >> 16 >= c[l].beg >> 16 {
                    if c[m].end < c[l].end {
                        c[m].end = c[l].end;
                    }
                } else {
                    m += 1;
                    c[m] = c[l];
                }
            }
            c.truncate(m + 1);
        }
    }

    // ------------------------------------------------------------ Schreiben

    /// Index als Bytes (unkomprimiert). TBI und CSI werden zusätzlich BGZF-gepackt
    /// abgelegt ([`Index::write`]); BAI bleibt roh.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut o = Vec::new();
        match self.fmt {
            Format::Tbi => {
                o.extend_from_slice(b"TBI\x01");
                o.extend_from_slice(&(self.refs.len() as i32).to_le_bytes());
                o.extend_from_slice(&self.meta);
            }
            Format::Bai => {
                o.extend_from_slice(b"BAI\x01");
                o.extend_from_slice(&(self.refs.len() as i32).to_le_bytes());
            }
            Format::Csi => {
                o.extend_from_slice(b"CSI\x01");
                o.extend_from_slice(&(self.min_shift as i32).to_le_bytes());
                o.extend_from_slice(&(self.n_lvls as i32).to_le_bytes());
                o.extend_from_slice(&(self.meta.len() as i32).to_le_bytes());
                o.extend_from_slice(&self.meta);
                o.extend_from_slice(&(self.refs.len() as i32).to_le_bytes());
            }
        }
        for r in &self.refs {
            let n = r.bins.as_ref().map(|b| b.len()).unwrap_or(0);
            o.extend_from_slice(&(n as i32).to_le_bytes());
            if let Some(b) = &r.bins {
                for (k, v) in b.iter() {
                    o.extend_from_slice(&k.to_le_bytes());
                    if self.fmt == Format::Csi {
                        o.extend_from_slice(&v.loff.to_le_bytes());
                    }
                    o.extend_from_slice(&(v.chunks.len() as i32).to_le_bytes());
                    for c in &v.chunks {
                        o.extend_from_slice(&c.beg.to_le_bytes());
                        o.extend_from_slice(&c.end.to_le_bytes());
                    }
                }
            }
            if self.fmt != Format::Csi {
                o.extend_from_slice(&(r.lin.len() as i32).to_le_bytes());
                for x in &r.lin {
                    o.extend_from_slice(&x.to_le_bytes());
                }
            }
        }
        o.extend_from_slice(&self.n_no_coor.to_le_bytes());
        o
    }

    pub fn write<W: Write>(&self, w: W) -> io::Result<()> {
        let bytes = self.to_bytes();
        match self.fmt {
            Format::Bai => {
                let mut w = w;
                w.write_all(&bytes)?;
                w.flush()
            }
            _ => {
                let mut bw = bgzf::Writer::new(w);
                bw.write_all(&bytes)?;
                bw.finish()?;
                Ok(())
            }
        }
    }

    // ------------------------------------------------------------ Lesen

    /// Liest einen Index; TBI/CSI dürfen BGZF-gepackt sein.
    pub fn read<R: Read>(mut r: R) -> io::Result<Index> {
        let mut raw = Vec::new();
        r.read_to_end(&mut raw)?;
        let bytes = if raw.len() >= 4 && raw[0] == 0x1f && raw[1] == 0x8b {
            let mut v = Vec::new();
            bgzf::Reader::new(&raw[..]).read_to_end(&mut v)?;
            v
        } else {
            raw
        };
        Self::from_bytes(&bytes)
    }

    pub fn from_bytes(b: &[u8]) -> io::Result<Index> {
        let mut c = Cur { b, p: 0 };
        let magic = c.take(4)?;
        let (fmt, min_shift, n_lvls, meta, n_ref);
        match magic {
            b"TBI\x01" => {
                fmt = Format::Tbi;
                min_shift = 14;
                n_lvls = 5;
                n_ref = c.i32()? as usize;
                let start = c.p;
                c.take(24)?;
                let l_nm = c.i32()? as usize;
                c.take(l_nm)?;
                meta = b[start..c.p].to_vec();
            }
            b"BAI\x01" => {
                fmt = Format::Bai;
                min_shift = 14;
                n_lvls = 5;
                n_ref = c.i32()? as usize;
                meta = Vec::new();
            }
            b"CSI\x01" => {
                fmt = Format::Csi;
                min_shift = c.i32()? as u32;
                n_lvls = c.i32()? as u32;
                let l = c.i32()? as usize;
                meta = c.take(l)?.to_vec();
                n_ref = c.i32()? as usize;
            }
            _ => return Err(fehler(Code::I001, "keine Index-Magie (TBI/CSI/BAI)")),
        }
        if min_shift > 32 || n_lvls > 12 || n_ref > 1 << 24 {
            return Err(fehler(Code::I001, "Indexkopf außerhalb der Grenzen"));
        }
        let mut idx = Index::new(fmt, 0, 0, min_shift, n_lvls);
        idx.meta = meta;
        idx.z.finished = true;
        for _ in 0..n_ref {
            let nb = c.i32()?;
            if nb < 0 {
                return Err(fehler(Code::I001, "negative Bin-Zahl"));
            }
            let mut r = RefIndex::default();
            if nb > 0 {
                let mut m = KhMap::new();
                for _ in 0..nb {
                    let bin = c.u32()?;
                    let loff = if fmt == Format::Csi { c.u64()? } else { 0 };
                    let nc = c.i32()?;
                    if nc < 0 || nc as usize > (b.len() - c.p) / 16 {
                        return Err(fehler(Code::I001, "Chunk-Zahl ungültig"));
                    }
                    let mut chunks = Vec::with_capacity(nc as usize);
                    for _ in 0..nc {
                        chunks.push(Chunk {
                            beg: c.u64()?,
                            end: c.u64()?,
                        });
                    }
                    let e = m.entry(bin, Bins::default);
                    e.loff = loff;
                    e.chunks = chunks;
                }
                r.bins = Some(m);
            }
            if fmt != Format::Csi {
                let ni = c.i32()?;
                if ni < 0 || ni as usize > (b.len() - c.p) / 8 {
                    return Err(fehler(Code::I001, "lineare Liste ungültig"));
                }
                for _ in 0..ni {
                    r.lin.push(c.u64()?);
                }
            }
            idx.refs.push(r);
        }
        if c.p + 8 <= b.len() {
            idx.n_no_coor = c.u64()?;
        }
        Ok(idx)
    }

    /// Chunks, die Datensätze in [beg, end) enthalten können (htslib `hts_itr_query`).
    pub fn query(&self, tid: usize, beg: i64, end: i64) -> Vec<Chunk> {
        let Some(r) = self.refs.get(tid) else {
            return Vec::new();
        };
        let Some(b) = &r.bins else { return Vec::new() };
        let beg = beg.max(0);
        // Wie htslib: Ende auf die größte darstellbare Position begrenzen
        // (sonst läuft reg2bins bei "ganzes Chromosom" über Milliarden Bins).
        let end = end.min(1i64 << (self.min_shift + 3 * self.n_lvls));
        if beg >= end {
            return Vec::new();
        }
        let min_off = match self.fmt {
            Format::Csi => {
                let mut bin = bin_first(self.n_lvls) as i64 + (beg >> self.min_shift);
                let mut found = None;
                while bin > 0 {
                    if let Some(v) = b.get(bin as u32) {
                        found = Some(v.loff);
                        break;
                    }
                    let first = ((bin_parent(bin as u32) as i64) << 3) + 1;
                    if bin > first {
                        bin -= 1;
                    } else {
                        bin = bin_parent(bin as u32) as i64;
                    }
                }
                found.or_else(|| b.get(0).map(|v| v.loff)).unwrap_or(0)
            }
            _ => {
                if r.lin.is_empty() {
                    0
                } else {
                    let i = (beg >> self.min_shift) as usize;
                    let mut mo = if i >= r.lin.len() {
                        r.lin[r.lin.len() - 1]
                    } else {
                        r.lin[i]
                    };
                    if mo == 0 {
                        let n = i.min(r.lin.len());
                        if let Some(x) = r.lin[..n].iter().rev().find(|&&x| x != 0) {
                            mo = *x;
                        }
                    }
                    mo
                }
            }
        };
        let mut out = Vec::new();
        for bin in reg2bins(beg, end, self.min_shift, self.n_lvls) {
            if let Some(v) = b.get(bin) {
                for c in &v.chunks {
                    if c.end > min_off {
                        out.push(*c);
                    }
                }
            }
        }
        out.sort();
        let mut m: Vec<Chunk> = Vec::with_capacity(out.len());
        for c in out {
            match m.last_mut() {
                Some(l) if l.end >= c.beg => {
                    if l.end < c.end {
                        l.end = c.end;
                    }
                }
                _ => m.push(c),
            }
        }
        m
    }

    /// Anzahl kartierter/unkartierter Datensätze je Referenz aus dem Meta-Bin.
    pub fn counts(&self, tid: usize) -> Option<(u64, u64)> {
        let b = self.refs.get(tid)?.bins.as_ref()?;
        let v = b.get(self.n_bins + 1)?;
        let c = v.chunks.get(1)?;
        Some((c.beg, c.end))
    }
}

struct Cur<'a> {
    b: &'a [u8],
    p: usize,
}

impl<'a> Cur<'a> {
    fn take(&mut self, n: usize) -> io::Result<&'a [u8]> {
        if self.p + n > self.b.len() {
            return Err(fehler(Code::I001, "Index endet zu früh"));
        }
        let s = &self.b[self.p..self.p + n];
        self.p += n;
        Ok(s)
    }
    fn i32(&mut self) -> io::Result<i32> {
        Ok(i32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u32(&mut self) -> io::Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> io::Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins_wie_spezifikation() {
        // SAM-Spezifikation 5.3: reg2bin für 14/5.
        assert_eq!(reg2bin(0, 1, 14, 5), 4681);
        assert_eq!(reg2bin(0, 1 << 14, 14, 5), 4681);
        assert_eq!(reg2bin(0, (1 << 14) + 1, 14, 5), 585);
        assert_eq!(reg2bin(0, 1 << 29, 14, 5), 0);
        assert_eq!(bin_first(5), 4681);
        assert_eq!(bin_bot(4681, 5), 0);
        assert_eq!(bin_bot(585, 5), 0);
        assert_eq!(bin_bot(586, 5), 8);
        let v = reg2bins(0, 1 << 14, 14, 5);
        assert_eq!(v, vec![0, 1, 9, 73, 585, 4681]);
    }

    #[test]
    fn kaputter_index_gibt_code() {
        let e = Index::from_bytes(b"XYZ\x01\0\0\0\0").err().unwrap();
        assert!(e.to_string().starts_with("GCIO-I001"));
        let e = Index::from_bytes(b"BAI\x01\x01\0\0\0\x05\0\0\0")
            .err()
            .unwrap();
        assert!(e.to_string().starts_with("GCIO-I001"));
    }
}
