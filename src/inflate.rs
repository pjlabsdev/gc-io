//! Eigener Deflate-Entpacker (RFC 1951) für ganze Puffer mit bekannter Ausgabelänge
//! (BGZF-Blöcke, CRAM-gzip). Aufbau wie bei schnellen Entpackern üblich: 64-Bit-Bitpuffer,
//! der mit einem Lesezugriff nachgefüllt wird, Haupttabellen mit 11 (Literal/Länge) bzw.
//! 8 Bit (Abstand) und Untertabellen für längere Codes, Kopien in 8-Byte-Schritten.
//!
//! Die Ausgabe ist durch das Format festgelegt; der Entpacker ändert also nichts am Ergebnis,
//! nur am Tempo. `GCIO_INFLATE=0` schaltet auf den bisherigen Weg (zlib-rs) zurück.

use std::sync::OnceLock;

const LITLEN_BITS: u32 = 11;
const DIST_BITS: u32 = 8;
const PRE_BITS: u32 = 7;

// Eintrag (u32): Bits 0..8 zu verbrauchende Bits (Code + Zusatzbits), 8..12 Codelänge,
// 12 Blockende, 13 Untertabelle, 14 ungültig, 16..31 Wert (Basislänge/-abstand,
// Untertabellen-Start), 31 Literal. Der Zusatzwert ist `(buf & maske(gesamt)) >> codelänge`.
const F_LIT: u32 = 1 << 31;
const F_EOB: u32 = 1 << 12;
const F_SUB: u32 = 1 << 13;
const F_BAD: u32 = 1 << 14;

const LEN_BASE: [u16; 29] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131,
    163, 195, 227, 258,
];
const LEN_EXTRA: [u8; 29] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];
const DIST_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
    2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
];
const DIST_EXTRA: [u8; 30] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13,
    13,
];
const PRE_ORDER: [usize; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];

#[derive(Debug, PartialEq, Eq)]
pub enum Fehler {
    Daten,
    Laenge,
}

#[derive(Clone, Copy)]
enum Art {
    LitLen,
    Dist,
    Pre,
}

fn eintrag(art: Art, sym: usize, len: u32) -> u32 {
    let c = len << 8 | len;
    match art {
        Art::LitLen => {
            if sym < 256 {
                F_LIT | (sym as u32) << 16 | c
            } else if sym == 256 {
                F_EOB | c
            } else if sym < 286 {
                let i = sym - 257;
                ((LEN_BASE[i] as u32) << 16) | (c + LEN_EXTRA[i] as u32)
            } else {
                F_BAD | c
            }
        }
        Art::Dist => {
            if sym < 30 {
                ((DIST_BASE[sym] as u32) << 16) | (c + DIST_EXTRA[sym] as u32)
            } else {
                F_BAD | c
            }
        }
        Art::Pre => (sym as u32) << 16 | c,
    }
}

/// Baut eine Tabelle aus Codelängen. `None` bei übervollem Code.
fn baue(lens: &[u8], tb: u32, art: Art, tab: &mut Vec<u32>) -> Option<()> {
    let mut count = [0u16; 16];
    for &l in lens {
        count[l as usize & 15] += 1;
    }
    count[0] = 0;
    // Übervoll prüfen
    let mut left: i32 = 1;
    for c in count.iter().skip(1) {
        left <<= 1;
        left -= *c as i32;
        if left < 0 {
            return None;
        }
    }
    // Symbole nach (Länge, Symbol) sortieren (Zählsortierung) und kanonische Codes vergeben.
    let mut offs = [0u16; 16];
    for l in 1..15 {
        offs[l + 1] = offs[l] + count[l];
    }
    let total = (offs[15] + count[15]) as usize;
    let mut sorted = [0u16; 320];
    for (sym, &l) in lens.iter().enumerate() {
        if l != 0 {
            sorted[offs[l as usize] as usize] = sym as u16;
            offs[l as usize] += 1;
        }
    }
    // Pro sortiertem Eintrag: umgedrehter Code und Länge.
    let mut rv = [0u32; 320];
    let mut ln = [0u8; 320];
    {
        let mut code = 0u32;
        let mut j = 0usize;
        for l in 1..16u32 {
            for _ in 0..count[l as usize] {
                rv[j] = code.reverse_bits() >> (32 - l);
                ln[j] = l as u8;
                code += 1;
                j += 1;
            }
            code <<= 1;
        }
    }
    let size = 1usize << tb;
    tab.clear();
    tab.resize(size, F_BAD);
    // Kurze Codes (≤ tb): Tabelle mit wachsender Breite füllen und jeweils verdoppeln
    // (zusammenhängende Kopien statt verstreuter Schreibzugriffe).
    let mut i = 0;
    let mut cur = 2usize;
    for l in 1..=tb {
        while i < total && ln[i] as u32 == l {
            tab[rv[i] as usize] = eintrag(art, sorted[i] as usize, l);
            i += 1;
        }
        if l < tb {
            tab.copy_within(0..cur, cur);
            cur <<= 1;
        }
    }
    while i < total {
        let l = ln[i] as u32;
        let rev = rv[i];
        // Längere Codes: alle mit gleichem Präfix (untere tb Bits) liegen hintereinander.
        let prefix = (rev as usize) & (size - 1);
        let mut j = i + 1;
        let mut maxl = l;
        while j < total && (rv[j] as usize) & (size - 1) == prefix {
            maxl = maxl.max(ln[j] as u32);
            j += 1;
        }
        let sb = maxl - tb;
        let base = tab.len();
        tab.resize(base + (1 << sb), F_BAD);
        tab[prefix] = F_SUB | (base as u32) << 16 | sb << 8 | tb;
        for x in i..j {
            let l2 = ln[x] as u32;
            let e = eintrag(art, sorted[x] as usize, l2);
            let mut k = (rv[x] >> tb) as usize;
            while k < 1 << sb {
                tab[base + k] = e;
                k += 1 << (l2 - tb);
            }
        }
        i = j;
    }
    Some(())
}

struct Bits<'a> {
    d: &'a [u8],
    p: usize,
    buf: u64,
    n: u32,
    /// Nullbytes, die hinter dem Ende eingeschoben wurden.
    over: usize,
}

impl<'a> Bits<'a> {
    #[inline(always)]
    fn refill(&mut self) {
        if self.p + 8 <= self.d.len() {
            let w = u64::from_le_bytes(self.d[self.p..self.p + 8].try_into().unwrap());
            self.buf |= w << self.n;
            self.p += ((63 - self.n) >> 3) as usize;
            self.n |= 56;
        } else {
            while self.n <= 56 {
                let b = if self.p < self.d.len() {
                    self.d[self.p]
                } else {
                    self.over += 1;
                    0
                };
                self.p += 1;
                self.buf |= (b as u64) << self.n;
                self.n += 8;
            }
        }
    }
    #[inline(always)]
    fn take(&mut self, k: u32) -> u32 {
        let v = (self.buf & ((1u64 << k) - 1)) as u32;
        self.buf >>= k;
        self.n -= k;
        v
    }
    #[inline(always)]
    fn drop_bits(&mut self, k: u32) {
        self.buf >>= k;
        self.n -= k;
    }
}

struct Fest {
    lit: Vec<u32>,
    dist: Vec<u32>,
}

fn fest() -> &'static Fest {
    static F: OnceLock<Fest> = OnceLock::new();
    F.get_or_init(|| {
        let mut l = [0u8; 288];
        l[..144].fill(8);
        l[144..256].fill(9);
        l[256..280].fill(7);
        l[280..].fill(8);
        let mut lit = Vec::new();
        baue(&l, LITLEN_BITS, Art::LitLen, &mut lit).unwrap();
        let mut dist = Vec::new();
        baue(&[5u8; 32], DIST_BITS, Art::Dist, &mut dist).unwrap();
        Fest { lit, dist }
    })
}

/// Arbeitsspeicher für wiederholtes Entpacken (Tabellen werden wiederverwendet).
#[derive(Default)]
pub struct Inflater {
    lit: Vec<u32>,
    dist: Vec<u32>,
    pre: Vec<u32>,
}

#[inline(always)]
fn nachschlagen(tab: &[u32], b: &mut Bits, tb: u32) -> u32 {
    let mut e = tab[(b.buf & ((1u64 << tb) - 1)) as usize];
    if e & F_SUB != 0 {
        let sb = (e >> 8) & 15;
        let idx = ((e >> 16) & 0x7fff) as usize + ((b.buf >> tb) & ((1u64 << sb) - 1)) as usize;
        e = tab[idx];
    }
    e
}

/// Basiswert plus Zusatzbits eines Längen-/Abstandseintrags (vor dem Verbrauchen).
#[inline(always)]
fn wert(e: u32, buf: u64) -> usize {
    ((e >> 16) & 0x7fff) as usize + ((buf & ((1u64 << (e & 0xff)) - 1)) >> ((e >> 8) & 15)) as usize
}

impl Inflater {
    pub fn new() -> Self {
        Self::default()
    }

    /// Entpackt `src` (roher Deflate-Strom) nach `out`; `out.len()` ist die erwartete Länge.
    /// Gibt die Zahl der verbrauchten Eingangsbytes zurück.
    pub fn inflate(&mut self, src: &[u8], out: &mut [u8]) -> Result<usize, Fehler> {
        let mut b = Bits {
            d: src,
            p: 0,
            buf: 0,
            n: 0,
            over: 0,
        };
        let mut o = 0usize;
        let olen = out.len();
        loop {
            b.refill();
            let last = b.take(1);
            let typ = b.take(2);
            match typ {
                0 => {
                    // Gespeichert: auf Bytegrenze, LEN/NLEN.
                    let r = b.n & 7;
                    b.drop_bits(r);
                    let mut pos = b.p - (b.n / 8) as usize;
                    if pos + 4 > src.len() {
                        return Err(Fehler::Daten);
                    }
                    let len = u16::from_le_bytes([src[pos], src[pos + 1]]) as usize;
                    let nlen = u16::from_le_bytes([src[pos + 2], src[pos + 3]]) as usize;
                    if len != !nlen & 0xffff {
                        return Err(Fehler::Daten);
                    }
                    pos += 4;
                    if pos + len > src.len() || o + len > olen {
                        return Err(Fehler::Laenge);
                    }
                    out[o..o + len].copy_from_slice(&src[pos..pos + len]);
                    o += len;
                    b = Bits {
                        d: src,
                        p: pos + len,
                        buf: 0,
                        n: 0,
                        over: 0,
                    };
                }
                1 | 2 => {
                    let (lit, dist): (&[u32], &[u32]) = if typ == 1 {
                        let f = fest();
                        (&f.lit, &f.dist)
                    } else {
                        self.dynamisch(&mut b)?;
                        (&self.lit, &self.dist)
                    };
                    o = block(&mut b, lit, dist, out, o)?;
                }
                _ => return Err(Fehler::Daten),
            }
            if last == 1 {
                break;
            }
        }
        // Mehr als die eingeschobenen Füllbits gelesen?
        let used = b.p - (b.n / 8) as usize;
        if used > src.len() {
            return Err(Fehler::Daten);
        }
        if o != olen {
            return Err(Fehler::Laenge);
        }
        Ok(used)
    }

    fn dynamisch(&mut self, b: &mut Bits) -> Result<(), Fehler> {
        b.refill();
        let hlit = b.take(5) as usize + 257;
        let hdist = b.take(5) as usize + 1;
        let hclen = b.take(4) as usize + 4;
        if hlit > 286 || hdist > 30 {
            return Err(Fehler::Daten);
        }
        let mut pl = [0u8; 19];
        for &k in PRE_ORDER.iter().take(hclen) {
            b.refill();
            pl[k] = b.take(3) as u8;
        }
        baue(&pl, PRE_BITS, Art::Pre, &mut self.pre).ok_or(Fehler::Daten)?;
        let mut lens = [0u8; 286 + 30];
        let n = hlit + hdist;
        let mut i = 0;
        while i < n {
            b.refill();
            let e = self.pre[(b.buf & ((1 << PRE_BITS) - 1)) as usize];
            if e & F_BAD != 0 {
                return Err(Fehler::Daten);
            }
            b.drop_bits(e & 0xff);
            let sym = e >> 16;
            match sym {
                0..=15 => {
                    lens[i] = sym as u8;
                    i += 1;
                }
                16 => {
                    if i == 0 {
                        return Err(Fehler::Daten);
                    }
                    let r = 3 + b.take(2) as usize;
                    let v = lens[i - 1];
                    if i + r > n {
                        return Err(Fehler::Daten);
                    }
                    lens[i..i + r].fill(v);
                    i += r;
                }
                17 | 18 => {
                    let r = if sym == 17 {
                        3 + b.take(3)
                    } else {
                        11 + b.take(7)
                    } as usize;
                    if i + r > n {
                        return Err(Fehler::Daten);
                    }
                    lens[i..i + r].fill(0);
                    i += r;
                }
                _ => return Err(Fehler::Daten),
            }
        }
        if lens[256] == 0 {
            return Err(Fehler::Daten);
        }
        baue(&lens[..hlit], LITLEN_BITS, Art::LitLen, &mut self.lit).ok_or(Fehler::Daten)?;
        baue(&lens[hlit..n], DIST_BITS, Art::Dist, &mut self.dist).ok_or(Fehler::Daten)?;
        Ok(())
    }
}

/// Reserve hinter der Schreibstelle, die der schnelle Weg braucht: längste Kopie (258) plus
/// Überschreiben in 8-Byte-Schritten (mindestens 40 Bytes) plus zwei Literale.
const RESERVE_OUT: usize = 258 + 40 + 2;
/// Reserve im Eingang: zwei Nachfüllungen je Runde lesen je 8 Bytes.
const RESERVE_IN: usize = 16;

fn block(
    b: &mut Bits,
    lit: &[u32],
    dist: &[u32],
    out: &mut [u8],
    o: usize,
) -> Result<usize, Fehler> {
    match schnell_wahl(b, lit, dist, out, o)? {
        Ok(o) => Ok(o),
        Err(o) => langsam(b, lit, dist, out, o),
    }
}

type Schnell = Result<Result<usize, usize>, Fehler>;

/// Wählt zur Laufzeit die Fassung mit BMI2 (Schiebebefehle ohne Flags), wenn vorhanden.
#[inline(always)]
fn schnell_wahl(b: &mut Bits, lit: &[u32], dist: &[u32], out: &mut [u8], o: usize) -> Schnell {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("bmi2") {
        // SAFETY: BMI2 ist vorhanden.
        return unsafe { schnell_bmi2(b, lit, dist, out, o) };
    }
    schnell_eigen(b, lit, dist, out, o)
}

/// Eigene, nicht eingebettete Fassung: in `inflate` eingebettet fehlen dem Compiler die
/// Register (auf ARM lag der Ausgabezeiger je Literal auf dem Stapel).
#[inline(never)]
fn schnell_eigen(b: &mut Bits, lit: &[u32], dist: &[u32], out: &mut [u8], o: usize) -> Schnell {
    schnell(b, lit, dist, out, o)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
unsafe fn schnell_bmi2(
    b: &mut Bits,
    lit: &[u32],
    dist: &[u32],
    out: &mut [u8],
    o: usize,
) -> Schnell {
    schnell(b, lit, dist, out, o)
}

/// Schneller Weg ohne Grenzprüfungen im Inneren. Läuft, solange Eingang und Ausgabe die
/// Reserven haben; `Ok(Err(o))` heißt: Reserve erreicht, mit dem sicheren Weg weiter.
#[inline(always)]
fn schnell(b: &mut Bits, lit: &[u32], dist: &[u32], out: &mut [u8], o: usize) -> Schnell {
    let olen = out.len();
    let src = b.d;
    if src.len() < RESERVE_IN || olen < RESERVE_OUT {
        return Ok(Err(o));
    }
    let lm = (1u64 << LITLEN_BITS) - 1;
    let dm = (1u64 << DIST_BITS) - 1;
    assert!(lit.len() >= 1 << LITLEN_BITS && dist.len() >= 1 << DIST_BITS);
    if b.p > src.len() - RESERVE_IN || o > olen - RESERVE_OUT {
        return Ok(Err(o));
    }
    // Zeiger statt Indizes: weniger lebende Werte im Inneren, damit auf x86 (16 Register)
    // nichts auf den Stapel ausweicht.
    let o0 = out.as_mut_ptr();
    let s0 = src.as_ptr();
    let lp = lit.as_ptr();
    let dp = dist.as_ptr();
    let (mut buf, mut n) = (b.buf, b.n);
    // SAFETY: Je Runde höchstens zwei Nachfüllungen; ip <= in_end vor der ersten lässt für
    // beide 8 lesbare Bytes. op <= out_end garantiert RESERVE_OUT schreibbare Bytes.
    // Tabellenindizes sind durch die Masken bzw. den Tabellenaufbau begrenzt.
    unsafe {
        let in_end = s0.add(src.len() - RESERVE_IN);
        let out_end = o0.add(olen - RESERVE_OUT);
        let mut ip = s0.add(b.p);
        let mut op = o0.add(o);
        macro_rules! fertig {
            ($r:expr) => {{
                b.buf = buf;
                b.n = n;
                b.p = ip.offset_from(s0) as usize;
                return $r(op.offset_from(o0) as usize);
            }};
        }
        macro_rules! nachfuellen {
            () => {{
                let w = (ip as *const u64).read_unaligned().to_le();
                buf |= w << n;
                ip = ip.add(((63 - n) >> 3) as usize);
                n |= 56;
            }};
        }
        // Verbrauchen vor dem Prüfen der Art (wie libdeflate): Die Bits eines Eintrags werden
        // sofort entfernt, `alt` hält den Puffer davor für die Zusatzbits. Bitbudget nach dem
        // Nachfüllen ≥ 56: drei Haupttabellen-Literale (33) plus Vorabeintrag (11) passen.
        macro_rules! nimm {
            ($e:expr) => {{
                buf >>= $e & 63;
                n -= $e & 0xff;
            }};
        }
        nachfuellen!();
        let mut e = *lp.add((buf & lm) as usize);
        while ip <= in_end && op <= out_end {
            nachfuellen!();
            let mut alt = buf;
            nimm!(e);
            if e & F_LIT != 0 {
                let l = e >> 16;
                e = *lp.add((buf & lm) as usize);
                alt = buf;
                nimm!(e);
                *op = l as u8;
                op = op.add(1);
                if e & F_LIT != 0 {
                    let l = e >> 16;
                    e = *lp.add((buf & lm) as usize);
                    alt = buf;
                    nimm!(e);
                    *op = l as u8;
                    op = op.add(1);
                    if e & F_LIT != 0 {
                        let l = e >> 16;
                        e = *lp.add((buf & lm) as usize);
                        *op = l as u8;
                        op = op.add(1);
                        continue;
                    }
                }
            }
            // `e` ist verbraucht und kein Haupttabellen-Literal.
            if e & (F_SUB | F_EOB | F_BAD) != 0 {
                if e & F_SUB != 0 {
                    // Untertabellen-Einträge tragen die volle Codelänge: vom Puffer vor dem
                    // Zeiger aus nachschlagen und verbrauchen.
                    n += e & 0xff;
                    let s = *lp.add(
                        ((e >> 16) & 0x7fff) as usize
                            + ((alt >> LITLEN_BITS) & ((1u64 << ((e >> 8) & 15)) - 1)) as usize,
                    );
                    buf = alt;
                    e = s;
                    nimm!(e);
                    if e & F_LIT != 0 {
                        let l = e >> 16;
                        e = *lp.add((buf & lm) as usize);
                        *op = l as u8;
                        op = op.add(1);
                        continue;
                    }
                    if e & (F_EOB | F_BAD) != 0 {
                        if e & F_BAD != 0 {
                            return Err(Fehler::Daten);
                        }
                        fertig!(|x| Ok(Ok(x)));
                    }
                } else if e & F_BAD != 0 {
                    return Err(Fehler::Daten);
                } else {
                    fertig!(|x| Ok(Ok(x)));
                }
            }
            let len = wert(e, alt);
            nachfuellen!();
            let mut d = *dp.add((buf & dm) as usize);
            if d & F_SUB != 0 {
                d = *dp.add(
                    ((d >> 16) & 0x7fff) as usize
                        + ((buf >> DIST_BITS) & ((1u64 << ((d >> 8) & 15)) - 1)) as usize,
                );
            }
            if d & F_BAD != 0 {
                return Err(Fehler::Daten);
            }
            let dst = wert(d, buf);
            nimm!(d);
            if dst > op.offset_from(o0) as usize {
                return Err(Fehler::Daten);
            }
            e = *lp.add((buf & lm) as usize);
            let mut s = op.sub(dst) as *const u8;
            let mut t = op;
            let end = t.add(len);
            if dst >= 8 {
                // Jeder 8-Byte-Schritt liest nur bereits Geschriebenes. Die ersten 40 Bytes
                // ohne Prüfung (die meisten Treffer sind kürzer); die Reserve deckt das ab.
                macro_rules! wort {
                    () => {
                        (t as *mut u64).write_unaligned((s as *const u64).read_unaligned());
                        s = s.add(8);
                        t = t.add(8);
                    };
                }
                wort!();
                wort!();
                wort!();
                wort!();
                wort!();
                while t < end {
                    (t as *mut u64).write_unaligned((s as *const u64).read_unaligned());
                    s = s.add(8);
                    t = t.add(8);
                }
            } else if dst == 1 {
                let v = u64::from_ne_bytes([*s; 8]);
                while t < end {
                    (t as *mut u64).write_unaligned(v);
                    t = t.add(8);
                }
            } else {
                // Abstand 2..7 (z. B. "0|0\t" in Genotyp-Spalten, Abstand 4): erst in Schritten
                // des Abstands Wörter schreiben, bis 8 Bytes ab `op` stimmen (jeder Schritt macht
                // `dst` Bytes richtig). Dieses Wort wiederholt sich im Abstand `schritt` (größtes
                // Vielfaches der Periode bis 8): danach nur noch Schreiben aus dem Register, ohne
                // Lesen (Lesen knapp hinter dem Schreiben bremst über gescheiterte Weiterleitung).
                // Vorher Byte für Byte: 1000G chr22 entpacken mit 1 Faden 3x langsamer als htslib.
                let t0 = t;
                while t < t0.add(8) {
                    (t as *mut u64).write_unaligned((s as *const u64).read_unaligned());
                    s = s.add(dst);
                    t = t.add(dst);
                }
                let v = (t0 as *const u64).read_unaligned();
                // 8 / dst * dst ohne Division (die kostete auf chr22 ~10 % der Zeit)
                let schritt = [8usize, 8, 8, 6, 8, 5, 6, 7][dst];
                t = t0;
                while t < end {
                    (t as *mut u64).write_unaligned(v);
                    t = t.add(schritt);
                }
            }
            op = end;
        }
        fertig!(|x| Ok(Err(x)));
    }
}

fn langsam(
    b: &mut Bits,
    lit: &[u32],
    dist: &[u32],
    out: &mut [u8],
    mut o: usize,
) -> Result<usize, Fehler> {
    let olen = out.len();
    loop {
        b.refill();
        let e = nachschlagen(lit, b, LITLEN_BITS);
        if e & F_BAD != 0 {
            return Err(Fehler::Daten);
        }
        if e & F_LIT != 0 {
            b.drop_bits(e & 0xff);
            if o >= olen {
                return Err(Fehler::Laenge);
            }
            out[o] = (e >> 16) as u8;
            o += 1;
            continue;
        }
        if e & F_EOB != 0 {
            b.drop_bits(e & 0xff);
            return Ok(o);
        }
        let len = wert(e, b.buf);
        b.drop_bits(e & 0xff);
        let d = nachschlagen(dist, b, DIST_BITS);
        if d & F_BAD != 0 {
            return Err(Fehler::Daten);
        }
        let dst = wert(d, b.buf);
        b.drop_bits(d & 0xff);
        if dst > o || o + len > olen {
            return Err(if dst > o {
                Fehler::Daten
            } else {
                Fehler::Laenge
            });
        }
        kopie(out, o, dst, len);
        o += len;
    }
}

#[inline(always)]
fn kopie(out: &mut [u8], o: usize, dst: usize, len: usize) {
    let s = o - dst;
    if dst >= len {
        out.copy_within(s..s + len, o);
    } else if dst == 1 {
        let v = out[s];
        out[o..o + len].fill(v);
    } else if dst >= 8 {
        // Überlappend, aber jeder 8-Byte-Schritt liest nur schon Geschriebenes.
        let mut k = 0;
        while k + 8 <= len {
            out.copy_within(s + k..s + k + 8, o + k);
            k += 8;
        }
        while k < len {
            out[o + k] = out[s + k];
            k += 1;
        }
    } else {
        // Abstand 2..7: Das erste Stück der Länge `dst` ist schon da; jedes kopierte Stück
        // verdoppelt die nutzbare Periode (Vielfaches von `dst`). Vorher Byte für Byte, auf
        // 1000G chr22 rund 12 % der Entpackzeit (Blockenden laufen hier, nicht im schnellen Weg).
        let mut k = 0;
        let mut p = dst;
        while k < len {
            let c = p.min(len - k);
            out.copy_within(s..s + c, o + k);
            k += c;
            p += c;
        }
    }
}

/// Ein gzip-Glied mit bekannter Ausgabelänge entpacken (CRAM-Blöcke). `None`, wenn der
/// Strom nicht genau ein gültiges Glied dieser Länge ist; dann nimmt der Aufrufer den
/// allgemeinen Weg.
pub fn gunzip_bekannt(d: &[u8], len: usize) -> Option<Vec<u8>> {
    if d.len() < 18 || d[0] != 0x1f || d[1] != 0x8b || d[2] != 8 {
        return None;
    }
    let flg = d[3];
    let mut p = 10usize;
    if flg & 4 != 0 {
        let x = u16::from_le_bytes([*d.get(p)?, *d.get(p + 1)?]) as usize;
        p += 2 + x;
    }
    for bit in [8u8, 16] {
        if flg & bit != 0 {
            p += d.get(p..)?.iter().position(|&c| c == 0)? + 1;
        }
    }
    if flg & 2 != 0 {
        p += 2;
    }
    let n = d.len();
    if p + 8 > n {
        return None;
    }
    let crc = u32::from_le_bytes(d[n - 8..n - 4].try_into().ok()?);
    let isize = u32::from_le_bytes(d[n - 4..].try_into().ok()?);
    if isize != len as u32 {
        return None;
    }
    let mut out = vec![0u8; len];
    let used = Inflater::new().inflate(&d[p..n - 8], &mut out).ok()?;
    (used == n - 8 - p && crc32fast::hash(&out) == crc).then_some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{write::DeflateEncoder, Compression};
    use std::io::Write;

    fn pack(d: &[u8], lvl: u32) -> Vec<u8> {
        let mut e = DeflateEncoder::new(Vec::new(), Compression::new(lvl));
        e.write_all(d).unwrap();
        e.finish().unwrap()
    }

    fn daten() -> Vec<Vec<u8>> {
        let mut v = vec![Vec::new(), b"a".to_vec(), vec![7u8; 70000]];
        let mut x: u32 = 1;
        let mut r = Vec::new();
        for _ in 0..65536 {
            x = x.wrapping_mul(1103515245).wrapping_add(12345);
            r.push((x >> 16) as u8);
        }
        v.push(r.clone());
        let mut t = Vec::new();
        for i in 0..5000 {
            t.extend_from_slice(
                format!("chr1\t{}\t.\tA\tC\t50\tPASS\tDP={}\n", i * 37, i % 97).as_bytes(),
            );
        }
        v.push(t);
        // Wenig Symbole, kurze Wiederholungen
        v.push((0..60000).map(|i| b"ACGT"[(i * i / 7) % 4]).collect());
        // Lange Treffer mit Abstand 2..7 (Genotyp-Spalten wie 1000G), dazwischen Störungen
        let mut g = Vec::new();
        for p in 2..8usize {
            for rep in 0..40 {
                for j in 0..(300 + rep * 13) {
                    g.push(b"0|0\t1|1\t"[j % p] ^ if j % 997 == 996 { 1 } else { 0 });
                }
            }
        }
        v.push(g);
        v
    }

    #[test]
    fn wie_zlib_alle_stufen() {
        let mut inf = Inflater::new();
        for d in daten() {
            for lvl in [0, 1, 6, 9] {
                let c = pack(&d, lvl);
                let mut out = vec![0u8; d.len()];
                inf.inflate(&c, &mut out)
                    .unwrap_or_else(|e| panic!("{e:?} Stufe {lvl} Länge {}", d.len()));
                assert!(out == d, "Stufe {lvl}, Länge {}", d.len());
            }
        }
    }

    #[test]
    fn gzip_glied() {
        use flate2::write::GzEncoder;
        for d in daten() {
            let mut e = GzEncoder::new(Vec::new(), Compression::new(6));
            e.write_all(&d).unwrap();
            let mut g = e.finish().unwrap();
            assert_eq!(gunzip_bekannt(&g, d.len()).as_deref(), Some(&d[..]));
            assert!(gunzip_bekannt(&g, d.len() + 1).is_none());
            // Zwei Glieder: allgemeiner Weg nötig.
            let g2 = [g.clone(), g.clone()].concat();
            assert!(gunzip_bekannt(&g2, 2 * d.len()).is_none());
            let k = g.len() - 9;
            g[k] ^= 0x10;
            assert!(gunzip_bekannt(&g, d.len()).is_none_or(|o| o == d));
        }
    }

    #[test]
    fn falsche_laenge_und_kaputte_daten() {
        let mut inf = Inflater::new();
        let d = daten().pop().unwrap();
        let c = pack(&d, 6);
        let mut out = vec![0u8; d.len() - 1];
        assert!(inf.inflate(&c, &mut out).is_err());
        let mut out = vec![0u8; d.len() + 1];
        assert!(inf.inflate(&c, &mut out).is_err());
    }

    /// Kaputte Ströme: nie Absturz; und wo zlib-rs genau die erwartete Länge sauber
    /// entpackt, muss der eigene Weg dasselbe liefern (und umgekehrt).
    #[test]
    fn kaputte_daten_wie_zlib() {
        use flate2::{Decompress, FlushDecompress, Status};
        let n: usize = std::env::var("GCIO_FUZZ_N")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(300);
        let mut inf = Inflater::new();
        let mut x: u64 = 0x1234_5678;
        for d in daten().into_iter().filter(|d| !d.is_empty()) {
            for lvl in [1, 9] {
                let c = pack(&d, lvl);
                for k in 0..n {
                    let mut e = c.clone();
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    let p = (x as usize) % e.len();
                    e[p] ^= 1 << (k % 8);
                    if k % 7 == 0 {
                        e.truncate(p);
                    }
                    let mut a = vec![0u8; d.len()];
                    let ra = inf.inflate(&e, &mut a);
                    let mut z = Decompress::new(false);
                    let mut b = vec![0u8; d.len()];
                    let rz = z.decompress(&e, &mut b, FlushDecompress::Finish);
                    let z_ok =
                        matches!(rz, Ok(Status::StreamEnd)) && z.total_out() as usize == d.len();
                    if z_ok {
                        assert!(ra.is_ok() && a == b, "zlib ok, eigen {ra:?} (k {k})");
                    }
                    if ra.is_ok() {
                        // zlib darf nur an der festen Ausgabelänge scheitern (Puffer voll).
                        assert!(
                            a[..z.total_out() as usize] == b[..z.total_out() as usize],
                            "k {k}"
                        );
                    }
                }
            }
        }
    }
}
