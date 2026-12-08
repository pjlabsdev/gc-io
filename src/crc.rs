//! CRC32 (gzip/BGZF) für ganze Blöcke.
//!
//! Auf x86-64 rechnet `crc32fast` schon mit PCLMULQDQ und ist schnell genug. Auf ARM
//! (Apple M) nutzt `crc32fast` den CRC32-Befehl in einer einzigen Kette; jeder Schritt wartet
//! auf den vorigen (3 Takte für 8 Byte). Hier laufen drei unabhängige Ketten über drei
//! gleich lange Abschnitte nebeneinander und werden danach verknüpft:
//! `crc(A‖B) = verschiebe(crc(A), |B|) ^ crc₀(B)` (CRC ist linear über GF(2)). Das
//! Verschieben um eine feste Länge ist linear in den 32 Bit des Zustands und geht deshalb
//! über vier Tabellen zu je 256 Einträgen.
//!
//! `GCIO_CRC=0` nimmt immer `crc32fast`.

// Ohne ARM werden nur Test und Rückfall gebraucht.
#![cfg_attr(not(target_arch = "aarch64"), allow(dead_code))]

use std::sync::OnceLock;

/// Reflektiertes Polynom von CRC32 (gzip).
const POLY: u32 = 0xEDB8_8320;

/// Abschnittslängen der Runden (Bytes je Kette), große zuerst.
const STUFEN: [usize; 2] = [2048, 256];

/// Zustand (roh, nicht invertiert) um ein Nullbyte weiterrechnen.
fn null_byte(mut c: u32) -> u32 {
    for _ in 0..8 {
        c = if c & 1 != 0 { (c >> 1) ^ POLY } else { c >> 1 };
    }
    c
}

/// Tabellen für "Zustand um `n` Nullbytes weiterrechnen".
struct Schieber([[u32; 256]; 4]);

impl Schieber {
    fn neu(n: usize) -> Self {
        let mut t = [[0u32; 256]; 4];
        for (k, tk) in t.iter_mut().enumerate() {
            for (b, e) in tk.iter_mut().enumerate() {
                let mut c = (b as u32) << (8 * k);
                for _ in 0..n {
                    c = null_byte(c);
                }
                *e = c;
            }
        }
        Schieber(t)
    }
    #[inline]
    fn schiebe(&self, c: u32) -> u32 {
        self.0[0][(c & 0xff) as usize]
            ^ self.0[1][((c >> 8) & 0xff) as usize]
            ^ self.0[2][((c >> 16) & 0xff) as usize]
            ^ self.0[3][(c >> 24) as usize]
    }
}

fn schieber() -> &'static [Schieber; 2] {
    static S: OnceLock<[Schieber; 2]> = OnceLock::new();
    S.get_or_init(|| [Schieber::neu(STUFEN[0]), Schieber::neu(STUFEN[1])])
}

/// Drei Ketten nebeneinander mit einer Fortsetzungsfunktion `lauf(roh, daten) -> roh`.
/// Ergebnis ist der rohe Zustand nach `d` ab Startzustand `c`.
#[inline(always)]
fn dreifach(
    mut c: u32,
    mut d: &[u8],
    lauf: impl Fn(u32, &[u8]) -> u32 + Copy,
    lauf3: impl Fn([u32; 3], [&[u8]; 3]) -> [u32; 3],
) -> u32 {
    let sch = schieber();
    for (stufe, &s) in STUFEN.iter().enumerate() {
        while d.len() >= 3 * s {
            let [a, b, e] = lauf3([c, 0, 0], [&d[..s], &d[s..2 * s], &d[2 * s..3 * s]]);
            let t = &sch[stufe];
            c = t.schiebe(t.schiebe(a) ^ b) ^ e;
            d = &d[3 * s..];
        }
    }
    lauf(c, d)
}

/// CRC32 wie gzip (`crc32fast::hash`).
pub fn crc32(d: &[u8]) -> u32 {
    #[cfg(target_arch = "aarch64")]
    {
        if d.len() >= 3 * STUFEN[1] && arm::verfuegbar() {
            // SAFETY: CRC-Befehle sind vorhanden (geprüft).
            return !dreifach(
                !0,
                d,
                |c, x| unsafe { arm::lauf(c, x) },
                |c, x| unsafe { arm::lauf3(c, x) },
            );
        }
    }
    crc32fast::hash(d)
}

#[cfg(target_arch = "aarch64")]
mod arm {
    use std::arch::aarch64 as a;
    use std::sync::OnceLock;

    pub fn verfuegbar() -> bool {
        static V: OnceLock<bool> = OnceLock::new();
        *V.get_or_init(|| {
            std::env::var("GCIO_CRC").as_deref() != Ok("0")
                && std::arch::is_aarch64_feature_detected!("crc")
        })
    }

    #[inline]
    fn wort(x: &[u8], i: usize) -> u64 {
        u64::from_le_bytes(x[i..i + 8].try_into().unwrap())
    }

    /// Roher Zustand `c` weiter über `x`.
    #[target_feature(enable = "crc")]
    pub unsafe fn lauf(mut c: u32, x: &[u8]) -> u32 {
        let mut i = 0;
        while i + 8 <= x.len() {
            c = a::__crc32d(c, wort(x, i));
            i += 8;
        }
        for &b in &x[i..] {
            c = a::__crc32b(c, b);
        }
        c
    }

    /// Drei gleich lange Abschnitte (Länge Vielfaches von 8) in unabhängigen Ketten.
    #[target_feature(enable = "crc")]
    pub unsafe fn lauf3(c: [u32; 3], x: [&[u8]; 3]) -> [u32; 3] {
        let [mut p, mut q, mut r] = c;
        let n = x[0].len();
        let mut i = 0;
        while i + 8 <= n {
            p = a::__crc32d(p, wort(x[0], i));
            q = a::__crc32d(q, wort(x[1], i));
            r = a::__crc32d(r, wort(x[2], i));
            i += 8;
        }
        [p, q, r]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Bitweise Fortsetzung (Referenz für die Verknüpfung, unabhängig vom Prozessor).
    fn lauf_soft(mut c: u32, x: &[u8]) -> u32 {
        for &b in x {
            c ^= b as u32;
            for _ in 0..8 {
                c = if c & 1 != 0 { (c >> 1) ^ POLY } else { c >> 1 };
            }
        }
        c
    }

    fn daten(n: usize) -> Vec<u8> {
        let mut x: u32 = 7;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(1103515245).wrapping_add(12345);
                (x >> 16) as u8
            })
            .collect()
    }

    /// Die Verknüpfung der drei Ketten ergibt dasselbe wie crc32fast (alle Längen um die
    /// Stufengrenzen herum).
    #[test]
    fn verknuepfung_wie_crc32fast() {
        let d = daten(20000);
        for n in [0, 1, 7, 767, 768, 769, 6143, 6144, 6145, 6912, 12345, 20000] {
            let x = &d[..n];
            let soft = !dreifach(!0, x, lauf_soft, |c, x| {
                [
                    lauf_soft(c[0], x[0]),
                    lauf_soft(c[1], x[1]),
                    lauf_soft(c[2], x[2]),
                ]
            });
            assert_eq!(soft, crc32fast::hash(x), "{n}");
            assert_eq!(crc32(x), crc32fast::hash(x), "{n}");
        }
    }
}
