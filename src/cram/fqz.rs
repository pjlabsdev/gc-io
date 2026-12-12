//! fqzcomp_qual (CRAM 3.1, Methode 7), Dekodierung wie htscodecs 1.6.

use std::io;

use super::arith::{self, dec, Model, Rc};
use super::rans16::var_u32;
use crate::fehler::{fehler, Code};

const FQZ_VERS: u8 = 5;
const CTX_SIZE: usize = 1 << 16;
const QMAX: usize = 256;

const GFLAG_MULTI_PARAM: u8 = 1;
const GFLAG_HAVE_STAB: u8 = 2;
const GFLAG_DO_REV: u8 = 4;

const PFLAG_DO_DEDUP: u8 = 2;
const PFLAG_DO_LEN: u8 = 4;
const PFLAG_DO_SEL: u8 = 8;
const PFLAG_HAVE_QMAP: u8 = 16;
const PFLAG_HAVE_PTAB: u8 = 32;
const PFLAG_HAVE_DTAB: u8 = 64;
const PFLAG_HAVE_QTAB: u8 = 128;

fn kaputt(was: &str) -> io::Error {
    fehler(Code::R001, format!("fqzcomp: {was}"))
}

/// read_array: zweistufige Lauflängen-Kodierung; liefert verbrauchte Bytes.
fn read_array(inp: &[u8], array: &mut [u32]) -> io::Result<usize> {
    let size = array.len().min(1024);
    let mut r = [0u8; 1024];
    let (mut i, mut j, mut z) = (0usize, 0usize, 0usize);
    let mut last: i32 = -1;
    while z < size && i < inp.len() {
        let run = inp[i];
        r[j] = run;
        j += 1;
        z += run as usize;
        if run as i32 == last {
            if i + 1 >= inp.len() {
                return Err(kaputt("Tabelle abgeschnitten"));
            }
            i += 1;
            let mut copy = inp[i] as usize;
            z += run as usize * copy;
            while copy > 0 && z <= size && j < 1024 {
                copy -= 1;
                r[j] = run;
                j += 1;
            }
        }
        if j >= 1024 {
            return Err(kaputt("Tabelle zu lang"));
        }
        last = run as i32;
        i += 1;
    }
    let nb = i;
    let r_max = j;
    let (mut v, mut j, mut z) = (0u32, 0usize, 0usize);
    while j < size {
        let mut run_len = 0usize;
        if z >= r_max {
            return Err(kaputt("Tabelle unvollständig"));
        }
        let mut part;
        loop {
            part = r[z];
            z += 1;
            run_len += part as usize;
            if !(part == 255 && z < r_max) {
                break;
            }
        }
        if part == 255 {
            return Err(kaputt("Tabelle unvollständig"));
        }
        while run_len > 0 && j < size {
            run_len -= 1;
            array[j] = v;
            j += 1;
        }
        v += 1;
    }
    Ok(nb)
}

struct Param {
    context: u16,
    do_sel: bool,
    do_dedup: bool,
    fixed_len: bool,
    max_sym: u32,
    qshift: u32,
    qloc: u32,
    sloc: u32,
    qmask: u32,
    qmap: [u32; 256],
    qtab: [u32; 256],
    ptab: [u32; 1024],
    dtab: [u32; 256],
}

fn read_param(inp: &[u8]) -> io::Result<(Param, usize)> {
    if inp.len() < 7 {
        return Err(kaputt("Parameter zu kurz"));
    }
    let mut k = 0;
    let context = inp[0] as u16 | (inp[1] as u16) << 8;
    k += 2;
    let pflags = inp[k];
    k += 1;
    let max_sym = inp[k] as u32;
    k += 1;
    let qbits = (inp[k] >> 4) as u32;
    let qshift = (inp[k] & 15) as u32;
    k += 1;
    let qloc = (inp[k] >> 4) as u32;
    let sloc = (inp[k] & 15) as u32;
    k += 1;
    let ploc = (inp[k] >> 4) as u32;
    let dloc = (inp[k] & 15) as u32;
    k += 1;
    let mut p = Param {
        context,
        do_sel: pflags & PFLAG_DO_SEL != 0,
        do_dedup: pflags & PFLAG_DO_DEDUP != 0,
        fixed_len: pflags & PFLAG_DO_LEN != 0,
        max_sym,
        qshift,
        qloc,
        sloc,
        qmask: (1u32 << qbits).wrapping_sub(1),
        qmap: [0; 256],
        qtab: [0; 256],
        ptab: [0; 1024],
        dtab: [0; 256],
    };
    if pflags & PFLAG_HAVE_QMAP != 0 {
        p.qmap = [i32::MAX as u32; 256];
        if k + max_sym as usize > inp.len() {
            return Err(kaputt("qmap abgeschnitten"));
        }
        for (q, &b) in p.qmap.iter_mut().zip(&inp[k..k + max_sym as usize]) {
            *q = b as u32;
        }
        k += max_sym as usize;
    } else {
        for (i, q) in p.qmap.iter_mut().enumerate() {
            *q = i as u32;
        }
    }
    if qbits != 0 {
        if pflags & PFLAG_HAVE_QTAB != 0 {
            k += read_array(&inp[k..], &mut p.qtab)?;
        } else {
            for (i, q) in p.qtab.iter_mut().enumerate() {
                *q = i as u32;
            }
        }
    }
    if pflags & PFLAG_HAVE_PTAB != 0 {
        k += read_array(&inp[k..], &mut p.ptab)?;
    }
    if pflags & PFLAG_HAVE_DTAB != 0 {
        k += read_array(&inp[k..], &mut p.dtab)?;
    }
    for v in p.ptab.iter_mut() {
        *v = v.wrapping_shl(ploc);
    }
    for v in p.dtab.iter_mut() {
        *v = v.wrapping_shl(dloc);
    }
    Ok((p, k))
}

/// Qualitätsmodelle je Kontext; erst beim ersten Gebrauch belegt (gleiches Ergebnis wie
/// das vollständige Vorbelegen in htscodecs, aber ohne 68 MB je Block).
struct QualModels {
    f: Vec<(u16, u16)>,
    tot: Vec<u32>,
    bereit: Vec<bool>,
    max_sym: usize,
}

impl QualModels {
    const W: usize = QMAX + 3;
    fn new(max_sym: usize) -> Self {
        QualModels {
            f: vec![(0, 0); CTX_SIZE * Self::W],
            tot: vec![0; CTX_SIZE],
            bereit: vec![false; CTX_SIZE],
            max_sym,
        }
    }
    /// Für den nächsten Block bereitmachen: nur die Bereit-Marken zurücksetzen; `init` belegt
    /// jedes Modell beim ersten Gebrauch vollständig neu, alte Inhalte wirken also nicht nach.
    fn zuruecksetzen(&mut self, max_sym: usize) {
        self.bereit.fill(false);
        self.max_sym = max_sym;
    }

    #[inline]
    fn decode(&mut self, ctx: usize, rc: &mut Rc) -> io::Result<u16> {
        let f = &mut self.f[ctx * Self::W..(ctx + 1) * Self::W];
        if !self.bereit[ctx] {
            self.tot[ctx] = arith::init(f, self.max_sym);
            self.bereit[ctx] = true;
        }
        dec(f, &mut self.tot[ctx], rc)
    }
}

thread_local! {
    static MODELLE: std::cell::RefCell<Option<QualModels>> = const { std::cell::RefCell::new(None) };
}

pub fn uncompress(d: &[u8]) -> io::Result<Vec<u8>> {
    let mut k = 0usize;
    let len = var_u32(d, &mut k) as usize;
    // Globale Parameter
    let g = d.get(k..).unwrap_or(&[]);
    if g.len() < 10 {
        return Err(kaputt("Kopf zu kurz"));
    }
    let mut gi = 0;
    if g[gi] != FQZ_VERS {
        return Err(kaputt("unbekannte Version"));
    }
    gi += 1;
    let gflags = g[gi];
    gi += 1;
    let nparam = if gflags & GFLAG_MULTI_PARAM != 0 {
        gi += 1;
        g[gi - 1] as usize
    } else {
        1
    };
    if nparam == 0 {
        return Err(kaputt("keine Parameter"));
    }
    let mut max_sel = if nparam > 1 { nparam } else { 0 };
    let mut stab = [0u32; 256];
    if gflags & GFLAG_HAVE_STAB != 0 {
        max_sel = g[gi] as usize;
        gi += 1;
        gi += read_array(&g[gi..], &mut stab)?;
    } else {
        for (i, s) in stab.iter_mut().enumerate() {
            *s = i.min(nparam - 1) as u32;
        }
    }
    let mut ps = Vec::with_capacity(nparam);
    let mut max_sym = 0;
    for _ in 0..nparam {
        let (p, n) = read_param(g.get(gi..).unwrap_or(&[]))?;
        if p.do_sel && max_sel == 0 {
            return Err(kaputt("Selektor ohne Auswahl"));
        }
        gi += n;
        max_sym = max_sym.max(p.max_sym);
        ps.push(p);
    }
    k += gi;

    // Modelle je Faden wiederverwenden: 68 MB frisch anzulegen kostete je Block Tausende
    // Seitenfehler (CRAM archive: ~1 s Systemzeit auf 970.000 Lesungen).
    let mut qual = match MODELLE.with(|m| m.borrow_mut().take()) {
        Some(mut q) => {
            q.zuruecksetzen(max_sym as usize + 1);
            q
        }
        None => QualModels::new(max_sym as usize + 1),
    };
    let mut lenm = [
        Model::new(256, 256),
        Model::new(256, 256),
        Model::new(256, 256),
        Model::new(256, 256),
    ];
    let mut revm = Model::new(2, 2);
    let mut dupm = Model::new(2, 2);
    let mut selm = Model::new(256, if max_sel > 0 { max_sel + 1 } else { 0 });
    let mut rc = Rc::new(&d[k.min(d.len())..]);

    let mut out = vec![0u8; len];
    let mut rev_a: Vec<bool> = Vec::new();
    let mut len_a: Vec<usize> = Vec::new();
    // Zustand
    let (mut qctx, mut p, mut delta, mut prevq, mut s) = (0u32, 0u32, 0u32, 0u32, 0u32);
    let mut first_len = true;
    let mut last_len = 0usize;
    let mut rev = false;
    let mut last = 0usize;
    // Wie htscodecs: Kontextfortschreibung und qmap stets aus Parameterblock 0.
    let pm = &ps[0];
    let mut i = 0usize;
    while i < len {
        if p == 0 {
            // decompress_new_read
            s = if pm.do_sel {
                selm.decode(&mut rc)? as u32
            } else {
                0
            };
            let x = if gflags & GFLAG_HAVE_STAB != 0 {
                stab[(s as usize).min(255)] as usize
            } else {
                s as usize
            };
            let sp = ps.get(x).ok_or_else(|| kaputt("Selektor außerhalb"))?;
            let mut l = last_len;
            if !sp.fixed_len || first_len {
                l = lenm[0].decode(&mut rc)? as usize;
                l |= (lenm[1].decode(&mut rc)? as usize) << 8;
                l |= (lenm[2].decode(&mut rc)? as usize) << 16;
                l |= (lenm[3].decode(&mut rc)? as usize) << 24;
                first_len = false;
                last_len = l;
            }
            if l > len - i || l == 0 {
                return Err(kaputt("Leselänge ungültig"));
            }
            if gflags & GFLAG_DO_REV != 0 {
                rev = revm.decode(&mut rc)? != 0;
                rev_a.push(rev);
                len_a.push(l);
            }
            if sp.do_dedup && dupm.decode(&mut rc)? != 0 {
                if l > i {
                    return Err(kaputt("Kopie vor Anfang"));
                }
                out.copy_within(i - l..i, i);
                i += l;
                p = 0;
                continue;
            }
            p = l as u32;
            delta = 0;
            prevq = 0;
            qctx = 0;
            last = sp.context as usize;
        }
        loop {
            let q = qual.decode(last, &mut rc)? as u32;
            // fqz_update_ctx
            qctx = (qctx.wrapping_shl(pm.qshift)).wrapping_add(pm.qtab[q as usize & 255]);
            let mut c = (qctx & pm.qmask).wrapping_shl(pm.qloc);
            c = c.wrapping_add(pm.ptab[(p as usize).min(1023)]);
            c = c.wrapping_add(pm.dtab[(delta as usize).min(255)]);
            c = c.wrapping_add(s.wrapping_shl(pm.sloc));
            delta += u32::from(prevq != q);
            prevq = q;
            p = p.wrapping_sub(1);
            last = c as usize & (CTX_SIZE - 1);
            out[i] = pm.qmap[q as usize & 255] as u8;
            i += 1;
            if !(p != 0 && i < len) {
                break;
            }
        }
    }
    if gflags & GFLAG_DO_REV != 0 {
        // Letzter Eintrag wie htscodecs: aktueller rev-Wert, Gesamtlänge.
        rev_a.push(rev);
        len_a.push(len);
        let mut i = 0usize;
        for (r, &l) in rev_a.iter().zip(len_a.iter()) {
            if i >= len {
                break;
            }
            if *r {
                if i + l > len {
                    return Err(kaputt("Umkehrlänge ungültig"));
                }
                out[i..i + l].reverse();
            }
            i += l;
        }
    }
    MODELLE.with(|m| *m.borrow_mut() = Some(qual));
    Ok(out)
}
