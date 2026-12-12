//! Kommandozeile von gc-io: bgzip, tabix, view, index.

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::process::ExitCode;

use gc_io::bgzf;

fn usage() -> ExitCode {
    eprintln!(
        "gc-io {}\n\nBefehle:\n  bgzip [-d] [-c] [-@ N] [-l STUFE] [DATEI]   BGZF packen/entpacken\n  tabix [-p vcf|bed|gff|sam] [-C] [-m MIN_SHIFT] [-@ N] DATEI     Index bauen\n  tabix [-h] [-H] DATEI REGION...                                 Bereiche lesen\n  view [-O v|z|b|u] [-o AUS] [-@ N] [-r REGION] [-h|-H] DATEI      VCF/BCF umwandeln (wie bcftools view)\n  index [-c|-t] [-@ N] DATEI                                      Index für VCF.gz (TBI/CSI), BCF (CSI) oder BAM (BAI/CSI)\n  norm -f REF.fa [-O v|z|b|u] [-o AUS] [-@ N] DATEI                Varianten links ausrichten (wie bcftools norm)\n  faidx REF.fa                                                    FAI-Index bauen\n",
        gc_io::VERSION
    );
    ExitCode::from(2)
}

/// glibc gibt große Blöcke (ab 128 KB) sonst sofort per munmap zurück; CRAM legt je Slice
/// viele solche Puffer an, und jedes neue mmap kostet Seitenfehler (CRAM chr20: 0,8 s
/// Systemzeit von 3,0 s). Schwellen anheben hält sie im Heap. `GCIO_MALLOC=0` lässt alles
/// wie es ist.
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn speicher_einstellen() {
    extern "C" {
        fn mallopt(param: i32, value: i32) -> i32;
    }
    const M_TRIM_THRESHOLD: i32 = -1;
    const M_MMAP_THRESHOLD: i32 = -3;
    if std::env::var("GCIO_MALLOC").as_deref() == Ok("0") {
        return;
    }
    // SAFETY: mallopt ändert nur Schwellenwerte von glibc und ist jederzeit erlaubt.
    unsafe {
        mallopt(M_MMAP_THRESHOLD, 32 << 20);
        mallopt(M_TRIM_THRESHOLD, 256 << 20);
    }
}

#[cfg(not(all(target_os = "linux", target_env = "gnu")))]
fn speicher_einstellen() {}

fn main() -> ExitCode {
    speicher_einstellen();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(cmd) = args.first() else {
        return usage();
    };
    let res = match cmd.as_str() {
        "bgzip" => cmd_bgzip(&args[1..]),
        "tabix" => cmd_tabix(&args[1..]),
        "view" => cmd_view(&args[1..]),
        "index" => cmd_index(&args[1..]),
        "norm" => cmd_norm(&args[1..]),
        "faidx" => cmd_faidx(&args[1..]),
        "-h" | "--help" | "help" => return usage(),
        "--version" => {
            println!("gc-io {}", gc_io::VERSION);
            return ExitCode::SUCCESS;
        }
        _ => return usage(),
    };
    match res {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("gc-io: {e}");
            ExitCode::FAILURE
        }
    }
}

fn cmd_bgzip(args: &[String]) -> io::Result<()> {
    let mut decompress = false;
    let mut stdout = false;
    let mut threads = 1usize;
    let mut level = bgzf::DEFAULT_LEVEL;
    let mut input: Option<String> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-d" | "--decompress" => decompress = true,
            "-c" | "--stdout" => stdout = true,
            "-@" | "--threads" => {
                i += 1;
                threads = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(1);
            }
            "-l" | "--compress-level" => {
                i += 1;
                level = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(6);
            }
            s => input = Some(s.to_string()),
        }
        i += 1;
    }
    let inp: Box<dyn Read + Send> = match &input {
        Some(p) if p != "-" => Box::new(File::open(p)?),
        _ => Box::new(io::stdin()),
    };
    let out: Box<dyn Write + Send> = if let (false, Some(p)) = (stdout, input.as_ref()) {
        let o = if decompress {
            p.strip_suffix(".gz")
                .map(str::to_string)
                .ok_or_else(|| io::Error::other("Endung .gz fehlt"))?
        } else {
            format!("{p}.gz")
        };
        Box::new(File::create(o)?)
    } else {
        Box::new(io::stdout())
    };
    if decompress {
        // Entpackte Blöcke direkt schreiben (ohne Zwischenpuffer: eine Kopie weniger).
        fn alles<B: BufRead>(r: &mut B, out: &mut dyn Write) -> io::Result<()> {
            loop {
                let b = r.fill_buf()?;
                if b.is_empty() {
                    return out.flush();
                }
                out.write_all(b)?;
                let n = b.len();
                r.consume(n);
            }
        }
        let mut out = out;
        if threads > 1 {
            let mut r = bgzf::MtReader::new(BufReader::with_capacity(1 << 20, inp), threads);
            alles(&mut r, &mut out)?;
        } else {
            let mut r = bgzf::Reader::new(BufReader::with_capacity(1 << 20, inp));
            alles(&mut r, &mut out)?;
        }
    } else {
        let out = BufWriter::with_capacity(1 << 20, out);
        let mut inp = BufReader::with_capacity(1 << 20, inp);
        if threads > 1 {
            let mut w = bgzf::MtWriter::new(out, threads, level);
            io::copy(&mut inp, &mut w)?;
            w.finish()?.flush()?;
        } else {
            let mut w = bgzf::Writer::with_level(out, level);
            io::copy(&mut inp, &mut w)?;
            w.finish()?.flush()?;
        }
    }
    Ok(())
}

fn cmd_tabix(args: &[String]) -> io::Result<()> {
    use gc_io::index::tabix::{self, Conf};
    let mut conf: Option<Conf> = None;
    let mut csi = false;
    let mut min_shift = 14u32;
    let mut threads = 1usize;
    let mut print_header = false;
    let mut only_header = false;
    let mut pos = Vec::new();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-p" | "--preset" => {
                i += 1;
                conf = Some(
                    Conf::preset(&args[i]).ok_or_else(|| io::Error::other("unbekannte Vorgabe"))?,
                );
            }
            "-C" | "--csi" => csi = true,
            "-m" | "--min-shift" => {
                i += 1;
                min_shift = args[i].parse().map_err(io::Error::other)?;
                csi = true;
            }
            "-@" | "--threads" => {
                i += 1;
                threads = args[i].parse().map_err(io::Error::other)?;
            }
            "-h" | "--print-header" => print_header = true,
            "-H" | "--only-header" => only_header = true,
            "-f" | "--force" => {}
            s => pos.push(s.to_string()),
        }
        i += 1;
    }
    let file = pos.first().ok_or_else(|| io::Error::other("Datei fehlt"))?;
    let path = std::path::Path::new(file);
    if pos.len() == 1 && !print_header && !only_header {
        let conf = conf.or_else(|| Conf::from_path(file)).unwrap_or(Conf::GFF);
        tabix::index_file(path, &conf, if csi { min_shift } else { 0 }, threads)?;
        return Ok(());
    }
    let mut t = tabix::Tabix::open(path)?;
    let out = io::stdout();
    let mut out = BufWriter::with_capacity(1 << 20, out.lock());
    if print_header || only_header {
        out.write_all(&t.header()?)?;
    }
    if !only_header {
        for reg in &pos[1..] {
            let (name, beg, end) = tabix::parse_region(reg)?;
            t.query(&name, beg, end, |l| {
                out.write_all(l)?;
                out.write_all(b"\n")
            })?;
        }
    }
    out.flush()
}

fn cmd_view(args: &[String]) -> io::Result<()> {
    use gc_io::vcf::{OutFmt, Reader, Writer};
    let mut fmt = OutFmt::V;
    let mut out_path: Option<String> = None;
    let mut threads = 1usize;
    let mut regions: Vec<String> = Vec::new();
    let mut header_only = false;
    let mut no_header = false;
    let mut input = None;
    let mut reference: Option<String> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-T" | "--reference" => {
                i += 1;
                reference = Some(args[i].clone());
            }
            "-O" | "--output-type" => {
                i += 1;
                fmt = match args[i].chars().next() {
                    Some('z') => OutFmt::Z,
                    Some('b') => OutFmt::B,
                    Some('u') => OutFmt::U,
                    _ => OutFmt::V,
                };
            }
            s if s.starts_with("-O") && s.len() == 3 => {
                fmt = match &s[2..] {
                    "z" => OutFmt::Z,
                    "b" => OutFmt::B,
                    "u" => OutFmt::U,
                    _ => OutFmt::V,
                };
            }
            "-o" | "--output" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            "-@" | "--threads" => {
                i += 1;
                threads = args[i].parse().map_err(io::Error::other)?;
            }
            "-r" | "--regions" => {
                i += 1;
                regions.extend(args[i].split(',').map(str::to_string));
            }
            "-h" | "--header-only" => header_only = true,
            "-H" | "--no-header" => no_header = true,
            "--no-version" => {}
            s => input = Some(s.to_string()),
        }
        i += 1;
    }
    let input = input.ok_or_else(|| io::Error::other("Eingabe fehlt"))?;
    let sink: Box<dyn Write + Send> = match &out_path {
        Some(p) if p != "-" => Box::new(BufWriter::with_capacity(1 << 20, File::create(p)?)),
        _ => Box::new(BufWriter::with_capacity(1 << 20, io::stdout())),
    };
    let rd_threads = threads.max(1);
    if input.ends_with(".bam") {
        return view_bam(&input, sink, rd_threads, &regions, header_only, no_header);
    }
    if input.ends_with(".cram") {
        return view_cram(
            &input,
            reference.as_deref(),
            sink,
            rd_threads,
            header_only,
            no_header,
        );
    }
    let mut r = if input == "-" {
        Reader::new(io::stdin(), rd_threads)?
    } else {
        Reader::open(&input, rd_threads)?
    };
    let mut w = if no_header {
        Writer::new_headless(
            sink,
            r.header.clone(),
            fmt,
            threads.max(1),
            bgzf::DEFAULT_LEVEL,
        )?
    } else {
        Writer::new(
            sink,
            r.header.clone(),
            fmt,
            threads.max(1),
            bgzf::DEFAULT_LEVEL,
        )?
    };
    if header_only {
        return w.finish();
    }
    if !regions.is_empty() {
        use gc_io::index::tabix;
        // Wie bcftools (regidx): Chromosomen in der Reihenfolge ihres ersten Auftretens in
        // der Liste, darin nach Start sortiert; Überlappungen zusammenlegen, damit jeder
        // Datensatz einmal kommt.
        let mut regs: Vec<(usize, String, i64, i64)> = Vec::new();
        let mut order: Vec<String> = Vec::new();
        for reg in &regions {
            let (name, beg, end) = tabix::parse_region(reg)?;
            let t = match order.iter().position(|x| *x == name) {
                Some(t) => t,
                None => {
                    order.push(name.clone());
                    order.len() - 1
                }
            };
            regs.push((t, name, beg, end));
        }
        regs.sort();
        let mut merged: Vec<(usize, String, i64, i64)> = Vec::new();
        for x in regs {
            match merged.last_mut() {
                Some(l) if l.1 == x.1 && x.2 <= l.3 => l.3 = l.3.max(x.3),
                _ => merged.push(x),
            }
        }
        let regions: Vec<String> = merged
            .iter()
            .map(|(_, n, b, e)| format!("{n}:{}-{e}", b + 1))
            .collect();
        if r.kind == gc_io::vcf::Kind::Bcf {
            let mut ib = gc_io::vcf::IndexedBcf::open(&input)?;
            for reg in &regions {
                let (name, beg, end) = tabix::parse_region(reg)?;
                ib.query(&name, beg, end, |_, rec| w.write_bcf(rec))?;
            }
        } else {
            let mut t = tabix::Tabix::open(std::path::Path::new(&input))?;
            for reg in &regions {
                let (name, beg, end) = tabix::parse_region(reg)?;
                t.query(&name, beg, end, |l| w.write_line(l))?;
            }
        }
        return w.finish();
    }
    let same_bcf = r.kind == gc_io::vcf::Kind::Bcf && matches!(fmt, OutFmt::B | OutFmt::U);
    if same_bcf {
        let mut rec = Vec::new();
        while r.read_bcf(&mut rec)? {
            w.write_bcf(&rec)?;
        }
    } else if r.kind == gc_io::vcf::Kind::Bcf && threads > 1 {
        gc_io::vcf::bcf_to_vcf(&mut r, &mut w, threads)?;
    } else if r.kind == gc_io::vcf::Kind::Vcf && matches!(fmt, OutFmt::B | OutFmt::U) && threads > 1
    {
        gc_io::vcf::vcf_to_bcf(&mut r, &mut w, threads)?;
    } else {
        let mut line = Vec::new();
        while r.read_line(&mut line)? {
            w.write_line(&line)?;
        }
    }
    w.finish()
}

fn cmd_index(args: &[String]) -> io::Result<()> {
    use gc_io::index::tabix::{self, Conf};
    let mut threads = 1usize;
    let mut tbi = false;
    let mut csi_flag = false;
    let mut input = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-t" | "--tbi" => tbi = true,
            "-c" | "--csi" => {
                tbi = false;
                csi_flag = true;
            }
            "-f" | "--force" => {}
            "-@" | "--threads" => {
                i += 1;
                threads = args[i].parse().map_err(io::Error::other)?;
            }
            s => input = Some(s.to_string()),
        }
        i += 1;
    }
    let input = input.ok_or_else(|| io::Error::other("Eingabe fehlt"))?;
    let path = std::path::Path::new(&input);
    if input.ends_with(".bam") {
        let idx = gc_io::bam::build_index(path, if csi_flag { 14 } else { 0 }, threads)?;
        let out = format!("{input}.{}", if csi_flag { "csi" } else { "bai" });
        let tmp = format!("{out}.tmp");
        idx.write(BufWriter::new(File::create(&tmp)?))?;
        std::fs::rename(tmp, out)?;
    } else if input.ends_with(".bcf") {
        let idx = gc_io::vcf::index_bcf(path, threads)?;
        let out = format!("{input}.csi");
        idx.write(BufWriter::new(File::create(out)?))?;
    } else {
        tabix::index_file(path, &Conf::VCF, if tbi { 0 } else { 14 }, threads)?;
    }
    Ok(())
}

fn view_bam(
    input: &str,
    mut out: Box<dyn Write + Send>,
    threads: usize,
    regions: &[String],
    header_only: bool,
    no_header: bool,
) -> io::Result<()> {
    use gc_io::bam;
    let mut line = Vec::new();
    if regions.is_empty() {
        let mut r = bam::Reader::open(input, threads)?;
        if !no_header {
            out.write_all(&r.header.text)?;
        }
        if header_only {
            return out.flush();
        }
        if threads <= 1 {
            let mut rec = Vec::new();
            while r.read_record(&mut rec)? {
                line.clear();
                bam::to_sam(&r.header, bam::Record(&rec), &mut line);
                line.push(b'\n');
                out.write_all(&line)?;
            }
        } else {
            sam_parallel(&mut r, &mut out, threads)?;
        }
    } else {
        let mut r = bam::IndexedReader::open(input)?;
        if !no_header {
            out.write_all(&r.header.text)?;
        }
        let h = r.header.clone();
        for reg in regions {
            let (name, beg, end) = gc_io::index::tabix::parse_region(reg)?;
            let Some(tid) = h.ref_id(&name) else { continue };
            r.query(tid, beg, end, |b| {
                line.clear();
                bam::to_sam(&h, b, &mut line);
                line.push(b'\n');
                out.write_all(&line)
            })?;
        }
    }
    out.flush()
}

/// BAM → SAM-Text: Datensätze in Paketen lesen, auf `threads` Fäden formatieren und in
/// Lesereihenfolge schreiben.
fn sam_parallel(
    r: &mut gc_io::bam::Reader,
    out: &mut Box<dyn Write + Send>,
    threads: usize,
) -> io::Result<()> {
    use gc_io::bam;
    use std::collections::BTreeMap;
    use std::sync::mpsc::sync_channel;
    use std::sync::{Arc, Mutex};
    const PAKET: usize = 1 << 20;
    let h = Arc::new(r.header.clone());
    std::thread::scope(|sc| -> io::Result<()> {
        let (job_tx, job_rx) = sync_channel::<(u64, Vec<u8>)>(threads * 2);
        let job_rx = Arc::new(Mutex::new(job_rx));
        let (res_tx, res_rx) = sync_channel::<(u64, Vec<u8>)>(threads * 2);
        for _ in 0..threads {
            let job_rx = Arc::clone(&job_rx);
            let res_tx = res_tx.clone();
            let h = Arc::clone(&h);
            sc.spawn(move || loop {
                let Ok((seq, recs)) = ({ job_rx.lock().unwrap().recv() }) else {
                    return;
                };
                let mut txt = Vec::with_capacity(recs.len() * 2);
                let mut p = 0;
                while p + 4 <= recs.len() {
                    let n = u32::from_le_bytes(recs[p..p + 4].try_into().unwrap()) as usize;
                    bam::to_sam(&h, bam::Record(&recs[p + 4..p + 4 + n]), &mut txt);
                    txt.push(b'\n');
                    p += 4 + n;
                }
                if res_tx.send((seq, txt)).is_err() {
                    return;
                }
            });
        }
        drop(res_tx);
        drop(job_rx);
        let schreiber = sc.spawn(move || -> io::Result<()> {
            let mut warte = BTreeMap::new();
            let mut next = 0u64;
            while let Ok((seq, t)) = res_rx.recv() {
                warte.insert(seq, t);
                while let Some(t) = warte.remove(&next) {
                    out.write_all(&t)?;
                    next += 1;
                }
            }
            Ok(())
        });
        let mut rec = Vec::new();
        let mut paket = Vec::with_capacity(PAKET + (1 << 16));
        let mut seq = 0u64;
        let mut fehler = None;
        loop {
            match r.read_record(&mut rec) {
                Ok(true) => {
                    paket.extend_from_slice(&(rec.len() as u32).to_le_bytes());
                    paket.extend_from_slice(&rec);
                    if paket.len() >= PAKET {
                        let p =
                            std::mem::replace(&mut paket, Vec::with_capacity(PAKET + (1 << 16)));
                        if job_tx.send((seq, p)).is_err() {
                            break;
                        }
                        seq += 1;
                    }
                }
                Ok(false) => break,
                Err(e) => {
                    fehler = Some(e);
                    break;
                }
            }
        }
        if fehler.is_none() && !paket.is_empty() {
            let _ = job_tx.send((seq, paket));
        }
        drop(job_tx);
        let w = schreiber
            .join()
            .map_err(|_| io::Error::other("Schreibfaden abgestürzt"))?;
        if let Some(e) = fehler {
            return Err(e);
        }
        w
    })
}

fn view_cram(
    input: &str,
    reference: Option<&str>,
    mut out: Box<dyn Write + Send>,
    threads: usize,
    header_only: bool,
    no_header: bool,
) -> io::Result<()> {
    use gc_io::{bam, cram};
    use std::sync::Arc;
    // SAM-Text entsteht in den Arbeitsfäden; hier wird nur geschrieben.
    let post: cram::Post = Arc::new(|h: &bam::Header, recs: &[u8], out: &mut Vec<u8>| {
        let mut p = 0;
        while p + 4 <= recs.len() {
            let bs = u32::from_le_bytes(recs[p..p + 4].try_into().unwrap()) as usize;
            bam::to_sam(h, bam::Record(&recs[p + 4..p + 4 + bs]), out);
            out.push(b'\n');
            p += 4 + bs;
        }
    });
    let mut r = cram::MtReader::open(
        input,
        reference.map(std::path::Path::new),
        threads,
        Some(post),
    )?;
    if !no_header {
        out.write_all(&r.header().text)?;
    }
    if header_only {
        return out.flush();
    }
    while let Some((bam, sam)) = r.next_batch()? {
        out.write_all(&sam)?;
        r.recycle(bam);
        r.recycle(sam);
    }
    out.flush()
}

fn cmd_faidx(args: &[String]) -> io::Result<()> {
    let p = args
        .first()
        .ok_or_else(|| io::Error::other("FASTA fehlt"))?;
    let e = gc_io::fasta::build_fai(File::open(p)?)?;
    std::fs::write(format!("{p}.fai"), gc_io::fasta::fai_text(&e))
}

fn cmd_norm(args: &[String]) -> io::Result<()> {
    use gc_io::vcf::{OutFmt, Reader, Writer};
    let mut fmt = OutFmt::V;
    let mut out_path: Option<String> = None;
    let mut threads = 1usize;
    let mut fasta = None;
    let mut input = None;
    let mut split = false;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-m-" | "-m-any" | "-m-both" => split = true,
            "-m" | "--multiallelics" => {
                i += 1;
                match args.get(i).map(|s| s.as_str()) {
                    Some("-") | Some("-any") | Some("-both") => split = true,
                    Some(x) => {
                        return Err(io::Error::other(format!(
                            "-m {x} wird noch nicht unterstützt (nur -m- zum Aufteilen)"
                        )))
                    }
                    None => return Err(io::Error::other("-m braucht einen Wert")),
                }
            }
            "-f" | "--fasta-ref" => {
                i += 1;
                fasta = Some(args[i].clone());
            }
            s if s.starts_with("-O") && s.len() == 3 => {
                fmt = match &s[2..] {
                    "z" => OutFmt::Z,
                    "b" => OutFmt::B,
                    "u" => OutFmt::U,
                    _ => OutFmt::V,
                };
            }
            "-O" | "--output-type" => {
                i += 1;
                fmt = match args[i].chars().next() {
                    Some('z') => OutFmt::Z,
                    Some('b') => OutFmt::B,
                    Some('u') => OutFmt::U,
                    _ => OutFmt::V,
                };
            }
            "-o" | "--output" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            "-@" | "--threads" => {
                i += 1;
                threads = args[i].parse().map_err(io::Error::other)?;
            }
            "--no-version" => {}
            s => input = Some(s.to_string()),
        }
        i += 1;
    }
    if fasta.is_none() && !split {
        return Err(io::Error::other("-f REF.fa oder -m- angeben"));
    }
    if let Some(f) = &fasta {
        gc_io::fasta::Fasta::open(f)?;
    }
    let input = input.ok_or_else(|| io::Error::other("Eingabe fehlt"))?;
    let sink: Box<dyn Write + Send> = match &out_path {
        Some(p) if p != "-" => Box::new(BufWriter::with_capacity(1 << 20, File::create(p)?)),
        _ => Box::new(BufWriter::with_capacity(1 << 20, io::stdout())),
    };
    let mut r = Reader::open(&input, threads.max(1))?;
    let mut w = Writer::new(
        sink,
        r.header.clone(),
        fmt,
        threads.max(1),
        bgzf::DEFAULT_LEVEL,
    )?;
    let st = gc_io::vcf::norm::run(
        &mut r,
        &mut w,
        fasta.as_deref().map(std::path::Path::new),
        split,
        threads,
    )?;
    w.finish()?;
    eprintln!(
        "Lines   total/split/joined/realigned/skipped:\t{}/{}/0/{}/{}",
        st.total, st.split, st.realigned, st.skipped
    );
    Ok(())
}
