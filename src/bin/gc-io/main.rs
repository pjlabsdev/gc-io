//! Command line of gc-io: bgzip, tabix, view, index, norm, faidx, plus mcp, update, diag, explain.

mod mcp;
mod runlog;
mod update;

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::process::ExitCode;

use gc_io::bgzf;
use serde_json::json;

const TOOL: update::Tool = update::Tool {
    name: "gc-io",
    package: "gc-io",
    repo: "pjlabsdev/gc-io",
    no_update: "GCIO_NO_UPDATE",
    lang: "GCIO_LANG",
    version: env!("CARGO_PKG_VERSION"),
};

fn usage() -> ExitCode {
    eprintln!(
        "gc-io {}: genome file formats, byte-identical to htslib 1.19\n\n\
Commands:\n\
  bgzip [-d] [-c] [-@ N] [-l LEVEL] [FILE]                         compress / decompress BGZF (like bgzip)\n\
  tabix [-p vcf|bed|gff|sam] [-C] [-m MIN_SHIFT] [-@ N] FILE        build a TBI/CSI index (like tabix)\n\
  tabix [-h] [-H] FILE REGION...                                    read regions\n\
  view [-O v|z|b|u] [-o OUT] [-@ N] [-r REGION] [-h|-H] [-T REF] FILE\n\
                                                                    VCF/BCF convert (like bcftools view),\n\
                                                                    BAM/CRAM to SAM text (like samtools view)\n\
  index [-c|-t] [-@ N] FILE                                         index VCF.gz (TBI/CSI), BCF (CSI), BAM (BAI/CSI)\n\
  norm [-f REF.fa] [-m-] [-O v|z|b|u] [-o OUT] [-@ N] FILE          left-align and split variants (like bcftools norm)\n\
  faidx REF.fa                                                      build the FAI index (like samtools faidx)\n\
  quickcheck [-v] [-q] [-u] FILE...                                 is the file complete (like samtools quickcheck)\n\
  explain CODE                                                      what an error code means and what to do\n\
  diag PREFIX                                                       diagnostic package of a run log\n\
  update [--check]                                                  install the newest release\n\
  mcp                                                               MCP server over stdio for agents\n\n\
Options for every command: --log PREFIX (run log PREFIX.log.jsonl and PREFIX.log.txt; also GCIO_LOG=PREFIX).\n\
Manual: https://github.com/pjlabsdev/gc-io/tree/main/docs/manual",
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

/// removes `--log PREFIX` from the arguments
fn take_log(args: &mut Vec<String>) -> Option<String> {
    let i = args.iter().position(|a| a == "--log")?;
    if i + 1 >= args.len() {
        return None;
    }
    let p = args.remove(i + 1);
    args.remove(i);
    Some(p)
}

/// arguments that name existing files (not the output after -o): the inputs of the header
fn inputs_of(args: &[String]) -> Vec<String> {
    let mut v = Vec::new();
    let mut skip = false;
    for a in args {
        if skip {
            skip = false;
            continue;
        }
        if a == "-o" || a == "--output" {
            skip = true;
            continue;
        }
        if !a.starts_with('-') && std::path::Path::new(a).is_file() {
            v.push(a.clone());
        }
    }
    v
}

fn main() -> ExitCode {
    speicher_einstellen();
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let log = take_log(&mut args).or_else(|| std::env::var("GCIO_LOG").ok().filter(|s| !s.is_empty()));
    let Some(cmd) = args.first().cloned() else {
        return usage();
    };
    let rest = &args[1..];
    match cmd.as_str() {
        "-h" | "--help" | "help" => return usage(),
        "--version" | "version" => {
            println!("gc-io {}", gc_io::VERSION);
            return ExitCode::SUCCESS;
        }
        "mcp" => {
            mcp::run();
            return ExitCode::SUCCESS;
        }
        "update" => {
            update::run(&TOOL, rest);
            return ExitCode::SUCCESS;
        }
        "explain" => return cmd_explain(rest),
        "quickcheck" => return cmd_quickcheck(rest),
        "diag" => {
            return match runlog::diag(rest) {
                Ok(()) => ExitCode::SUCCESS,
                Err(e) => {
                    eprintln!("gc-io: {e}");
                    ExitCode::FAILURE
                }
            }
        }
        "bgzip" | "tabix" | "view" | "index" | "norm" | "faidx" => {}
        _ => return usage(),
    }
    update::on_start(&TOOL);
    if let Some(p) = &log {
        if let Err(e) = runlog::start(p) {
            eprintln!("gc-io: --log {p}: {e}");
            return ExitCode::FAILURE;
        }
        runlog::header(&cmd, &args, json!({"arguments": rest.iter().map(|a| a.rsplit(['/', '\\']).next().unwrap_or(a)).collect::<Vec<_>>()}), &inputs_of(rest));
    }
    let step = runlog::begin(&cmd);
    let ins = inputs_of(rest);
    runlog::heartbeat(&cmd, ins.iter().filter_map(|p| std::fs::metadata(p).ok()).map(|m| m.len()).sum());
    let res = match cmd.as_str() {
        "bgzip" => cmd_bgzip(rest),
        "tabix" => cmd_tabix(rest),
        "view" => cmd_view(rest),
        "index" => cmd_index(rest),
        "norm" => cmd_norm(rest),
        _ => cmd_faidx(rest),
    };
    match res {
        Ok(()) => {
            step.end();
            runlog::finish(true);
            ExitCode::SUCCESS
        }
        Err(e) => {
            let mut m = e.to_string();
            if e.kind() == io::ErrorKind::NotFound {
                // name the file: the system message alone does not say which one
                let missing: Vec<&str> = rest.iter().filter(|a| !a.starts_with('-') && a.contains('.') && !std::path::Path::new(a.as_str()).exists()).map(|a| a.as_str()).collect();
                if !missing.is_empty() {
                    m = format!("{m}: {}", missing.join(", "));
                }
            }
            runlog::error(&m);
            runlog::finish(false);
            eprintln!("gc-io: {m}");
            if let Some(c) = gc_io::fehler::Code::from_message(&m) {
                eprintln!("  what to do: {} (gc-io explain {})", c.info().2, c.name());
            }
            ExitCode::FAILURE
        }
    }
}

/// `gc-io quickcheck [-v] [-q] [-u] FILE...`: as `samtools quickcheck`, same messages and exit
/// status bits (2 not opened, 4 not sequence data, 8 header or targets, 16 end-of-file marker
/// missing). VCF.gz and BCF pass as well (samtools refuses them as not sequence data).
fn cmd_quickcheck(args: &[String]) -> ExitCode {
    use gc_io::fehler::Code;
    let (mut verbose, mut quiet, mut unmapped) = (0usize, false, false);
    let mut files = Vec::new();
    for a in args {
        match a.as_str() {
            "-v" => verbose += 1,
            "-vv" => verbose += 2,
            "-q" => quiet = true,
            "-u" => unmapped = true,
            s => files.push(s),
        }
    }
    if files.is_empty() {
        eprintln!("Usage: gc-io quickcheck [-v] [-q] [-u] <input> [...]");
        return ExitCode::from(1);
    }
    if verbose >= 2 {
        eprintln!("verbosity set to {verbose}");
    }
    let mut ret = 0u8;
    for f in files {
        let (bit, msg) = match gc_io::quickcheck::check(f) {
            Ok(c) if !unmapped && c.targets == 0 && matches!(c.format, gc_io::quickcheck::Format::Bam | gc_io::quickcheck::Format::Cram | gc_io::quickcheck::Format::Sam) => {
                (8, format!("{f} had no targets in header."))
            }
            Ok(_) => {
                if verbose >= 2 {
                    eprintln!("{f} is ok");
                }
                continue;
            }
            Err(e) => match Code::from_message(&e.to_string()) {
                Some(Code::B002) | Some(Code::R001) if e.to_string().contains("end-of-file") => {
                    (16, format!("{f} was missing EOF block when one should be present."))
                }
                Some(Code::Q001) => (4, format!("{f} was not identified as sequence data.")),
                Some(_) => (8, format!("{f} caused an error whilst reading its header.")),
                None => (2, format!("{f} could not be opened for reading.")),
            },
        };
        ret |= bit;
        if !quiet {
            eprintln!("{msg}");
        }
        if verbose >= 1 {
            println!("{f}");
        }
    }
    ExitCode::from(ret)
}

/// `gc-io explain CODE`
fn cmd_explain(args: &[String]) -> ExitCode {
    let Some(c) = args.first().and_then(|a| gc_io::fehler::Code::from_name(a)) else {
        eprintln!("usage: gc-io explain CODE (e.g. GCIO-B002); codes: docs/manual/errors.md");
        return ExitCode::from(2);
    };
    let (what, cause, fix) = c.info();
    println!("{}: {what}\ncause: {cause}\nwhat to do: {fix}", c.name());
    ExitCode::SUCCESS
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
                .ok_or_else(|| io::Error::other("extension .gz missing"))?
        } else {
            format!("{p}.gz")
        };
        runlog::output(&o);
        Box::new(File::create(o)?)
    } else {
        Box::new(io::stdout())
    };
    if decompress {
        // Entpackte Blöcke direkt schreiben (ohne Zwischenpuffer: eine Kopie weniger).
        fn alles<B: BufRead>(r: &mut B, out: &mut dyn Write) -> io::Result<()> {
            let mut total = 0u64;
            loop {
                let b = r.fill_buf()?;
                if b.is_empty() {
                    runlog::count("bytes_out", total);
                    return out.flush();
                }
                out.write_all(b)?;
                let n = b.len();
                total += n as u64;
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
            runlog::count("bytes_in", io::copy(&mut inp, &mut w)?);
            w.finish()?.flush()?;
        } else {
            let mut w = bgzf::Writer::with_level(out, level);
            runlog::count("bytes_in", io::copy(&mut inp, &mut w)?);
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
                    Conf::preset(&args[i]).ok_or_else(|| io::Error::other("unknown preset"))?,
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
    let file = pos.first().ok_or_else(|| io::Error::other("file missing"))?;
    let path = std::path::Path::new(file);
    if pos.len() == 1 && !print_header && !only_header {
        let given = conf.is_some();
        let from_name = Conf::from_path(file);
        let conf = conf.or(from_name).unwrap_or(Conf::GFF);
        if !given {
            let (what, why) = if from_name.is_some() {
                ("preset from the file name", "no -p given; the extension names the format")
            } else {
                ("preset gff", "no -p given and the extension names no format (tabix does the same)")
            };
            runlog::decision("tabix", "preset", what, why, json!({"file": file.rsplit(['/', '\\']).next()}));
        }
        tabix::index_file(path, &conf, if csi { min_shift } else { 0 }, threads)?;
        runlog::output(&format!("{file}.{}", if csi { "csi" } else { "tbi" }));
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
            let mut n = 0u64;
            t.query(&name, beg, end, |l| {
                n += 1;
                out.write_all(l)?;
                out.write_all(b"\n")
            })?;
            runlog::count(&format!("lines {reg}"), n);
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
            // as samtools/bcftools view: the first name is the input, further ones are regions
            s if input.is_none() => input = Some(s.to_string()),
            s => regions.push(s.to_string()),
        }
        i += 1;
    }
    let input = input.ok_or_else(|| io::Error::other("input missing"))?;
    let sink: Box<dyn Write + Send> = match &out_path {
        Some(p) if p != "-" => {
            runlog::output(p);
            Box::new(BufWriter::with_capacity(1 << 20, File::create(p)?))
        }
        _ => Box::new(BufWriter::with_capacity(1 << 20, io::stdout())),
    };
    let rd_threads = threads.max(1);
    if input.ends_with(".bam") || input.ends_with(".cram") {
        runlog::decision(
            "view",
            "format",
            "SAM text",
            "the file name ends in .bam or .cram; reads are written as SAM like samtools view",
            json!({"threads": rd_threads, "regions": regions.len()}),
        );
    }
    if input.ends_with(".bam") {
        return view_bam(&input, sink, rd_threads, &regions, header_only, no_header);
    }
    if input.ends_with(".cram") {
        return view_cram(
            &input,
            reference.as_deref(),
            sink,
            rd_threads,
            &regions,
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
    let way = if same_bcf {
        ("BCF records copied", "input and output are BCF")
    } else if r.kind == gc_io::vcf::Kind::Bcf && threads > 1 {
        ("BCF to VCF on threads", "BCF input, text output and more than one thread")
    } else if r.kind == gc_io::vcf::Kind::Vcf && matches!(fmt, OutFmt::B | OutFmt::U) && threads > 1 {
        ("VCF to BCF on threads", "text input, BCF output and more than one thread")
    } else {
        ("line by line", "one thread or the same text format in and out")
    };
    runlog::decision("view", "way", way.0, way.1, json!({"threads": threads, "input": format!("{:?}", r.kind)}));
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
    let mut reference: Option<String> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-T" | "--reference" => {
                i += 1;
                reference = Some(args.get(i).ok_or_else(|| io::Error::other("--reference needs a FASTA"))?.clone());
            }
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
    let input = input.ok_or_else(|| io::Error::other("input missing"))?;
    let path = std::path::Path::new(&input);
    let kind = if input.ends_with(".cram") {
        ("CRAI", "CRAM, as samtools index")
    } else if input.ends_with(".bam") {
        if csi_flag { ("CSI", "BAM with -c") } else { ("BAI", "BAM without -c, as samtools index") }
    } else if input.ends_with(".bcf") {
        ("CSI", "BCF is always indexed with CSI, as bcftools index")
    } else if tbi {
        ("TBI", "VCF.gz with -t")
    } else {
        ("CSI", "VCF.gz without -t, as bcftools index")
    };
    runlog::decision("index", "format", kind.0, kind.1, json!({"threads": threads}));
    if input.ends_with(".cram") {
        let out = gc_io::cram::crai::build(path, reference.as_deref().map(std::path::Path::new))?;
        runlog::output(&out.to_string_lossy());
    } else if input.ends_with(".bam") {
        let idx = gc_io::bam::build_index(path, if csi_flag { 14 } else { 0 }, threads)?;
        let out = format!("{input}.{}", if csi_flag { "csi" } else { "bai" });
        let tmp = format!("{out}.tmp");
        idx.write(BufWriter::new(File::create(&tmp)?))?;
        std::fs::rename(tmp, &out)?;
        runlog::output(&out);
    } else if input.ends_with(".bcf") {
        let idx = gc_io::vcf::index_bcf(path, threads)?;
        let out = format!("{input}.csi");
        idx.write(BufWriter::new(File::create(&out)?))?;
        runlog::output(&out);
    } else {
        tabix::index_file(path, &Conf::VCF, if tbi { 0 } else { 14 }, threads)?;
        runlog::output(&format!("{input}.{}", if tbi { "tbi" } else { "csi" }));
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
            .map_err(|_| io::Error::other("writer thread crashed"))?;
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
    regions: &[String],
    header_only: bool,
    no_header: bool,
) -> io::Result<()> {
    use gc_io::{bam, cram};
    use std::sync::Arc;
    if !regions.is_empty() && !header_only {
        let mut r = cram::query::IndexedReader::open(input, reference.map(std::path::Path::new))?;
        if !no_header {
            out.write_all(&r.header().text)?;
        }
        let h = r.header().clone();
        let mut line = Vec::new();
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
        return out.flush();
    }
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
        .ok_or_else(|| io::Error::other("FASTA missing"))?;
    let e = gc_io::fasta::build_fai(File::open(p)?)?;
    runlog::count("sequences", e.len() as u64);
    std::fs::write(format!("{p}.fai"), gc_io::fasta::fai_text(&e))?;
    runlog::output(&format!("{p}.fai"));
    Ok(())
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
                            "-m {x} is not supported yet (only -m- to split)"
                        )))
                    }
                    None => return Err(io::Error::other("-m needs a value")),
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
        return Err(io::Error::other("give -f REF.fa or -m-"));
    }
    if let Some(f) = &fasta {
        gc_io::fasta::Fasta::open(f)?;
    }
    let input = input.ok_or_else(|| io::Error::other("input missing"))?;
    let sink: Box<dyn Write + Send> = match &out_path {
        Some(p) if p != "-" => {
            runlog::output(p);
            Box::new(BufWriter::with_capacity(1 << 20, File::create(p)?))
        }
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
    runlog::count("lines", st.total);
    runlog::count("split", st.split);
    runlog::count("realigned", st.realigned);
    runlog::count("skipped", st.skipped);
    runlog::note("norm", &format!("Lines total/split/joined/realigned/skipped: {}/{}/0/{}/{}", st.total, st.split, st.realigned, st.skipped));
    eprintln!(
        "Lines   total/split/joined/realigned/skipped:\t{}/{}/0/{}/{}",
        st.total, st.split, st.realigned, st.skipped
    );
    Ok(())
}
