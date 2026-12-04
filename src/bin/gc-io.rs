//! Kommandozeile von gc-io: bgzip, tabix, view, index.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::process::ExitCode;

use gc_io::bgzf;

fn usage() -> ExitCode {
    eprintln!(
        "gc-io {}\n\nBefehle:\n  bgzip [-d] [-c] [-@ N] [-l STUFE] [DATEI]   BGZF packen/entpacken\n  tabix [-p vcf|bed|gff|sam] [-C] [-m MIN_SHIFT] [-@ N] DATEI     Index bauen\n  tabix [-h] [-H] DATEI REGION...                                 Bereiche lesen\n",
        gc_io::VERSION
    );
    ExitCode::from(2)
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(cmd) = args.first() else { return usage() };
    let res = match cmd.as_str() {
        "bgzip" => cmd_bgzip(&args[1..]),
        "tabix" => cmd_tabix(&args[1..]),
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
    let out: Box<dyn Write + Send> = if stdout || input.is_none() {
        Box::new(io::stdout())
    } else {
        let p = input.as_ref().unwrap();
        let o = if decompress {
            p.strip_suffix(".gz").map(str::to_string).ok_or_else(|| io::Error::other("Endung .gz fehlt"))?
        } else {
            format!("{p}.gz")
        };
        Box::new(File::create(o)?)
    };
    let out = BufWriter::with_capacity(1 << 20, out);
    if decompress {
        let mut out = out;
        if threads > 1 {
            let mut r = bgzf::MtReader::new(BufReader::with_capacity(1 << 20, inp), threads);
            io::copy(&mut r, &mut out)?;
        } else {
            let mut r = bgzf::Reader::new(BufReader::with_capacity(1 << 20, inp));
            io::copy(&mut r, &mut out)?;
        }
        out.into_inner().map_err(|e| e.into_error())?.flush()?;
    } else {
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
                conf = Some(Conf::preset(&args[i]).ok_or_else(|| io::Error::other("unbekannte Vorgabe"))?);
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
