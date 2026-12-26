//! Shared argument checks of the commands.
//!
//! Before, an unknown option such as `view -i EXPR` was taken as the input or as a region and
//! ended with "No such file or directory: INFO/AF>0.01"; an option at the very end (`view x.vcf
//! -o`) panicked; `-O x` silently wrote VCF; `bgzip -@ x` silently used one thread. Now each of
//! these is a usage error that names the option and ends with exit code 2.
//! `GCIO_ARGS=0` restores the old lenient reading.

use std::io;

/// Strict checks are on unless `GCIO_ARGS=0`.
pub fn strict() -> bool {
    std::env::var("GCIO_ARGS").map_or(true, |v| v != "0")
}

/// A usage error: `main` ends with exit code 2 for this kind.
pub fn usage_error(m: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, m.into())
}

/// The value after option `opt` at `args[*i]`; moves `i` onto it.
pub fn value<'a>(args: &'a [String], i: &mut usize, opt: &str) -> io::Result<&'a str> {
    *i += 1;
    args.get(*i)
        .map(String::as_str)
        .ok_or_else(|| usage_error(format!("option {opt} needs a value")))
}

/// A number after option `opt`; `lenient` is the old fallback for an unreadable value.
pub fn number<T: std::str::FromStr>(args: &[String], i: &mut usize, opt: &str, lenient: Option<T>) -> io::Result<T> {
    let v = value(args, i, opt)?;
    match v.parse() {
        Ok(n) => Ok(n),
        Err(_) => match lenient {
            Some(d) if !strict() => Ok(d),
            _ => Err(usage_error(format!("option {opt} needs a number, not `{v}`"))),
        },
    }
}

/// The output type letter of `-O`: v, z, b or u.
pub fn out_fmt(v: &str) -> io::Result<gc_io::vcf::OutFmt> {
    use gc_io::vcf::OutFmt;
    let lenient = !strict();
    let mut c = v.chars();
    let f = match c.next() {
        Some('v') => OutFmt::V,
        Some('z') => OutFmt::Z,
        Some('b') => OutFmt::B,
        Some('u') => OutFmt::U,
        _ if lenient => OutFmt::V,
        _ => return Err(usage_error(format!("-O takes v, z, b or u, not `{v}`"))),
    };
    if c.next().is_some() && !lenient {
        return Err(usage_error(format!(
            "-O {v}: a compression level after the type is not supported yet (give only v, z, b or u)"
        )));
    }
    Ok(f)
}

/// Whether `s` looks like an option (starts with `-` and is not `-` alone, which is standard input).
pub fn is_option(s: &str) -> bool {
    strict() && s.len() > 1 && s.starts_with('-')
}

/// The error for an option the command does not know.
pub fn unknown(cmd: &str, s: &str) -> io::Error {
    usage_error(format!("{cmd}: unknown option {s} (see `gc-io --help`)"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn a(v: &[&str]) -> Vec<String> {
        v.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn missing_value_and_bad_number() {
        let v = a(&["-o"]);
        let mut i = 0;
        let e = value(&v, &mut i, "-o").unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::InvalidInput);
        assert!(e.to_string().contains("-o needs a value"));
        let v = a(&["-@", "x"]);
        let mut i = 0;
        assert!(number::<usize>(&v, &mut i, "-@", Some(1)).is_err());
        let v = a(&["-@", "4"]);
        let mut i = 0;
        assert_eq!(number::<usize>(&v, &mut i, "-@", Some(1)).unwrap(), 4);
        assert_eq!(i, 1);
    }

    #[test]
    fn output_types() {
        assert!(out_fmt("z").is_ok() && out_fmt("u").is_ok());
        assert!(out_fmt("x").is_err());
        assert!(out_fmt("z9").is_err());
        assert!(is_option("-i") && !is_option("-") && !is_option("chr1:1-2"));
    }
}
