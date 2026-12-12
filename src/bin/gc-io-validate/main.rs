//! gc-io-validate: every number in the paper, the README and the function figure comes from here.
//!
//!     gc-io-validate bench --data DIR --out validation/results/SET [--cases validation/cases.tsv] …
//!     gc-io-validate paper [--version V] [--date D] [--doi DOI] [--html OUT.html] > OUT.pdf
//!
//! See docs/manual/validate.md and validation/README.md.

mod bench;
mod md5;
mod paper;
#[cfg(feature = "paper")]
mod typ;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let a: Vec<&str> = args.iter().map(|s| s.as_str()).collect();
    match a.first() {
        Some(&"bench") => bench::main(&a[1..]),
        Some(&"paper") => paper::main(&a[1..]),
        Some(&"--version") => println!("gc-io-validate {}", gc_io::VERSION),
        _ => {
            eprintln!("usage: gc-io-validate bench --data DIR --out DIR [--cases FILE] [--repeat N] [--only ID,…] [--threads 1,4] [--gcio PATH]\n       gc-io-validate paper [--version V] [--date D] [--doi DOI] [--html OUT.html] > OUT.pdf");
            std::process::exit(2);
        }
    }
}
