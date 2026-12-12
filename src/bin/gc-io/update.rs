//! Update from GitHub releases, built into the program itself.
//!
//! * `TOOL update` looks for a newer release, downloads the package of this system and replaces
//!   the program files in the folder of the program (the reference and the results stay untouched).
//!   `TOOL update --check` only looks: exit code 0 = up to date, 10 = newer release available.
//! * At the start of a run in a terminal the program asks GitHub (3 s at most) and offers a newer
//!   release ("[j/N]", default no); after the update the same run starts again with the new version.
//!   Without a terminal (pipelines, apps) nothing is asked and nothing goes to the network.
//! * TOOL_NO_UPDATE=1 (e.g. HLA_WGS_NO_UPDATE=1) switches the check at the start off. Nothing about you or your data is sent:
//!   the only request is GET api.github.com/repos/OWNER/TOOL/releases/latest.
//!
//! The same file is used in hla-wgs, kir-wgs, lpa-wgs and brca12-wgs; only `TOOL` differs. In gc-io
//! the check at the start runs at most once a day.

use std::io::{IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

pub struct Tool {
    /// program and repository name, e.g. "hla-wgs"
    pub name: &'static str,
    /// start of the package names of a release, e.g. "hla-wgs" (hla-wgs-macos.zip) or "brca12-wgs-2"
    pub package: &'static str,
    /// GitHub owner/name
    pub repo: &'static str,
    /// environment variable that switches the check at the start off, e.g. HLA_WGS_NO_UPDATE
    pub no_update: &'static str,
    /// environment variable of the language (de|en), e.g. HLA_WGS_LANG
    pub lang: &'static str,
    pub version: &'static str,
}

fn de(t: &Tool) -> bool {
    let v = std::env::var(t.lang).ok().or_else(|| std::env::var("LC_ALL").ok()).or_else(|| std::env::var("LANG").ok()).unwrap_or_default();
    v.to_ascii_lowercase().starts_with("de")
}

fn tr<'a>(t: &Tool, de_text: &'a str, en_text: &'a str) -> &'a str {
    if de(t) { de_text } else { en_text }
}

/// version as comparable number; a release is newer than a development build of the same number
fn newer(latest: &str, cur: &str) -> bool {
    fn num(v: &str) -> (u64, u64, u64, bool) {
        let v = v.trim().trim_start_matches('v');
        let pre = v.contains('-');
        let core = v.split(['-', '+']).next().unwrap_or("");
        let mut p = core.split('.').map(|x| x.parse::<u64>().unwrap_or(0));
        (p.next().unwrap_or(0), p.next().unwrap_or(0), p.next().unwrap_or(0), pre)
    }
    let (a, b) = (num(latest), num(cur));
    if (a.0, a.1, a.2) != (b.0, b.1, b.2) {
        return (a.0, a.1, a.2) > (b.0, b.1, b.2);
    }
    !a.3 && b.3
}

/// HTTP GET with curl (macOS, Windows 10+, most Linux) or wget; to stdout when `out` is None
fn http(url: &str, out: Option<&Path>, secs: u32, accept_json: bool) -> Result<Vec<u8>, String> {
    let curl = if cfg!(windows) { "curl.exe" } else { "curl" };
    let mut c = Command::new(curl);
    c.args(["-fsSL", "--max-time", &secs.to_string(), "-A", "pjlabs-update"]);
    if accept_json {
        c.args(["-H", "Accept: application/vnd.github+json"]);
    }
    if let Some(o) = out {
        c.arg("-o").arg(o);
    }
    c.arg(url);
    match c.output() {
        Ok(o) if o.status.success() => return Ok(o.stdout),
        Ok(o) => return Err(format!("curl: {}", String::from_utf8_lossy(&o.stderr).trim())),
        Err(_) => {}
    }
    let mut w = Command::new("wget");
    w.args(["-q", "-T", &secs.to_string(), "-t", "1"]);
    if accept_json {
        w.arg("--header=Accept: application/vnd.github+json");
    }
    match out {
        Some(o) => w.arg("-O").arg(o),
        None => w.args(["-O", "-"]),
    };
    w.arg(url);
    match w.output() {
        Ok(o) if o.status.success() => Ok(o.stdout),
        Ok(o) => Err(format!("wget: {}", String::from_utf8_lossy(&o.stderr).trim())),
        Err(_) => Err("neither curl nor wget found".into()),
    }
}

/// tag of the newest release without "v", or None (offline, rate limit, no release)
pub fn latest(t: &Tool, secs: u32) -> Option<String> {
    let body = http(&format!("https://api.github.com/repos/{}/releases/latest", t.repo), None, secs, true).ok()?;
    let v: serde_json::Value = serde_json::from_slice(&body).ok()?;
    let tag = v.get("tag_name")?.as_str()?.trim().trim_start_matches('v').to_string();
    (!tag.is_empty()).then_some(tag)
}

/// packages of a release, best first, for this system: (asset, unpack with tar instead of zip)
fn assets(t: &Tool) -> Vec<String> {
    let n = t.package;
    if cfg!(target_os = "macos") {
        vec![format!("{n}-macos.zip"), format!("{n}-macos.tar.gz")]
    } else if cfg!(windows) {
        vec![format!("{n}-windows-x86_64.zip")]
    } else if cfg!(all(target_os = "linux", target_arch = "x86_64")) {
        vec![format!("{n}-linux-x86_64.tar.gz"), format!("{n}-linux-x86_64.zip")]
    } else {
        vec![]
    }
}

fn unpack(archive: &Path, dir: &Path) -> Result<(), String> {
    let a = archive.to_string_lossy();
    let mut tries: Vec<Command> = Vec::new();
    if a.ends_with(".tar.gz") {
        let mut c = Command::new("tar");
        c.arg("xzf").arg(archive).arg("-C").arg(dir);
        tries.push(c);
    } else {
        if cfg!(target_os = "macos") {
            let mut c = Command::new("ditto");
            c.args(["-x", "-k"]).arg(archive).arg(dir);
            tries.push(c);
        }
        let mut c = Command::new("unzip");
        c.args(["-o", "-q"]).arg(archive).arg("-d").arg(dir);
        tries.push(c);
        // Windows 10+: tar.exe (bsdtar) reads ZIP files
        let mut c = Command::new("tar");
        c.arg("xf").arg(archive).arg("-C").arg(dir);
        tries.push(c);
    }
    for mut c in tries {
        if let Ok(o) = c.output() {
            if o.status.success() {
                return Ok(());
            }
        }
    }
    Err(format!("cannot unpack {a}"))
}

fn exe_name(t: &Tool) -> String {
    if cfg!(windows) { format!("{}.exe", t.name) } else { t.name.to_string() }
}

fn find_pkg(dir: &Path, exe: &str, depth: u32) -> Option<PathBuf> {
    if dir.join(exe).is_file() {
        return Some(dir.to_path_buf());
    }
    if depth == 0 {
        return None;
    }
    for e in std::fs::read_dir(dir).ok()?.flatten() {
        if e.path().is_dir() {
            if let Some(p) = find_pkg(&e.path(), exe, depth - 1) {
                return Some(p);
            }
        }
    }
    None
}

/// copies every file of the package over its copy in `to`; each file is written beside its target
/// and renamed onto it, so a running start file or program keeps its old copy until it ends
fn install_tree(from: &Path, to: &Path, exe: &str) -> Result<(), String> {
    std::fs::create_dir_all(to).map_err(|e| format!("{}: {e}", to.display()))?;
    for e in std::fs::read_dir(from).map_err(|e| e.to_string())?.flatten() {
        let src = e.path();
        let name = e.file_name();
        let dst = to.join(&name);
        if src.is_dir() {
            install_tree(&src, &dst, exe)?;
            continue;
        }
        let tmp = to.join(format!(".{}.update", name.to_string_lossy()));
        std::fs::copy(&src, &tmp).map_err(|e| format!("{}: {e}", tmp.display()))?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            if let Ok(m) = std::fs::metadata(&src) {
                let mode = m.permissions().mode() | if name == exe || src.extension().is_some_and(|x| x == "command" || x == "sh") { 0o755 } else { 0 };
                let _ = std::fs::set_permissions(&tmp, std::fs::Permissions::from_mode(mode));
            }
        }
        // Windows cannot replace a running program, but it can rename it
        if cfg!(windows) && dst.exists() && name == exe {
            let old = to.join(format!("{exe}.old"));
            let _ = std::fs::remove_file(&old);
            std::fs::rename(&dst, &old).map_err(|e| format!("{}: {e}", dst.display()))?;
        }
        std::fs::rename(&tmp, &dst).map_err(|e| {
            let _ = std::fs::remove_file(&tmp);
            format!("{}: {e}", dst.display())
        })?;
    }
    Ok(())
}

/// folder of this program; None for a build in a source checkout (update there with git and cargo)
fn program_dir() -> Result<PathBuf, String> {
    let exe = std::env::current_exe().and_then(|p| p.canonicalize()).map_err(|e| e.to_string())?;
    let dir = exe.parent().ok_or("no program folder")?.to_path_buf();
    let s = dir.to_string_lossy().replace('\\', "/");
    if s.contains("/target/release") || s.contains("/target/debug") || s.ends_with("/target") {
        return Err("source build".into());
    }
    Ok(dir)
}

/// downloads release `ver` and installs it into the folder of this program
pub fn install(t: &Tool, ver: &str) -> Result<PathBuf, String> {
    let dir = program_dir()?;
    let exe = exe_name(t);
    let tmp = std::env::temp_dir().join(format!("{}-update-{}", t.name, std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(tmp.join("x")).map_err(|e| e.to_string())?;
    let res = (|| {
        let mut last = "no package for this system".to_string();
        for a in assets(t) {
            let file = tmp.join(&a);
            let url = format!("https://github.com/{}/releases/download/v{ver}/{a}", t.repo);
            eprint!("  {} {a} …", tr(t, "Lade", "Downloading"));
            let _ = std::io::stderr().flush();
            match http(&url, Some(&file), 600, false).and_then(|_| unpack(&file, &tmp.join("x"))) {
                Ok(()) => {
                    eprintln!(" ✓");
                    let pkg = find_pkg(&tmp.join("x"), &exe, 3).ok_or("program missing in the package")?;
                    install_tree(&pkg, &dir, &exe)?;
                    #[cfg(target_os = "macos")]
                    {
                        let _ = Command::new("xattr").args(["-dr", "com.apple.quarantine"]).arg(&dir).output();
                    }
                    return Ok(dir.clone());
                }
                Err(e) => {
                    eprintln!(" ✗");
                    last = e;
                }
            }
        }
        Err(last)
    })();
    let _ = std::fs::remove_dir_all(&tmp);
    res
}

/// `TOOL update [--check]`
pub fn run(t: &Tool, args: &[String]) {
    let check_only = args.iter().any(|a| a == "--check");
    let Some(lat) = latest(t, 15) else {
        eprintln!("{}", tr(t, "GitHub nicht erreichbar oder kein Release gefunden.", "GitHub not reachable or no release found."));
        std::process::exit(3);
    };
    if !newer(&lat, t.version) {
        println!("{} {} {}", t.name, t.version, tr(t, "ist aktuell.", "is up to date."));
        return;
    }
    println!("{}: {} → {lat}", tr(t, "Neue Version verfügbar", "New version available"), t.version);
    if check_only {
        println!("  {} update   https://github.com/{}/releases/latest", t.name, t.repo);
        std::process::exit(10);
    }
    match install(t, &lat) {
        Ok(dir) => println!("{} {lat} {} {}", t.name, tr(t, "installiert in", "installed in"), dir.display()),
        Err(e) if e == "source build" => {
            eprintln!("{}", tr(t, "Dieses Programm wurde aus dem Quelltext gebaut: dort mit git pull und cargo build --release aktualisieren.", "This program was built from source: update it there with git pull and cargo build --release."));
            std::process::exit(4);
        }
        Err(e) => {
            eprintln!("{}: {e}", tr(t, "Update fehlgeschlagen", "Update failed"));
            eprintln!("  https://github.com/{}/releases/latest", t.repo);
            std::process::exit(5);
        }
    }
}

/// at the start of a run: in a terminal ask for a newer release and, after the update, run the same
/// command again with the new program. Returns when there is nothing to do.
pub fn on_start(t: &Tool) {
    // Windows leaves the replaced program behind as TOOL.exe.old
    if cfg!(windows) {
        if let Ok(e) = std::env::current_exe() {
            let _ = std::fs::remove_file(e.with_extension("exe.old"));
        }
    }
    let off = std::env::var(t.no_update).is_ok_and(|v| v == "1");
    if off || !std::io::stdin().is_terminal() || !std::io::stderr().is_terminal() || program_dir().is_err() {
        return;
    }
    // gc-io is a small command that runs often: ask GitHub at most once a day
    let stamp = std::env::temp_dir().join(format!("{}-update-check", t.name));
    let fresh = std::fs::metadata(&stamp).and_then(|m| m.modified()).ok().and_then(|m| m.elapsed().ok()).is_some_and(|e| e.as_secs() < 86_400);
    if fresh {
        return;
    }
    let _ = std::fs::write(&stamp, b"");
    let Some(lat) = latest(t, 3) else { return };
    if !newer(&lat, t.version) {
        return;
    }
    eprintln!();
    eprintln!("  {}: {} → {lat}", tr(t, "Neue Version verfügbar", "New version available"), t.version);
    eprint!("  {} ", tr(t, "Jetzt aktualisieren? [j/N]", "Update now? [y/N]"));
    let _ = std::io::stderr().flush();
    let mut yn = String::new();
    if std::io::stdin().read_line(&mut yn).is_err() || !matches!(yn.trim().chars().next(), Some('j' | 'J' | 'y' | 'Y')) {
        eprintln!("  {} {}=1)", tr(t, "Weiter mit der installierten Version (Prüfung abschalten:", "Continuing with the installed version (switch the check off:"), t.no_update);
        eprintln!();
        return;
    }
    match install(t, &lat) {
        Ok(dir) => {
            eprintln!("  ✓ {} {lat}", t.name);
            eprintln!();
            let prog = dir.join(exe_name(t));
            let mut c = Command::new(&prog);
            c.args(std::env::args_os().skip(1)).env(t.no_update, "1");
            #[cfg(unix)]
            {
                use std::os::unix::process::CommandExt;
                let e = c.exec();
                eprintln!("{}: {e}", prog.display());
                std::process::exit(1);
            }
            #[cfg(not(unix))]
            {
                let code = c.status().map(|s| s.code().unwrap_or(1)).unwrap_or(1);
                std::process::exit(code);
            }
        }
        Err(e) => {
            eprintln!("  {}: {e}", tr(t, "Update fehlgeschlagen, weiter mit der installierten Version", "Update failed, continuing with the installed version"));
            eprintln!();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::newer;

    #[test]
    fn version_order() {
        assert!(newer("1.3.0", "1.2.0"));
        assert!(newer("v1.10.0", "1.9.9"));
        assert!(newer("1.3.0", "1.3.0-dev"));
        assert!(!newer("1.3.0", "1.3.0"));
        assert!(!newer("1.2.9", "1.3.0"));
        assert!(!newer("1.3.0-rc1", "1.3.0"));
    }
}
