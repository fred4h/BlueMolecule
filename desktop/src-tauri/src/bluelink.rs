//! The Blue link (docs/blue-link.md): files that the Blue suite's apps (BlueMolecule, BlueMolPlot, BlueMolDraft)
//! hand each other. "Send to …" writes the link into a folder of its own and starts the other app with it; that app
//! takes it as a file named on its command line (a running app gets it through its single-instance handler, and
//! macOS delivers it as an "opened" event). The apps find each other through a small register, apps.json in the
//! user's data folder, that each one updates when it starts. The same file is in all three apps.

use serde::Serialize;
use serde_json::{json, Map, Value};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, SystemTime, UNIX_EPOCH};
use tauri::{AppHandle, Manager};

/// One of the apps: its key in the register, its name, the extension of the links it opens, its macOS bundle
/// identifier and the names of its program.
pub struct BlueApp {
    pub key: &'static str,
    pub name: &'static str,
    pub ext: &'static str,
    pub bundle_id: &'static str,
    pub bins: &'static [&'static str],
}

pub const APPS: [BlueApp; 3] = [
    BlueApp { key: "bluemolecule", name: "BlueMolecule", ext: "bmollink", bundle_id: "org.bluemolecule.BlueMolecule", bins: &["bluemolecule"] },
    BlueApp { key: "bluemolplot", name: "BlueMolPlot", ext: "bplotlink", bundle_id: "org.blueplot.BluePlot", bins: &["blueplot", "bluemolplot"] },
    BlueApp { key: "bluemoldraft", name: "BlueMolDraft", ext: "bdraftlink", bundle_id: "org.bluemoldraft.BlueMolDraft", bins: &["bluemoldraft"] },
];

/// Links larger than this are refused (a link is a hand-over, not an archive).
const LINK_MAX: usize = 64 * 1024 * 1024;

pub fn app_of(key: &str) -> Option<&'static BlueApp> {
    APPS.iter().find(|a| a.key == key)
}

#[derive(Serialize)]
pub struct LinkReply {
    pub ok: bool,
    pub path: Option<String>,
    pub how: Option<String>,
    pub error: Option<String>,
}

fn register_path(app: &AppHandle) -> Option<PathBuf> {
    app.path().data_dir().ok().map(|d| d.join("blue-suite").join("apps.json"))
}

/// This app as the others should start it: the AppImage file (not its temporary mount), the .app bundle on macOS,
/// else the program itself.
fn own_launch_path() -> Option<PathBuf> {
    if let Some(p) = std::env::var_os("APPIMAGE") {
        return Some(PathBuf::from(p));
    }
    let exe = std::env::current_exe().ok()?;
    #[cfg(target_os = "macos")]
    {
        // …/BlueMolecule.app/Contents/MacOS/bluemolecule → …/BlueMolecule.app
        if let Some(bundle) = exe.ancestors().find(|p| p.extension().map(|e| e == "app").unwrap_or(false)) {
            return Some(bundle.to_path_buf());
        }
    }
    Some(exe)
}

/// Writes this app into the register (when it starts), so that the other apps can start it.
pub fn register_self(app: &AppHandle, key: &str) {
    let (Some(reg), Some(me)) = (register_path(app), own_launch_path()) else { return };
    let mut map: Map<String, Value> = std::fs::read(&reg).ok().and_then(|b| serde_json::from_slice(&b).ok()).unwrap_or_default();
    map.insert(key.to_string(), json!({ "path": me.display().to_string(), "version": app.package_info().version.to_string() }));
    if let Some(dir) = reg.parent() {
        let _ = std::fs::create_dir_all(dir);
    }
    let tmp = reg.with_extension(format!("json.{}", std::process::id()));
    if std::fs::write(&tmp, serde_json::to_vec_pretty(&Value::Object(map)).unwrap_or_default()).is_ok() {
        let _ = std::fs::rename(&tmp, &reg);
    }
}

/// A new folder for one link, in the links' folder of the temporary folder; links older than a day are removed.
fn link_folder() -> std::io::Result<PathBuf> {
    let base = std::env::temp_dir().join("blue-suite-links");
    std::fs::create_dir_all(&base)?;
    if let Ok(rd) = std::fs::read_dir(&base) {
        let old = SystemTime::now() - Duration::from_secs(86400);
        for e in rd.flatten() {
            if e.metadata().and_then(|m| m.modified()).map(|t| t < old).unwrap_or(false) {
                let _ = std::fs::remove_dir_all(e.path());
            }
        }
    }
    let stamp = SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0);
    let dir = base.join(format!("{}-{}", stamp, std::process::id()));
    std::fs::create_dir_all(&dir)?;
    Ok(dir)
}

/// Programs started from an AppImage inherit its environment (library and data paths inside its temporary mount);
/// another app must not, or it could load this one's libraries, which vanish when this app ends.
fn clean_env(cmd: &mut Command) {
    let Some(appdir) = std::env::var_os("APPDIR") else { return };
    let appdir = appdir.to_string_lossy().into_owned();
    if appdir.is_empty() {
        return;
    }
    for k in ["APPDIR", "APPIMAGE", "ARGV0", "OWD"] {
        cmd.env_remove(k);
    }
    for (k, v) in std::env::vars_os() {
        let v = v.to_string_lossy().into_owned();
        if v.contains(&appdir) {
            let kept: Vec<&str> = v.split(':').filter(|p| !p.is_empty() && !p.starts_with(appdir.as_str())).collect();
            if kept.is_empty() {
                cmd.env_remove(&k);
            } else {
                cmd.env(&k, kept.join(":"));
            }
        }
    }
}

fn spawn(program: &Path, file: &Path) -> bool {
    if !program.is_file() {
        return false;
    }
    let mut cmd = Command::new(program);
    cmd.arg(file);
    clean_env(&mut cmd);
    cmd.spawn().is_ok()
}

#[cfg(target_os = "macos")]
fn open_mac(args: &[&std::ffi::OsStr]) -> bool {
    Command::new("/usr/bin/open").args(args).status().map(|s| s.success()).unwrap_or(false)
}

#[cfg(target_os = "linux")]
fn on_path(name: &str) -> Option<PathBuf> {
    let paths = std::env::var_os("PATH")?;
    std::env::split_paths(&paths).map(|d| d.join(name)).find(|p| p.is_file())
}

/// Starts `target` with the link file: where it last registered, else where it is usually installed (Windows: then by
/// the file type its installer registers). Returns how, or why it could not.
fn launch(app: &AppHandle, target: &BlueApp, file: &Path) -> Result<String, String> {
    let registered = register_path(app)
        .and_then(|r| std::fs::read(r).ok())
        .and_then(|b| serde_json::from_slice::<Value>(&b).ok())
        .and_then(|v| v.get(target.key).and_then(|e| e.get("path")).and_then(|p| p.as_str()).map(PathBuf::from))
        .filter(|p| p.exists());
    if let Some(p) = registered {
        #[cfg(target_os = "macos")]
        {
            if p.extension().map(|e| e == "app").unwrap_or(false)
                && open_mac(&[std::ffi::OsStr::new("-a"), p.as_os_str(), file.as_os_str()])
            {
                return Ok("registered".into());
            }
        }
        if spawn(&p, file) {
            return Ok("registered".into());
        }
    }
    #[cfg(target_os = "macos")]
    {
        if open_mac(&[std::ffi::OsStr::new("-b"), std::ffi::OsStr::new(target.bundle_id), file.as_os_str()]) {
            return Ok("installed".into());
        }
    }
    #[cfg(target_os = "linux")]
    {
        for b in target.bins {
            if let Some(p) = on_path(b) {
                if spawn(&p, file) {
                    return Ok("installed".into());
                }
            }
        }
    }
    #[cfg(target_os = "windows")]
    {
        let mut roots: Vec<PathBuf> = Vec::new();
        for v in ["LOCALAPPDATA", "ProgramFiles"] {
            if let Some(d) = std::env::var_os(v) {
                roots.push(PathBuf::from(d));
            }
        }
        for r in roots {
            for b in target.bins {
                if spawn(&r.join(target.name).join(format!("{}.exe", b)), file) {
                    return Ok("installed".into());
                }
            }
        }
        use tauri_plugin_opener::OpenerExt;
        if app.opener().open_path(file.display().to_string(), None::<&str>).is_ok() {
            return Ok("file type".into());
        }
    }
    Err(format!(
        "{} was not found on this computer. Start it once (the Blue apps then find each other), or open {} with its File → Open.",
        target.name,
        file.display()
    ))
}

/// "Send to …": writes the link (JSON text) for `target` and starts that app with it.
pub fn send(app: &AppHandle, from: &str, target: &str, name: &str, data: &str) -> LinkReply {
    let fail = |path: Option<String>, e: String| LinkReply { ok: false, path, how: None, error: Some(e) };
    let Some(t) = app_of(target) else { return fail(None, format!("Unknown Blue app: {}", target)) };
    if t.key == from {
        return fail(None, "A link to this app itself is opened with File → Open.".into());
    }
    if data.len() > LINK_MAX {
        return fail(None, "The link is larger than 64 MB.".into());
    }
    let stem: String = name
        .trim_end_matches(&format!(".{}", t.ext))
        .chars()
        .filter(|c| c.is_ascii_alphanumeric() || "._+-".contains(*c))
        .take(80)
        .collect();
    let stem = stem.trim_matches('.');
    let stem = if stem.is_empty() { "blue-link" } else { stem };
    let path = match link_folder() {
        Ok(d) => d.join(format!("{}.{}", stem, t.ext)),
        Err(e) => return fail(None, format!("Could not make a folder for the link: {}", e)),
    };
    if let Err(e) = std::fs::write(&path, data.as_bytes()) {
        return fail(None, format!("Could not write {}: {}", path.display(), e));
    }
    let shown = Some(path.display().to_string());
    match launch(app, t, &path) {
        Ok(how) => LinkReply { ok: true, path: shown, how: Some(how), error: None },
        Err(e) => fail(shown, e),
    }
}
