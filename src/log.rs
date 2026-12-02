//! The run log. `info!` messages go to stderr and to `PREFIX.log`;
//! `detail!` messages (settings, chromosome lists, family scores, the
//! reasoning behind each decision, per-chromosome tables) go to the log
//! always and to stderr with `-v`. Log lines carry the seconds since start.

use std::io::Write;
use std::sync::{Mutex, OnceLock};
use std::time::Instant;

struct Log {
    file: Option<std::io::BufWriter<std::fs::File>>,
    verbose: bool,
    t0: Instant,
}

static LOG: OnceLock<Mutex<Log>> = OnceLock::new();

/// Starts logging to `path` (if given); `verbose` also prints details.
pub fn init(path: Option<&std::path::Path>, verbose: bool) -> anyhow::Result<()> {
    let file = match path {
        Some(p) => Some(std::io::BufWriter::new(std::fs::File::create(p)?)),
        None => None,
    };
    let _ = LOG.set(Mutex::new(Log { file, verbose, t0: Instant::now() }));
    Ok(())
}

fn write(msg: &str, to_stderr: bool) {
    let Some(m) = LOG.get() else {
        if to_stderr {
            eprintln!("cdet: {msg}");
        }
        return;
    };
    let mut l = m.lock().unwrap_or_else(|e| e.into_inner());
    if to_stderr || l.verbose {
        eprintln!("cdet: {msg}");
    }
    let t = l.t0.elapsed().as_secs_f64();
    if let Some(f) = l.file.as_mut() {
        for line in msg.lines() {
            let _ = writeln!(f, "[{t:8.1}s] {line}");
        }
    }
}

/// A message for stderr and the log.
pub fn info_line(msg: &str) {
    write(msg, true);
}

/// A message for the log (and stderr with -v).
pub fn detail_line(msg: &str) {
    write(msg, false);
}

/// Flushes the log file.
pub fn flush() {
    if let Some(m) = LOG.get() {
        let mut l = m.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(f) = l.file.as_mut() {
            let _ = f.flush();
        }
    }
}

/// The current time in UTC, as "YYYY-MM-DD HH:MM:SS UTC".
pub fn utc_now() -> String {
    utc(std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs() as i64).unwrap_or(0))
}

/// Seconds since 1970 as a UTC date and time.
fn utc(secs: i64) -> String {
    let (days, rem) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    // civil date from days since 1970-01-01 (Howard Hinnant's algorithm)
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!("{y:04}-{m:02}-{d:02} {:02}:{:02}:{:02} UTC", rem / 3600, rem / 60 % 60, rem % 60)
}

/// Peak resident memory of this process (Linux), for the log's last line.
pub fn peak_memory() -> String {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| s.lines().find(|l| l.starts_with("VmHWM:")).map(|l| l.trim_start_matches("VmHWM:").trim().to_string()))
        .map(|kb| {
            let k: f64 = kb.trim_end_matches(" kB").trim().parse().unwrap_or(0.0);
            format!("{:.1} GB", k / 1e6)
        })
        .unwrap_or_else(|| "unknown".into())
}

macro_rules! info {
    ($($t:tt)*) => { $crate::log::info_line(&format!($($t)*)) };
}

macro_rules! detail {
    ($($t:tt)*) => { $crate::log::detail_line(&format!($($t)*)) };
}

pub(crate) use {detail, info};

#[cfg(test)]
mod tests {
    #[test]
    fn utc_dates() {
        assert_eq!(super::utc(0), "1970-01-01 00:00:00 UTC");
        assert_eq!(super::utc(951_782_400), "2000-02-29 00:00:00 UTC");
        assert_eq!(super::utc(1_796_211_727), "2026-12-02 11:42:07 UTC");
    }
}
