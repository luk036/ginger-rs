//! Logging utilities for the ginger library.
//!
//! Mirrors `ginger/logger.hpp` in ginger-cpp. The C++ implementation wraps
//! spdlog; the Rust port keeps the same observable behaviour with a tiny
//! file-backed logger that appends `Ginger message: ...` lines to
//! `ginger.log`, flushing after every write. This avoids pulling in a logging
//! framework for a single helper.

use std::fs::{File, OpenOptions};
use std::io::Write;
use std::path::Path;
use std::sync::{Mutex, OnceLock};

/// Path of the log file (mirrors ginger-cpp's `ginger.log`).
pub const LOG_FILE: &str = "ginger.log";

fn open_log_file() -> Option<Mutex<File>> {
    let path = std::env::var_os("GINGER_LOG").unwrap_or_else(|| LOG_FILE.into());
    OpenOptions::new()
        .create(true)
        .append(true)
        .open(Path::new(&path))
        .ok()
        .map(Mutex::new)
}

fn file_logger() -> &'static Option<Mutex<File>> {
    static LOGGER: OnceLock<Option<Mutex<File>>> = OnceLock::new();
    LOGGER.get_or_init(open_log_file)
}

/// Log a message to `ginger.log` at info level.
///
/// The logger is initialised once (on the first call) and flushes after every
/// message, matching the C++ `log_with_spdlog` helper. Failures to open or
/// write the log file are ignored — logging must never abort a solver.
///
/// # Examples
///
/// ```
/// use ginger::logger::log_with_spdlog;
///
/// log_with_spdlog("starting polynomial root finding");
/// ```
pub fn log_with_spdlog(message: &str) {
    if let Some(logger) = file_logger() {
        if let Ok(mut file) = logger.lock() {
            let _ = writeln!(file, "Ginger message: {message}");
            let _ = file.flush();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_log_with_spdlog_does_not_panic() {
        log_with_spdlog("Test message 1");
        log_with_spdlog("Test message 2");
        let path = std::env::var_os("GINGER_LOG").unwrap_or_else(|| LOG_FILE.into());
        let content = std::fs::read_to_string(path).unwrap_or_default();
        assert!(content.contains("Ginger message: Test message 1"));
    }
}
