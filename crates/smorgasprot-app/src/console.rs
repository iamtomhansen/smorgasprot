//! In-app console: a timestamped log that handlers and panels write to. The status bar shows the
//! newest entry as a banner; the console window shows the full history.

use crate::platform::clock::{self, LocalTime};
use std::time::Duration;

/// Oldest entries are dropped beyond this many.
const MAX_ENTRIES: usize = 500;
/// Longest entry kept, in characters; egui lays out displayed text every frame, so a runaway
/// message would stall the UI.
const MAX_ENTRY_CHARS: usize = 2000;

/// Severity of a [`ConsoleEntry`], which also picks its color.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Severity {
    Info,
    Success,
    Warning,
    Error,
}

/// One logged message.
#[derive(Clone, Debug)]
pub struct ConsoleEntry {
    /// egui time (s) when logged; drives the status-bar banner's expiry.
    pub time: f64,
    /// Local time of day when logged, if the platform reports it.
    pub clock: Option<LocalTime>,
    /// How long the reported work took, for entries that finish timed work.
    pub elapsed: Option<Duration>,
    pub severity: Severity,
    pub text: String,
}

/// Message log plus the status-bar banner state.
#[derive(Clone, Debug, Default)]
pub struct Console {
    entries: Vec<ConsoleEntry>,
    /// Frame time stamped onto new entries, so writers never pass a clock.
    now: f64,
    /// Number of entries when the banner was last dismissed; newer entries show again.
    dismissed_through: usize,
}

impl Console {
    /// Advances the clock used to stamp new entries; call once per frame before panels run.
    pub fn tick(&mut self, now: f64) {
        self.now = now;
    }

    pub fn log(&mut self, severity: Severity, text: impl Into<String>) {
        self.push(severity, text.into(), None);
    }

    /// Logs the success of work that took `elapsed`.
    pub fn success_after(&mut self, text: impl Into<String>, elapsed: Duration) {
        self.push(Severity::Success, text.into(), Some(elapsed));
    }

    fn push(&mut self, severity: Severity, mut text: String, elapsed: Option<Duration>) {
        if let Some((cut, _)) = text.char_indices().nth(MAX_ENTRY_CHARS) {
            let dropped = text[cut..].chars().count();
            text.truncate(cut);
            text.push_str(&format!("… ({dropped} more characters)"));
        }
        if self.entries.len() == MAX_ENTRIES {
            self.entries.remove(0);
            self.dismissed_through = self.dismissed_through.saturating_sub(1);
        }
        self.entries.push(ConsoleEntry { time: self.now, clock: clock::now(), elapsed, severity, text });
    }

    pub fn info(&mut self, text: impl Into<String>) {
        self.log(Severity::Info, text);
    }

    pub fn success(&mut self, text: impl Into<String>) {
        self.log(Severity::Success, text);
    }

    pub fn warning(&mut self, text: impl Into<String>) {
        self.log(Severity::Warning, text);
    }

    pub fn error(&mut self, text: impl Into<String>) {
        self.log(Severity::Error, text);
    }

    /// Reports `result`'s error, if any; for panel actions whose success needs no message.
    pub fn report<T>(&mut self, result: Result<T, String>) -> Option<T> {
        result.map_err(|e| self.error(e)).ok()
    }

    pub fn entries(&self) -> &[ConsoleEntry] {
        &self.entries
    }

    pub fn clear(&mut self) {
        self.entries.clear();
        self.dismissed_through = 0;
    }

    /// The newest entry, unless dismissed or older than `lifetime_s` (`<= 0` never expires).
    pub fn banner(&self, lifetime_s: f32) -> Option<&ConsoleEntry> {
        if self.entries.len() <= self.dismissed_through {
            return None;
        }
        self.entries.last().filter(|e| lifetime_s <= 0.0 || self.now - e.time < f64::from(lifetime_s))
    }

    /// Seconds until the current banner expires, for scheduling a repaint.
    pub fn banner_remaining_s(&self, lifetime_s: f32) -> Option<f64> {
        let entry = self.banner(lifetime_s)?;
        (lifetime_s > 0.0).then(|| (entry.time + f64::from(lifetime_s) - self.now).max(0.0))
    }

    pub fn dismiss_banner(&mut self) {
        self.dismissed_through = self.entries.len();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn banner_expires_and_dismisses() {
        let mut console = Console::default();
        console.tick(10.0);
        console.info("loaded");
        assert_eq!(console.banner(5.0).map(|e| e.text.as_str()), Some("loaded"));
        console.tick(16.0);
        assert!(console.banner(5.0).is_none());
        assert!(console.banner(0.0).is_some(), "non-positive lifetime never expires");
        console.dismiss_banner();
        assert!(console.banner(0.0).is_none());
        console.error("failed");
        assert_eq!(console.banner(0.0).map(|e| e.severity), Some(Severity::Error));
        assert_eq!(console.entries().len(), 2);
    }

    #[test]
    fn long_entries_are_truncated() {
        let mut console = Console::default();
        console.error("é".repeat(MAX_ENTRY_CHARS + 50));
        let text = &console.entries()[0].text;
        assert!(text.ends_with("(50 more characters)"));
        assert_eq!(text.chars().filter(|&c| c == 'é').count(), MAX_ENTRY_CHARS);
    }
}
