//! Local wall-clock time of day, read from the platform.

/// A local time of day.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct LocalTime {
    pub hour: u32,
    pub minute: u32,
    pub second: u32,
}

impl std::fmt::Display for LocalTime {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:02}:{:02}:{:02}", self.hour, self.minute, self.second)
    }
}

/// The current local time, if the platform reports it.
#[cfg(all(unix, not(target_arch = "wasm32")))]
pub fn now() -> Option<LocalTime> {
    // SAFETY: `time` accepts null, and `localtime_r` writes only into the `tm` it is given.
    unsafe {
        let now = libc::time(std::ptr::null_mut());
        let mut tm: libc::tm = std::mem::zeroed();
        (!libc::localtime_r(&now, &mut tm).is_null()).then_some(LocalTime {
            hour: tm.tm_hour as u32,
            minute: tm.tm_min as u32,
            second: tm.tm_sec as u32,
        })
    }
}

#[cfg(windows)]
pub fn now() -> Option<LocalTime> {
    // SAFETY: `GetLocalTime` only fills the struct it is given.
    unsafe {
        let mut time: windows_sys::Win32::Foundation::SYSTEMTIME = std::mem::zeroed();
        windows_sys::Win32::System::SystemInformation::GetLocalTime(&mut time);
        Some(LocalTime { hour: time.wHour.into(), minute: time.wMinute.into(), second: time.wSecond.into() })
    }
}

#[cfg(target_arch = "wasm32")]
pub fn now() -> Option<LocalTime> {
    let date = js_sys::Date::new_0();
    Some(LocalTime { hour: date.get_hours(), minute: date.get_minutes(), second: date.get_seconds() })
}

#[cfg(not(any(unix, windows, target_arch = "wasm32")))]
pub fn now() -> Option<LocalTime> {
    None
}
