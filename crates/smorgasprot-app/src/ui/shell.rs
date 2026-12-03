//! Application chrome (top bar, status bar, welcome screen, overlays) and global dialogs.
//! Knows only the workspace mode registry ([`crate::ui::modes`]), never mode internals.

pub mod about;
#[cfg(target_arch = "wasm32")]
pub mod busy_overlay;
pub mod console;
pub mod drop_overlay;
pub mod fetch_dialog;
pub mod preferences;
#[cfg(not(target_arch = "wasm32"))]
pub mod quit_dialog;
pub mod status_bar;
pub mod top_bar;
pub mod welcome;
