//! Three-tier UI layer:
//! - [`kit`] — design system & reusable molecular widgets (zero knowledge of `WorkspaceTab`)
//! - [`shell`] — application chrome & global dialogs (top bar, status bar, welcome, preferences, console, modals)
//! - [`modes`] — thin workspace-mode compositions (`Slice`, `Cartography`, `Garnish`) plugged into one [`modes::ModeCtx`] contract

pub mod kit;
pub mod modes;
pub mod shell;
