//! Low-level OS / WASM platform adapters with no UI or workspace dependencies.
//!
//! - [`ccd`] — Chemical Component Dictionary URLs and the per-component definition folder
//! - [`clock`] — local time of day (libc / Win32 / JS Date) for console stamps and auto-theme
//! - [`files`] — native `rfd` dialogs, drag-and-drop, and file-type detection
//! - [`fetch`] — PDB entry IDs, mirror/download-folder lookup, and RCSB/PDBe/PDBj URLs

pub mod ccd;
pub mod clock;
pub mod fetch;
pub mod files;
