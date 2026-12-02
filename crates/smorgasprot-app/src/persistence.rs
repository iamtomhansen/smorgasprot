//! Auto-saved preferences: [`config::AppConfig`], per-machine working parameters, last view and
//! recent files, stored by eframe (a RON file natively, `localStorage` on web). Session files are
//! `crate::session`.

pub mod config;
