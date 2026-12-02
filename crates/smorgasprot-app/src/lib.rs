//! Smorgasprot GUI: interactive 2D/3D protein interface cartography on egui (native and wasm).
//! Layering, low to high: `camera`, `console`, `state` → `dataset` → `workspace`, `render`, `action` → `style` → `panels`, `viewport` → `app`.

pub mod action;
pub mod app;
pub mod camera;
pub mod clock;
pub mod config;
pub mod console;
pub mod dataset;
pub mod export;
pub mod fetch;
pub mod files;
pub mod icons;
pub mod jobs;
pub mod loader;
pub mod panels;
pub mod render;
pub mod session;
pub mod state;
pub mod style;
pub mod viewport;
pub mod workspace;

pub use app::SmorgasprotApp;
