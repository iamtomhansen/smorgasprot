//! SmörgåsProt GUI: interactive 2D/3D protein interface cartography on egui (native and wasm).
//! Layering, low to high: `platform` → `camera`, `console`, `state` → `dataset` → `workspace`, `render`, `action` → `style` → `meshes` → `viewport` → `ui` → `app`.

pub mod action;
pub mod app;
pub mod camera;
pub mod ccd;
pub mod config;
pub mod console;
pub mod dataset;
pub mod export;
pub mod icons;
pub mod jobs;
pub mod loader;
pub mod meshes;
pub mod platform;
pub mod render;
pub mod session;
pub mod state;
pub mod style;
pub mod ui;
pub mod viewport;
pub mod workspace;

pub use app::SmorgasprotApp;
