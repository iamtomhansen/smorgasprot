//! Core molecular math (geometry, secondary structure, interatomic forces, etc.)
//! and presentation logic (2D projection, flattening, contouring).

pub mod chemistry;
pub mod contacts;
pub mod geometry;
pub mod interface;
pub mod mesh;
pub mod minimize;
pub mod parallel;
pub mod params;
pub mod physics;
pub mod sasa;
pub mod selection;
pub mod structure;

pub use interface::*;
pub use params::AnalysisParams;
pub use selection::AtomSelection;

// Compatibility aliases for submodule paths.
pub use interface::contour;
pub use interface::projection2d;
pub use mesh::isosurface;
pub use mesh::molecular as surface;
