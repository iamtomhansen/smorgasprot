//! Core molecular math (geometry, secondary structure, interatomic forces, etc.)
//! and presentation logic (2D projection, flattening, contouring).

pub mod amino_acids;
pub mod contacts;
pub mod geometry;
pub mod interface;
pub mod isosurface;
pub mod minimize;
pub mod parallel;
pub mod params;
pub mod physics;
pub mod sasa;
pub mod selection;
pub mod structure;
pub mod surface;

pub use amino_acids::*;
pub use interface::*;
pub use params::AnalysisParams;
pub use selection::AtomSelection;

// Compatibility aliases for submodule paths.
pub use interface::contour;
pub use interface::projection2d;
