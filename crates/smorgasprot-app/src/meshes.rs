//! Procedural presentation mesh builders for 3D molecular representations
//! (DSSP ribbons/cartoons, Cα prism tubes, and ball-and-stick assemblies).
//!
//! Separated from `viewport` so scene orchestration stays focused on camera,
//! layering, picking, and GPU/CPU draw submission.

pub mod ball_stick;
pub mod cartoon;
pub mod spheres;
