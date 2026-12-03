//! Atom-annotated 3D triangle meshes and molecular surface generation.
//!
//! ## Summary
//! Unifies [`SurfaceMesh`] extraction and closed-mesh integrals ([`isosurface`]) with per-chain
//! smooth-union molecular surface meshing ([`molecular`]). Pure polyhedral primitives (such as
//! [`crate::geometry::unit_geodesic_sphere`]) live in [`crate::geometry`].

pub mod isosurface;
pub mod molecular;

pub use isosurface::{
    SurfaceMesh, compute_mesh_volume_a3, extract_dual_surface_net, mesh_volume_area_centroid,
};
pub use molecular::{
    MAX_VDW_RADIUS_A, SurfaceParams, build_chain_surface_mesh,
    build_chain_surface_mesh_with_preset, compute_chain_explode_offsets,
    voxel_spacing_for_preset,
};
