//! Geometry utilities for 2D and 3D space.

mod angles;
mod grid;
mod marching_squares;
mod polygon;
mod power_diagram;
mod spatial_grid;
mod surface_nets;

pub use angles::{angle_deg, dihedral_deg};
pub use grid::{
    CUBE_CORNERS, CUBE_EDGES, Grid2, Grid3, connected_components_grid3, flood_fill_grid3,
};
pub use polygon::{clip_half_plane, signed_area, simplify_closed, split_encroached_edges};
pub use power_diagram::{FittedRegion, PowerFit, fit_power_radii};
pub use spatial_grid::{SpatialGrid2D, SpatialGrid3D};
pub use surface_nets::{Smoothing, SurfaceNet3, surface_net_2d, surface_net_3d};
