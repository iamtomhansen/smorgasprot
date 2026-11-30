//! Atom-annotated isosurface meshes ([`SurfaceMesh`]) and closed-mesh geometric integrals.
//!
//! ## Summary
//! [`extract_dual_surface_net`] meshes the `psi < 0` region of a 3D scalar field with
//! [`crate::geometry::surface_net_3d`], tagging each vertex with its nearest atom.
//! [`mesh_volume_area_centroid`] / [`compute_mesh_volume_a3`] give divergence-theorem volume,
//! surface area, and centroid.
//!
//! ## Considerations
//! - **Fixed smoothing**: 2 passes at 0.40; cavity volumes and areas are computed from these
//!   meshes, so changing either changes reported results.
//! - **Normals**: Vertex normals are estimated via central differences on the `psi` grid.
//!
//! ## TODO
//! - Consider trilinear interpolation in normal estimation for smoother shading on coarse grids.

use glam::Vec3;
use serde::{Deserialize, Serialize};

use crate::geometry::{Grid3, Smoothing, surface_net_3d};
use crate::structure::AtomIdx;

/// Triangle mesh with per-vertex normals and nearest-atom annotation, as extracted for chain
/// surfaces, interface envelopes and cavities.
#[derive(Serialize, Deserialize, Clone, Debug, Default)]
pub struct SurfaceMesh {
    pub vertices: Vec<[f32; 3]>,
    pub normals: Vec<[f32; 3]>,
    /// Nearest heavy atom index for each surface vertex (enables O(1) live vertex highlighting).
    pub nearest_atom: Vec<AtomIdx>,
    /// Triangle index triplets `(i0, i1, i2)` into `vertices`.
    pub triangles: Vec<[u32; 3]>,
}

/// Extracts the `psi < 0` zero-isosurface via Dual Surface Nets with constrained Laplacian
/// smoothing (Gibson, 1998), tagging each vertex with the nearest atom among its cell's corners
/// and estimating normals by central differences on `psi`.
#[allow(clippy::too_many_arguments)]
pub fn extract_dual_surface_net(
    psi: &[f32],
    nx: usize,
    ny: usize,
    nz: usize,
    min_pt: Vec3,
    step: f32,
    nearest_atom_grid: &[AtomIdx],
    best_dist_grid: &[f32],
    fallback_atom: AtomIdx,
) -> SurfaceMesh {
    let grid = Grid3 { origin: min_pt, step, nx, ny, nz };
    let net = surface_net_3d(&grid, psi, Smoothing { passes: 2, factor: 0.40 });
    if net.positions.is_empty() {
        return SurfaceMesh::default();
    }

    let nearest_atom = net
        .cells
        .iter()
        .map(|&[ix, iy, iz]| {
            let mut atom = fallback_atom;
            let mut best = f32::INFINITY;
            for g in grid.cell_corners(ix, iy, iz) {
                if best_dist_grid[g] < best {
                    best = best_dist_grid[g];
                    atom = nearest_atom_grid[g];
                }
            }
            atom
        })
        .collect();

    let sample = |p: Vec3| psi[grid.nearest_index(p)];
    let eps = step * 0.5;
    let normals = net
        .positions
        .iter()
        .map(|&p| {
            let g = Vec3::new(
                sample(p + Vec3::X * eps) - sample(p - Vec3::X * eps),
                sample(p + Vec3::Y * eps) - sample(p - Vec3::Y * eps),
                sample(p + Vec3::Z * eps) - sample(p - Vec3::Z * eps),
            );
            let n = if g.length_squared() > 1e-6 { g.normalize() } else { Vec3::Y };
            n.to_array()
        })
        .collect();

    SurfaceMesh {
        vertices: net.positions.iter().map(|p| p.to_array()).collect(),
        normals,
        nearest_atom,
        triangles: net.triangles,
    }
}

/// Computes `(volume_a3, surface_area_a2, centroid)` for a closed triangle mesh using the
/// divergence theorem (`V = (1/6) |∑ v0 · (v1 × v2)|`).
pub fn mesh_volume_area_centroid(mesh: &SurfaceMesh) -> (f32, f32, [f32; 3]) {
    if mesh.vertices.is_empty() || mesh.triangles.is_empty() {
        return (0.0, 0.0, [0.0; 3]);
    }
    let mut signed_vol_6 = 0.0_f64;
    let mut area = 0.0_f64;
    for &[i0, i1, i2] in &mesh.triangles {
        let (u0, u1, u2) = (i0 as usize, i1 as usize, i2 as usize);
        if u0 < mesh.vertices.len() && u1 < mesh.vertices.len() && u2 < mesh.vertices.len() {
            let v0 = Vec3::from(mesh.vertices[u0]);
            let v1 = Vec3::from(mesh.vertices[u1]);
            let v2 = Vec3::from(mesh.vertices[u2]);
            signed_vol_6 += v0.dot(v1.cross(v2)) as f64;
            area += 0.5 * (v1 - v0).cross(v2 - v0).length() as f64;
        }
    }
    let mut sum = Vec3::ZERO;
    for &v in &mesh.vertices {
        sum += Vec3::from(v);
    }
    let centroid = (sum / mesh.vertices.len() as f32).to_array();
    ((signed_vol_6 / 6.0).abs() as f32, area as f32, centroid)
}

/// Computes the enclosed physical volume of a triangle mesh in cubic Angstroms (Å³) using the
/// divergence theorem.
pub fn compute_mesh_volume_a3(mesh: &SurfaceMesh) -> f32 {
    mesh_volume_area_centroid(mesh).0
}
