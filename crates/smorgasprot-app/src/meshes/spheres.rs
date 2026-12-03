//! Geodesic sphere-cloud mesh builder for 3D space-filling atoms and Sandwich sphere nodes.

use egui::Color32;
use glam::Vec3;
use smorgasprot_core::geometry::{GeodesicPreset, unit_geodesic_sphere};
use smorgasprot_core::mesh::SurfaceMesh;

/// Instantiates a geodesic polyhedron at each `(center, radius_a, color)` tuple into one combined mesh.
pub fn build_geodesic_spheres_mesh(
    atoms: &[([f32; 3], f32, Color32)],
    preset: GeodesicPreset,
) -> (SurfaceMesh, Vec<Color32>) {
    let (unit_verts, unit_tris) = unit_geodesic_sphere(preset);
    let nv = unit_verts.len();
    let nt = unit_tris.len();
    let mut vertices = Vec::with_capacity(atoms.len() * nv);
    let mut normals = Vec::with_capacity(atoms.len() * nv);
    let mut triangles = Vec::with_capacity(atoms.len() * nt);
    let mut colors = Vec::with_capacity(atoms.len() * nv);

    for &(center, radius_a, color) in atoms {
        let base = vertices.len() as u32;
        let c = Vec3::from(center);
        for &uv in &unit_verts {
            let n = Vec3::new(uv.x, uv.y, uv.z);
            vertices.push((c + n * radius_a).into());
            normals.push([n.x, n.y, n.z]);
            colors.push(color);
        }
        for &[i0, i1, i2] in &unit_tris {
            triangles.push([base + i0, base + i1, base + i2]);
        }
    }
    (SurfaceMesh { vertices, normals, triangles, nearest_atom: Vec::new() }, colors)
}
