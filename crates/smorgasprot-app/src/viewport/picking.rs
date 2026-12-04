//! Scene-agnostic 3D/2D viewport ray-casting and hit-testing primitives.
//!
//! Workspaces decide *which* objects are pickable (e.g. chains & cavities in Slice,
//! interface elements in Sandwich, representation meshes in Garnish) and *what* a click
//! does, while this module owns the geometric intersection math (and future marquee
//! selection) in one place.

use egui::Pos2;
use smorgasprot_core::mesh::SurfaceMesh;

/// Orthographic depth-resolving ray-cast accumulator at a single screen-space `pointer`.
///
/// Feed any combination of meshes, discs, segments, or polygon rings; [`Self::finish`]
/// returns the target with the largest (nearest to camera) orthographic depth `z`.
pub struct RayCast<T> {
    pointer: Pos2,
    best_z: f32,
    best: Option<T>,
}

impl<T: Copy> RayCast<T> {
    pub fn new(pointer: Pos2) -> Self {
        Self { pointer, best_z: f32::NEG_INFINITY, best: None }
    }

    /// Records a candidate hit if its depth `z` is closer to the camera than the current best.
    #[inline]
    pub fn consider(&mut self, z: f32, target: T) {
        if z > self.best_z {
            self.best_z = z;
            self.best = Some(target);
        }
    }

    /// Tests a contiguous vertex/triangle slice of `mesh` projected into `(screen_pos, depth)`.
    pub fn test_mesh(
        &mut self,
        mesh: &SurfaceMesh,
        vertex_range: (usize, usize),
        triangle_range: (usize, usize),
        project: impl Fn([f32; 3]) -> (Pos2, f32),
        target: T,
    ) {
        if let Some(z) = hit_test_mesh_slice(mesh, vertex_range, triangle_range, self.pointer, project) {
            self.consider(z, target);
        }
    }

    /// Tests a screen-space disc (atom node or billboard sphere) at `center` with `radius_px`.
    #[allow(dead_code)]
    pub fn test_disc(&mut self, center: Pos2, radius_px: f32, z: f32, target: T) {
        if center.distance_sq(self.pointer) <= radius_px * radius_px {
            self.consider(z, target);
        }
    }

    /// Tests a screen-space line segment `a`–`b` with hit tolerance `half_width_px`.
    #[allow(dead_code)]
    pub fn test_segment(&mut self, a: Pos2, b: Pos2, half_width_px: f32, z: f32, target: T) {
        if distance_to_segment(self.pointer, a, b) <= half_width_px {
            self.consider(z, target);
        }
    }

    /// Tests a set of screen-space polygon rings (even-odd rule, so holes are outside).
    #[allow(dead_code)]
    pub fn test_rings(&mut self, rings: &[Vec<Pos2>], z: f32, target: T) {
        if inside_rings(self.pointer, rings) {
            self.consider(z, target);
        }
    }

    /// Returns the front-most hit target, if any.
    pub fn finish(self) -> Option<T> {
        self.best
    }
}

/// Tests `pointer` against projected triangles in `triangle_range` (whose vertices live in `vertex_range`),
/// returning the nearest (largest) interpolated orthographic depth `z` if hit.
pub fn hit_test_mesh_slice(
    mesh: &SurfaceMesh,
    vertex_range: (usize, usize),
    triangle_range: (usize, usize),
    pointer: Pos2,
    project: impl Fn([f32; 3]) -> (Pos2, f32),
) -> Option<f32> {
    let (v_start, v_end) = vertex_range;
    let (t_start, t_end) = triangle_range;
    if v_start >= v_end || t_start >= t_end || v_end > mesh.vertices.len() || t_end > mesh.triangles.len() {
        return None;
    }

    let mut projected = Vec::with_capacity(v_end - v_start);
    let mut min_x = f32::INFINITY;
    let mut max_x = f32::NEG_INFINITY;
    let mut min_y = f32::INFINITY;
    let mut max_y = f32::NEG_INFINITY;
    for &v in &mesh.vertices[v_start..v_end] {
        let (p, z) = project(v);
        min_x = min_x.min(p.x);
        max_x = max_x.max(p.x);
        min_y = min_y.min(p.y);
        max_y = max_y.max(p.y);
        projected.push((p, z));
    }

    if pointer.x < min_x || pointer.x > max_x || pointer.y < min_y || pointer.y > max_y {
        return None;
    }

    let mut best_z = f32::NEG_INFINITY;
    let mut hit = false;
    for &[i0, i1, i2] in &mesh.triangles[t_start..t_end] {
        let (u0, u1, u2) = (i0 as usize, i1 as usize, i2 as usize);
        if u0 < v_start || u1 < v_start || u2 < v_start || u0 >= v_end || u1 >= v_end || u2 >= v_end {
            continue;
        }
        let (p0, z0) = projected[u0 - v_start];
        let (p1, z1) = projected[u1 - v_start];
        let (p2, z2) = projected[u2 - v_start];
        // Fast per-triangle 2D bounding-box reject before barycentric math.
        if pointer.x < p0.x.min(p1.x).min(p2.x)
            || pointer.x > p0.x.max(p1.x).max(p2.x)
            || pointer.y < p0.y.min(p1.y).min(p2.y)
            || pointer.y > p0.y.max(p1.y).max(p2.y)
        {
            continue;
        }
        if let Some(z) = point_in_triangle_depth(pointer, (p0, z0), (p1, z1), (p2, z2)) {
            if z > best_z {
                best_z = z;
                hit = true;
            }
        }
    }
    hit.then_some(best_z)
}

/// Barycentric 2D point-in-triangle test returning interpolated depth if `p` lies inside (either winding).
fn point_in_triangle_depth(p: Pos2, a: (Pos2, f32), b: (Pos2, f32), c: (Pos2, f32)) -> Option<f32> {
    let v0 = b.0 - a.0;
    let v1 = c.0 - a.0;
    let v2 = p - a.0;
    let denom = v0.x * v1.y - v1.x * v0.y;
    if denom.abs() < 1e-6 {
        return None;
    }
    let inv = 1.0 / denom;
    let w1 = (v2.x * v1.y - v1.x * v2.y) * inv;
    let w2 = (v0.x * v2.y - v2.x * v0.y) * inv;
    let w0 = 1.0 - w1 - w2;
    if w0 >= 0.0 && w1 >= 0.0 && w2 >= 0.0 {
        Some(w0 * a.1 + w1 * b.1 + w2 * c.1)
    } else {
        None
    }
}

/// Shortest Euclidean distance from `p` to the finite 2D segment `a`–`b`.
pub fn distance_to_segment(p: Pos2, a: Pos2, b: Pos2) -> f32 {
    let ab = b - a;
    let t = if ab.length_sq() > 0.0 { ((p - a).dot(ab) / ab.length_sq()).clamp(0.0, 1.0) } else { 0.0 };
    p.distance(a + ab * t)
}

/// Even-odd test against all `rings` together, so holes count as outside.
pub fn inside_rings(p: Pos2, rings: &[Vec<Pos2>]) -> bool {
    let mut inside = false;
    for ring in rings {
        for (i, &a) in ring.iter().enumerate() {
            let b = ring[(i + 1) % ring.len()];
            if (a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x) {
                inside = !inside;
            }
        }
    }
    inside
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn raycast_picks_nearer_overlapping_mesh() {
        let mesh = SurfaceMesh {
            vertices: vec![
                [0.0, 0.0, 1.0],
                [10.0, 0.0, 1.0],
                [0.0, 10.0, 1.0],
                [0.0, 0.0, 5.0],
                [10.0, 0.0, 5.0],
                [0.0, 10.0, 5.0],
            ],
            normals: vec![[0.0, 0.0, 1.0]; 6],
            triangles: vec![[0, 1, 2], [3, 4, 5]],
            nearest_atom: Vec::new(),
        };
        let proj = |v: [f32; 3]| (Pos2::new(v[0], v[1]), v[2]);
        let mut ray = RayCast::new(Pos2::new(2.0, 2.0));
        ray.test_mesh(&mesh, (0, 3), (0, 1), proj, "back");
        ray.test_mesh(&mesh, (3, 6), (1, 2), proj, "front");
        assert_eq!(ray.finish(), Some("front"));

        let mut miss = RayCast::new(Pos2::new(9.0, 9.0));
        miss.test_mesh(&mesh, (0, 3), (0, 1), proj, "back");
        assert_eq!(miss.finish(), None);
    }
}
