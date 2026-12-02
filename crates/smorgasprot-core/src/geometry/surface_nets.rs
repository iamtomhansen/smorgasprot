//! Dual Surface Nets extraction of the `f < 0` region boundary from sampled scalar fields: closed
//! contour loops in 2D, triangle meshes in 3D.
//!
//! ## Summary
//! [`surface_net_2d`] and [`surface_net_3d`] place one dual vertex in every grid cell the zero
//! level crosses (at the mean of its edge crossings), connect vertices of cells that share a
//! sign-changing grid edge, then relax them with constrained Laplacian smoothing that keeps each
//! vertex inside its generating cell.
//!
//! ## Considerations
//! - **Saddles (2D)**: a cell whose diagonal corners agree is split into two vertices, using the
//!   cell-center average to decide which corners connect, so every loop stays simple.
//! - **Orientation**: 2D loops are counter-clockwise around the interior.
//! - **Boundary**: regions touching the grid edge are not closed; callers pad their grids.
//!
//! ## References
//! - Gibson, S. F. F. (1998). Constrained elastic surface nets: generating smooth surfaces from
//!   binary segmented data. https://doi.org/10.1007/BFb0056277

use glam::{Vec2, Vec3};

use super::grid::{CUBE_CORNERS, CUBE_EDGES, Grid2, Grid3};

/// Constrained Laplacian relaxation applied after extraction.
#[derive(Clone, Copy, Debug)]
pub struct Smoothing {
    /// Number of relaxation passes.
    pub passes: usize,
    /// Fraction of the way each pass moves a vertex toward its neighbors' mean.
    pub factor: f32,
}

/// A 3D surface net: vertices, their generating cells, and triangles.
#[derive(Clone, Debug, Default)]
pub struct SurfaceNet3 {
    /// 3D positions of each dual vertex, in grid coordinates (0..nx, 0..ny, 0..nz).
    pub vertices: Vec<Vec3>,
    /// Generating cell `(ix, iy, iz)` of each vertex, named by its minimum corner sample.
    pub cells: Vec<[usize; 3]>,
    /// Triangles connecting the dual vertices, each as a triplet of vertex indices.
    pub triangles: Vec<[u32; 3]>,
}

/// Zero-crossing parameter along an edge from value `v0` to `v1`.
#[inline]
fn crossing_t(v0: f32, v1: f32) -> f32 {
    let denom = v0 - v1;
    if denom.abs() > 1e-6 { (v0 / denom).clamp(0.0, 1.0) } else { 0.5 }
}

/// Extracts the boundary of `values < 0` on `grid` as a triangle mesh.
pub fn surface_net_3d(grid: &Grid3, values: &[f32], smoothing: Smoothing) -> SurfaceNet3 {
    let (nx, ny, nz) = (grid.nx, grid.ny, grid.nz);
    let [stride_x, stride_y, stride_z] = grid.strides();
    if nx < 2 || ny < 2 || nz < 2 {
        return SurfaceNet3::default();
    }

    // 1. Place one dual vertex per sign-changing cell at the mean edge-crossing point.
    let mut cell_to_vert = vec![u32::MAX; grid.len()];
    let mut positions: Vec<Vec3> = Vec::new();
    let mut cells: Vec<[usize; 3]> = Vec::new();

    for ix in 0..nx - 1 {
        for iy in 0..ny - 1 {
            for iz in 0..nz - 1 {
                let corner_vals = grid.cell_corners(ix, iy, iz).map(|g| values[g]);
                let inside = corner_vals.iter().filter(|&&v| v < 0.0).count();
                if inside == 0 || inside == 8 {
                    continue;
                }

                let base_pos = grid.point(ix, iy, iz);
                let mut cross_sum = Vec3::ZERO;
                let mut cross_count = 0.0_f32;
                for &[c0, c1] in &CUBE_EDGES {
                    let (v0, v1) = (corner_vals[c0], corner_vals[c1]);
                    if (v0 < 0.0) != (v1 < 0.0) {
                        let p0 = Vec3::from(CUBE_CORNERS[c0].map(|c| c as f32));
                        let p1 = Vec3::from(CUBE_CORNERS[c1].map(|c| c as f32));
                        cross_sum += base_pos + p0.lerp(p1, crossing_t(v0, v1)) * grid.step;
                        cross_count += 1.0;
                    }
                }

                cell_to_vert[grid.index(ix, iy, iz)] = positions.len() as u32;
                positions.push(cross_sum / cross_count);
                cells.push([ix, iy, iz]);
            }
        }
    }

    if positions.is_empty() {
        return SurfaceNet3::default();
    }

    // 2. Emit a quad (two triangles) across every sign-changing grid edge, around the four cells
    //    sharing it.
    let mut triangles: Vec<[u32; 3]> = Vec::with_capacity(positions.len() * 2);
    let vert = |ix: usize, iy: usize, iz: usize| cell_to_vert[grid.index(ix, iy, iz)];

    for ix in 0..nx - 1 {
        for iy in 1..ny - 1 {
            for iz in 1..nz - 1 {
                let g0 = grid.index(ix, iy, iz);
                let s0 = values[g0] < 0.0;
                if s0 != (values[g0 + stride_x] < 0.0) {
                    let quad =
                        [vert(ix, iy - 1, iz - 1), vert(ix, iy, iz - 1), vert(ix, iy, iz), vert(ix, iy - 1, iz)];
                    emit_quad_3d(&mut triangles, quad, !s0);
                }
            }
        }
    }
    for ix in 1..nx - 1 {
        for iy in 0..ny - 1 {
            for iz in 1..nz - 1 {
                let g0 = grid.index(ix, iy, iz);
                let s0 = values[g0] < 0.0;
                if s0 != (values[g0 + stride_y] < 0.0) {
                    let quad =
                        [vert(ix - 1, iy, iz - 1), vert(ix - 1, iy, iz), vert(ix, iy, iz), vert(ix, iy, iz - 1)];
                    emit_quad_3d(&mut triangles, quad, !s0);
                }
            }
        }
    }
    for ix in 1..nx - 1 {
        for iy in 1..ny - 1 {
            for iz in 0..nz - 1 {
                let g0 = grid.index(ix, iy, iz);
                let s0 = values[g0] < 0.0;
                if s0 != (values[g0 + stride_z] < 0.0) {
                    let quad =
                        [vert(ix - 1, iy - 1, iz), vert(ix, iy - 1, iz), vert(ix, iy, iz), vert(ix - 1, iy, iz)];
                    emit_quad_3d(&mut triangles, quad, !s0);
                }
            }
        }
    }

    // 3. Constrained Laplacian smoothing over triangle neighbors, clamped to each generating cell.
    let cell_min: Vec<Vec3> = cells.iter().map(|&[ix, iy, iz]| grid.point(ix, iy, iz)).collect();
    for _ in 0..smoothing.passes {
        let mut accum = vec![Vec3::ZERO; positions.len()];
        let mut counts = vec![0.0_f32; positions.len()];
        for &[i0, i1, i2] in &triangles {
            let (u0, u1, u2) = (i0 as usize, i1 as usize, i2 as usize);
            let (p0, p1, p2) = (positions[u0], positions[u1], positions[u2]);
            accum[u0] += p1 + p2;
            counts[u0] += 2.0;
            accum[u1] += p0 + p2;
            counts[u1] += 2.0;
            accum[u2] += p0 + p1;
            counts[u2] += 2.0;
        }
        for i in 0..positions.len() {
            if counts[i] > 0.0 {
                let avg = accum[i] / counts[i];
                let lo = cell_min[i];
                positions[i] = positions[i].lerp(avg, smoothing.factor).clamp(lo, lo + Vec3::splat(grid.step));
            }
        }
    }

    SurfaceNet3 { vertices: positions, cells, triangles }
}

/// Emits two triangles for a quad of dual vertices, skipping quads touching a vertexless cell.
#[inline]
fn emit_quad_3d(triangles: &mut Vec<[u32; 3]>, [v0, v1, v2, v3]: [u32; 4], flip: bool) {
    if v0 == u32::MAX || v1 == u32::MAX || v2 == u32::MAX || v3 == u32::MAX {
        return;
    }
    if flip {
        triangles.push([v0, v2, v1]);
        triangles.push([v0, v3, v2]);
    } else {
        triangles.push([v0, v1, v2]);
        triangles.push([v0, v2, v3]);
    }
}

/// Cell edges in corner order: bottom (c0–c1), right (c1–c2), top (c3–c2), left (c0–c3), with
/// corners c0 = (0, 0), c1 = (1, 0), c2 = (1, 1), c3 = (0, 1).
const SQUARE_EDGES: [[usize; 2]; 4] = [[0, 1], [1, 2], [3, 2], [0, 3]];
/// Unit-square corner offsets in CCW order: c0=(0,0), c1=(1,0), c2=(1,1), c3=(0,1).
const SQUARE_CORNERS: [Vec2; 4] = [Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0), Vec2::new(1.0, 1.0), Vec2::new(0.0, 1.0)];
/// The two edges meeting at each corner.
const CORNER_EDGES: [[usize; 2]; 4] = [[3, 0], [0, 1], [1, 2], [2, 3]];
/// Edge index into [`SQUARE_EDGES`] for each side of a 2D cell.
const BOTTOM: usize = 0;
const RIGHT: usize = 1;
const TOP: usize = 2;
const LEFT: usize = 3;

/// Extracts the boundary of `values < 0` on `grid` as closed counter-clockwise loops.
pub fn surface_net_2d(grid: &Grid2, values: &[f32], smoothing: Smoothing) -> Vec<Vec<Vec2>> {
    let (nx, ny) = (grid.nx, grid.ny);
    if nx < 2 || ny < 2 {
        return Vec::new();
    }
    let cell_index = |ix: usize, iy: usize| iy * (nx - 1) + ix;

    // 1. Place dual vertices: one per crossed cell, or two for a saddle cell. `edge_vert` maps
    //    each (cell, edge) crossing to its vertex.
    let mut edge_vert = vec![u32::MAX; (nx - 1) * (ny - 1) * 4];
    let mut positions: Vec<Vec2> = Vec::new();
    let mut cell_min: Vec<Vec2> = Vec::new();

    for iy in 0..ny - 1 {
        for ix in 0..nx - 1 {
            let vals = [
                values[grid.index(ix, iy)],
                values[grid.index(ix + 1, iy)],
                values[grid.index(ix + 1, iy + 1)],
                values[grid.index(ix, iy + 1)],
            ];
            let inside = vals.map(|v| v < 0.0);
            let n_inside = inside.iter().filter(|&&b| b).count();
            if n_inside == 0 || n_inside == 4 {
                continue;
            }

            let base = grid.point(ix, iy);
            let crossing = |e: usize| {
                let [c0, c1] = SQUARE_EDGES[e];
                let t = crossing_t(vals[c0], vals[c1]);
                base + SQUARE_CORNERS[c0].lerp(SQUARE_CORNERS[c1], t) * grid.step
            };
            let slot = cell_index(ix, iy) * 4;
            let mut add_vertex = |edges: &[usize]| {
                let v = positions.len() as u32;
                let sum: Vec2 = edges.iter().map(|&e| crossing(e)).sum();
                positions.push(sum / edges.len() as f32);
                cell_min.push(base);
                for &e in edges {
                    edge_vert[slot + e] = v;
                }
            };

            let is_saddle = n_inside == 2 && inside[0] == inside[2];
            if is_saddle {
                // Corners whose sign differs from the cell center are cut off individually.
                let center_inside = vals.iter().sum::<f32>() < 0.0;
                for corner in (0..4).filter(|&c| inside[c] != center_inside) {
                    add_vertex(&CORNER_EDGES[corner]);
                }
            } else {
                let crossed: Vec<usize> = (0..4)
                    .filter(|&e| inside[SQUARE_EDGES[e][0]] != inside[SQUARE_EDGES[e][1]])
                    .collect();
                add_vertex(&crossed);
            }
        }
    }

    if positions.is_empty() {
        return Vec::new();
    }

    // 2. Link vertices across each sign-changing grid edge, keeping the interior on the left.
    let mut next = vec![u32::MAX; positions.len()];
    let mut prev = vec![u32::MAX; positions.len()];
    let mut link = |from: u32, to: u32| {
        if from != u32::MAX && to != u32::MAX {
            next[from as usize] = to;
            prev[to as usize] = from;
        }
    };
    for iy in 1..ny - 1 {
        for ix in 0..nx - 1 {
            let s0 = values[grid.index(ix, iy)] < 0.0;
            if s0 != (values[grid.index(ix + 1, iy)] < 0.0) {
                let below = edge_vert[cell_index(ix, iy - 1) * 4 + TOP];
                let above = edge_vert[cell_index(ix, iy) * 4 + BOTTOM];
                if s0 { link(below, above) } else { link(above, below) }
            }
        }
    }
    for iy in 0..ny - 1 {
        for ix in 1..nx - 1 {
            let s0 = values[grid.index(ix, iy)] < 0.0;
            if s0 != (values[grid.index(ix, iy + 1)] < 0.0) {
                let left = edge_vert[cell_index(ix - 1, iy) * 4 + RIGHT];
                let right = edge_vert[cell_index(ix, iy) * 4 + LEFT];
                if s0 { link(right, left) } else { link(left, right) }
            }
        }
    }

    // 3. Constrained Laplacian smoothing along each loop, clamped to each generating cell.
    for _ in 0..smoothing.passes {
        let snapshot = positions.clone();
        for i in 0..positions.len() {
            let (p, n) = (prev[i], next[i]);
            if p == u32::MAX || n == u32::MAX {
                continue;
            }
            let avg = 0.5 * (snapshot[p as usize] + snapshot[n as usize]);
            let lo = cell_min[i];
            positions[i] = snapshot[i].lerp(avg, smoothing.factor).clamp(lo, lo + Vec2::splat(grid.step));
        }
    }

    // 4. Trace closed loops; chains left open by the grid boundary are dropped.
    let mut visited = vec![false; positions.len()];
    let mut loops = Vec::new();
    for start in 0..positions.len() {
        if visited[start] {
            continue;
        }
        let mut ring = Vec::new();
        let mut v = start;
        let closed = loop {
            visited[v] = true;
            ring.push(positions[v]);
            match next[v] {
                n if n as usize == start => break true,
                n if n == u32::MAX || visited[n as usize] => break false,
                n => v = n as usize,
            }
        };
        if closed && ring.len() >= 3 {
            loops.push(ring);
        }
    }
    loops
}

#[cfg(test)]
mod tests {
    use super::*;

    const SMOOTH: Smoothing = Smoothing { passes: 2, factor: 0.5 };

    fn signed_area(poly: &[Vec2]) -> f32 {
        let n = poly.len();
        0.5 * (0..n).map(|i| poly[i].perp_dot(poly[(i + 1) % n])).sum::<f32>()
    }

    #[test]
    fn disc_gives_one_ccw_loop_near_radius() {
        let grid = Grid2::covering(Vec2::splat(-3.0), Vec2::splat(3.0), 0.1);
        let values = grid.sample(|p| p.length() - 2.0);
        let loops = surface_net_2d(&grid, &values, SMOOTH);
        assert_eq!(loops.len(), 1);
        let area = signed_area(&loops[0]);
        assert!(area > 0.0, "loop must be counter-clockwise");
        assert!((area - std::f32::consts::PI * 4.0).abs() < 0.1, "area {area}");
        assert!(loops[0].iter().all(|p| (p.length() - 2.0).abs() < 0.05));
    }

    #[test]
    fn separate_discs_give_separate_loops() {
        let grid = Grid2::covering(Vec2::new(-4.0, -2.0), Vec2::new(4.0, 2.0), 0.1);
        let values = grid.sample(|p| ((p - Vec2::X * 2.0).length() - 1.0).min((p + Vec2::X * 2.0).length() - 1.0));
        assert_eq!(surface_net_2d(&grid, &values, SMOOTH).len(), 2);
    }

    #[test]
    fn saddle_cells_yield_simple_loops() {
        // A checkerboard of alternating signs: every interior cell is a saddle.
        let grid = Grid2 { origin: Vec2::ZERO, step: 1.0, nx: 6, ny: 6 };
        let values: Vec<f32> = (0..grid.len())
            .map(|i| if (i % 6 + i / 6) % 2 == 0 { -1.0 } else { 1.0 })
            .collect();
        let loops = surface_net_2d(&grid, &values, SMOOTH);
        assert!(!loops.is_empty());
        for ring in loops {
            assert!(signed_area(&ring) > 0.0);
        }
    }

    #[test]
    fn sphere_mesh_lies_on_radius() {
        let grid = Grid3::covering(Vec3::splat(-3.0), Vec3::splat(3.0), 0.25, 4);
        let mut values = vec![0.0; grid.len()];
        for ix in 0..grid.nx {
            for iy in 0..grid.ny {
                for iz in 0..grid.nz {
                    values[grid.index(ix, iy, iz)] = grid.point(ix, iy, iz).length() - 2.0;
                }
            }
        }
        let net = surface_net_3d(&grid, &values, Smoothing { passes: 2, factor: 0.4 });
        assert!(!net.triangles.is_empty());
        assert!(net.vertices.iter().all(|p| (p.length() - 2.0).abs() < 0.1));
    }
}
