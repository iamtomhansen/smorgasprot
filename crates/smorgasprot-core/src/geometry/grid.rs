//! Regular 2D and 3D sampling grids for scalar fields.
//!
//! ## Summary
//! A grid describes only layout (origin, isotropic step, sample counts); callers own the sample
//! values as a flat slice indexed by [`Grid2::index`] / [`Grid3::index`]. This module describes
//! the layout of the grid, [`Grid2`] and [`Grid3`], which is used in other module, like
//! [`crate::geometry::spatial_grid`], to implement spatial hashing and neighborhood queries.

use std::collections::VecDeque;

use glam::{Vec2, Vec3};

/// Corner offsets of a 3D cell, in the order used for per-cell corner scans.
pub const CUBE_CORNERS: [[usize; 3]; 8] = [
    [0, 0, 0],
    [1, 0, 0],
    [1, 1, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 0, 1],
    [1, 1, 1],
    [0, 1, 1],
];

/// Corner pairs of the 12 edges of a 3D cell, indexing [`CUBE_CORNERS`].
pub const CUBE_EDGES: [[usize; 2]; 12] = [
    [0, 1],
    [1, 2],
    [2, 3],
    [3, 0],
    [4, 5],
    [5, 6],
    [6, 7],
    [7, 4],
    [0, 4],
    [1, 5],
    [2, 6],
    [3, 7],
];

/// A regular 2D grid of `nx × ny` samples, row-major (`index = iy * nx + ix`).
#[derive(Clone, Copy, Debug)]
pub struct Grid2 {
    /// Origin of the sample at grid position `(0, 0)`.
    pub origin: Vec2,
    /// Isotropic spacing between samples along each axis.
    pub step: f32,
    /// Number of samples along the x-axis (0..nx), symmetrically distributed.
    pub nx: usize,
    /// Number of samples along the y-axis (0..ny), symmetrically distributed.
    pub ny: usize,
}

impl Grid2 {
    /// Smallest grid with spacing `step` whose samples span `min..=max`.
    pub fn covering(min: Vec2, max: Vec2, step: f32) -> Self {
        let n = |extent: f32| (extent / step).ceil() as usize + 1;
        Self { origin: min, step, nx: n(max.x - min.x), ny: n(max.y - min.y) }
    }

    /// Total number of samples.
    #[inline]
    pub fn len(&self) -> usize {
        self.nx * self.ny
    }

    /// Returns true if the grid has no samples.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Index of sample `(ix, iy)`.
    #[inline]
    pub fn index(&self, ix: usize, iy: usize) -> usize {
        iy * self.nx + ix
    }

    /// Position of sample `(ix, iy)`.
    #[inline]
    pub fn point(&self, ix: usize, iy: usize) -> Vec2 {
        Vec2::new(self.origin.x + ix as f32 * self.step, self.origin.y + iy as f32 * self.step)
    }

    /// `(ix, iy)` of the sample nearest `p`, clamped into the grid.
    #[inline]
    pub fn nearest(&self, p: Vec2) -> (usize, usize) {
        let g = ((p - self.origin) / self.step).round();
        let clamp = |v: f32, n: usize| v.clamp(0.0, n.saturating_sub(1) as f32) as usize;
        (clamp(g.x, self.nx), clamp(g.y, self.ny))
    }

    /// Fills one value per sample by evaluating `f` at each sample position.
    pub fn sample(&self, mut f: impl FnMut(Vec2) -> f32) -> Vec<f32> {
        let mut values = Vec::with_capacity(self.len());
        for iy in 0..self.ny {
            for ix in 0..self.nx {
                values.push(f(self.point(ix, iy)));
            }
        }
        values
    }
}

/// A regular 3D grid of `nx × ny × nz` samples, x-major (`index = (ix * ny + iy) * nz + iz`).
#[derive(Clone, Copy, Debug)]
pub struct Grid3 {
    /// Origin of the sample at grid position `(0, 0, 0)`.
    pub origin: Vec3,
    /// Isotropic spacing between samples along each axis.
    pub step: f32,
    /// Number of samples along the x-axis (0..nx), symmetrically distributed.
    pub nx: usize,
    /// Number of samples along the y-axis (0..ny), symmetrically distributed.
    pub ny: usize,
    /// Number of samples along the z-axis (0..nz), symmetrically distributed.
    pub nz: usize,
}

impl Grid3 {
    /// Smallest grid with spacing `step` whose samples span `min..=max`, at least `min_samples`
    /// per axis.
    pub fn covering(min: Vec3, max: Vec3, step: f32, min_samples: usize) -> Self {
        let inv_step = 1.0 / step;
        let n = |extent: f32| ((extent * inv_step).ceil() as usize + 1).max(min_samples);
        Self {
            origin: min,
            step,
            nx: n(max.x - min.x),
            ny: n(max.y - min.y),
            nz: n(max.z - min.z),
        }
    }

    /// Total number of samples.
    #[inline]
    pub fn len(&self) -> usize {
        self.nx * self.ny * self.nz
    }

    /// Returns true if the grid has no samples.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Index offsets of one step along x, y and z.
    #[inline]
    pub fn strides(&self) -> [usize; 3] {
        [self.ny * self.nz, self.nz, 1]
    }

    /// Index of sample `(ix, iy, iz)`.
    #[inline]
    pub fn index(&self, ix: usize, iy: usize, iz: usize) -> usize {
        (ix * self.ny + iy) * self.nz + iz
    }

    /// Position of sample `(ix, iy, iz)`.
    #[inline]
    pub fn point(&self, ix: usize, iy: usize, iz: usize) -> Vec3 {
        self.origin + Vec3::new(ix as f32, iy as f32, iz as f32) * self.step
    }

    /// `(ix, iy, iz)` of sample `index`.
    #[inline]
    pub fn coords(&self, index: usize) -> [usize; 3] {
        [index / (self.ny * self.nz), (index / self.nz) % self.ny, index % self.nz]
    }

    /// Sample indices of the 8 corners of cell `(ix, iy, iz)`, in [`CUBE_CORNERS`] order.
    #[inline]
    pub fn cell_corners(&self, ix: usize, iy: usize, iz: usize) -> [usize; 8] {
        CUBE_CORNERS.map(|[cx, cy, cz]| self.index(ix + cx, iy + cy, iz + cz))
    }

    /// Index of the sample nearest `p`, clamped into the grid.
    #[inline]
    pub fn nearest_index(&self, p: Vec3) -> usize {
        let g = (p - self.origin) * (1.0 / self.step);
        let clamp = |v: f32, n: usize| ((v.round() as isize).max(0) as usize).min(n - 1);
        self.index(clamp(g.x, self.nx), clamp(g.y, self.ny), clamp(g.z, self.nz))
    }
}

/// 6-connected BFS over an `nx × ny × nz` grid from all `seeds && passable` voxels.
/// Returns a mask of every `passable` voxel reachable from `seeds`.
pub fn flood_fill_grid3(
    passable: &[bool],
    seeds: &[bool],
    nx: usize,
    ny: usize,
    nz: usize,
) -> Vec<bool> {
    let total = nx * ny * nz;
    let mut reachable = vec![false; total];
    let mut queue = VecDeque::new();
    let stride_y = nz;
    let stride_x = ny * nz;

    for g in 0..total {
        if passable[g] && seeds[g] {
            reachable[g] = true;
            queue.push_back(g);
        }
    }

    while let Some(g) = queue.pop_front() {
        let ix = g / stride_x;
        let rem = g % stride_x;
        let iy = rem / stride_y;
        let iz = rem % stride_y;

        let mut try_push = |nx_i: usize, ny_i: usize, nz_i: usize| {
            let ng = nx_i * stride_x + ny_i * stride_y + nz_i;
            if passable[ng] && !reachable[ng] {
                reachable[ng] = true;
                queue.push_back(ng);
            }
        };

        if ix > 0 { try_push(ix - 1, iy, iz); }
        if ix + 1 < nx { try_push(ix + 1, iy, iz); }
        if iy > 0 { try_push(ix, iy - 1, iz); }
        if iy + 1 < ny { try_push(ix, iy + 1, iz); }
        if iz > 0 { try_push(ix, iy, iz - 1); }
        if iz + 1 < nz { try_push(ix, iy, iz + 1); }
    }

    reachable
}

/// Groups `true` voxels in `mask` into 6-connected components of `(ix, iy, iz)` coordinates.
pub fn connected_components_grid3(
    mask: &[bool],
    nx: usize,
    ny: usize,
    nz: usize,
) -> Vec<Vec<(usize, usize, usize)>> {
    let total = nx * ny * nz;
    let stride_y = nz;
    let stride_x = ny * nz;
    let mut visited = vec![false; total];
    let mut components = Vec::new();
    let mut queue = VecDeque::new();

    for start in 0..total {
        if !mask[start] || visited[start] {
            continue;
        }
        visited[start] = true;
        queue.push_back(start);
        let mut comp = Vec::new();

        while let Some(g) = queue.pop_front() {
            let ix = g / stride_x;
            let rem = g % stride_x;
            let iy = rem / stride_y;
            let iz = rem % stride_y;
            comp.push((ix, iy, iz));

            let mut try_push = |nx_i: usize, ny_i: usize, nz_i: usize| {
                let ng = nx_i * stride_x + ny_i * stride_y + nz_i;
                if mask[ng] && !visited[ng] {
                    visited[ng] = true;
                    queue.push_back(ng);
                }
            };
            if ix > 0 { try_push(ix - 1, iy, iz); }
            if ix + 1 < nx { try_push(ix + 1, iy, iz); }
            if iy > 0 { try_push(ix, iy - 1, iz); }
            if iy + 1 < ny { try_push(ix, iy + 1, iz); }
            if iz > 0 { try_push(ix, iy, iz - 1); }
            if iz + 1 < nz { try_push(ix, iy, iz + 1); }
        }
        components.push(comp);
    }

    components
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grid3_index_round_trips() {
        let grid = Grid3 { origin: Vec3::ZERO, step: 1.0, nx: 3, ny: 4, nz: 5 };
        let [sx, sy, sz] = grid.strides();
        assert_eq!(grid.index(2, 3, 4), 2 * sx + 3 * sy + 4 * sz);
        assert_eq!(grid.coords(grid.index(2, 1, 3)), [2, 1, 3]);
    }

    #[test]
    fn grid2_nearest_clamps() {
        let grid = Grid2 { origin: Vec2::ZERO, step: 0.5, nx: 4, ny: 3 };
        assert_eq!(grid.nearest(Vec2::new(0.74, 0.26)), (1, 1));
        assert_eq!(grid.nearest(Vec2::new(-5.0, 99.0)), (0, 2));
    }
}
