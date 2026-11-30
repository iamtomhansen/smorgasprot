//! Uniform 3D voxel spatial hash grid for fast neighborhood and contact queries.

use std::collections::HashMap;
use glam::{IVec2, IVec3, Vec2, Vec3};

/// Uniform 3D voxel spatial hash grid for fast neighborhood queries.
#[derive(Debug, Clone)]
pub struct SpatialGrid3D<T> {
    cell_size: f32,
    inv_cell_size: f32,
    cells: HashMap<IVec3, Vec<(T, Vec3)>>,
}

impl<T: Copy> SpatialGrid3D<T> {
    /// Creates a grid with the given positive cell size.
    pub fn new(cell_size: f32) -> Self {
        assert!(cell_size.is_finite() && cell_size > 0.0);

        Self {
            cell_size,
            inv_cell_size: cell_size.recip(),
            cells: HashMap::new(),
        }
    }

    /// Inserts an item at the given position.
    pub fn insert(&mut self, id: T, pos: Vec3) {
        assert!(pos.is_finite());

        let key = self.cell_coords(pos);
        self.cells.entry(key).or_default().push((id, pos));
    }

    /// Visits all indexed points within the query sphere. `f` is a callback function that receives
    /// the item ID, position, and squared distance to the query point.
    pub fn query_radius<F>(
        &self,
        pos: Vec3,
        radius: f32,
        mut f: F,
    )
    where
        F: FnMut(T, Vec3, f32),
    {
        assert!(pos.is_finite());
        assert!(radius.is_finite() && radius >= 0.0);

        let r_sq = radius * radius;
        let extent = Vec3::splat(radius);

        let min = self.cell_coords(pos - extent);
        let max = self.cell_coords(pos + extent);

        for x in min.x..=max.x {
            for y in min.y..=max.y {
                for z in min.z..=max.z {
                    let key = IVec3::new(x, y, z);

                    if let Some(bucket) = self.cells.get(&key) {
                        for &(id, point) in bucket {
                            let d2 = pos.distance_squared(point);

                            if d2 <= r_sq {
                                f(id, point, d2);
                            }
                        }
                    }
                }
            }
        }
    }

    /// Returns the cell size of the grid.
    pub fn cell_size(&self) -> f32 {
        self.cell_size
    }

    /// Returns the cell coordinates for a given position.
    #[inline]
    fn cell_coords(&self, pos: Vec3) -> IVec3 {
        (pos * self.inv_cell_size).floor().as_ivec3()
    }
}

/// Uniform 2D grid for fast neighborhood queries.
#[derive(Debug, Clone)]
pub struct SpatialGrid2D<T> {
    cell_size: f32,
    inv_cell_size: f32,
    cells: HashMap<IVec2, Vec<(T, Vec2)>>,
}

impl<T: Copy> SpatialGrid2D<T> {
    /// Creates a grid with the given positive cell size.
    pub fn new(cell_size: f32) -> Self {
        assert!(cell_size.is_finite() && cell_size > 0.0);

        Self {
            cell_size,
            inv_cell_size: cell_size.recip(),
            cells: HashMap::new(),
        }
    }

    /// Inserts an item at the given position.
    pub fn insert(&mut self, id: T, pos: Vec2) {
        assert!(pos.is_finite());

        let key = self.cell_coords(pos);
        self.cells.entry(key).or_default().push((id, pos));
    }

    /// Visits all indexed points within the query circle. `f` is a callback function that receives
    /// the item ID, position, and squared distance to the query point.
    pub fn query_radius<F>(
        &self,
        pos: Vec2,
        radius: f32,
        mut f: F,
    )
    where
        F: FnMut(T, Vec2, f32),
    {
        assert!(pos.is_finite());
        assert!(radius.is_finite() && radius >= 0.0);

        let r_sq = radius * radius;
        let extent = Vec2::splat(radius);

        let min = self.cell_coords(pos - extent);
        let max = self.cell_coords(pos + extent);

        for x in min.x..=max.x {
            for y in min.y..=max.y {
                let key = IVec2::new(x, y);

                if let Some(bucket) = self.cells.get(&key) {
                    for &(id, point) in bucket {
                        let d2 = pos.distance_squared(point);

                        if d2 <= r_sq {
                            f(id, point, d2);
                        }
                    }
                }
            }
        }
    }

    /// Returns the cell size of the grid.
    pub fn cell_size(&self) -> f32 {
        self.cell_size
    }

    /// Returns the cell coordinates for a given position.
    #[inline]
    fn cell_coords(&self, pos: Vec2) -> IVec2 {
        (pos * self.inv_cell_size).floor().as_ivec2()
    }
}