//! Reference grid drawn on the interface tangent plane (plane-local `n = 0`).

use crate::camera::CameraState;
use crate::state::GridParams;
use crate::style::palette;
use egui::{Color32, Painter, Rect, Stroke};
use glam::Vec3;

/// Default symmetric fallback half-extent (Å) when no visible atoms are present.
pub const FALLBACK_EXTENT_A: f32 = 20.0;

/// Asymmetric `(u, v)` bounds of the reference grid on the `n = 0` plane (Å).
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct GridBounds {
    pub u_min: f32,
    pub u_max: f32,
    pub v_min: f32,
    pub v_max: f32,
}

impl GridBounds {
    /// Symmetric square grid `[-extent, extent]` along both `u` and `v`.
    pub fn symmetric(extent: f32) -> Self {
        let e = extent.max(0.0);
        Self { u_min: -e, u_max: e, v_min: -e, v_max: e }
    }

    /// Computes asymmetric grid bounds that stretch `margin_a` beyond the furthest point along
    /// each axis (`-u, +u, -v, +v`), snapped outward to integer multiples of `step_a`.
    /// Falls back to a symmetric grid around the origin when `points` is empty.
    pub fn from_uv_points(
        points: impl IntoIterator<Item = [f32; 2]>,
        margin_a: f32,
        step_a: f32,
    ) -> Self {
        let mut u_min = f32::INFINITY;
        let mut u_max = f32::NEG_INFINITY;
        let mut v_min = f32::INFINITY;
        let mut v_max = f32::NEG_INFINITY;
        for [u, v] in points {
            u_min = u_min.min(u);
            u_max = u_max.max(u);
            v_min = v_min.min(v);
            v_max = v_max.max(v);
        }
        let step = step_a.max(0.5);
        if !u_min.is_finite() {
            let e = (FALLBACK_EXTENT_A / step).ceil() * step;
            return Self::symmetric(e);
        }
        let m = margin_a.max(0.0);
        Self {
            u_min: ((u_min - m) / step).floor() * step,
            u_max: ((u_max + m) / step).ceil() * step,
            v_min: ((v_min - m) / step).floor() * step,
            v_max: ((v_max + m) / step).ceil() * step,
        }
    }
}

/// Iterates over every `(a, b)` line segment of the tangent-plane grid in plane-local space (`n = 0`).
pub fn for_each_segment(grid: &GridParams, bounds: GridBounds, mut emit: impl FnMut(Vec3, Vec3)) {
    let step = grid.step_a();
    let eps = step * 1e-3;
    let mut u = bounds.u_min;
    while u <= bounds.u_max + eps {
        emit(Vec3::new(u, bounds.v_min, 0.0), Vec3::new(u, bounds.v_max, 0.0));
        u += step;
    }
    let mut v = bounds.v_min;
    while v <= bounds.v_max + eps {
        emit(Vec3::new(bounds.u_min, v, 0.0), Vec3::new(bounds.u_max, v, 0.0));
        v += step;
    }
}

/// Paints the tangent-plane grid underneath all scene geometry (CPU fallback & Cartography).
pub fn paint(
    painter: &Painter,
    rect: Rect,
    camera: &CameraState,
    grid: &GridParams,
    bounds: GridBounds,
    color: Color32,
) {
    if !grid.visible() {
        return;
    }
    let stroke = Stroke::new(1.0_f32, palette::with_alpha(color, grid.alpha));
    for_each_segment(grid, bounds, |a, b| {
        painter.line_segment([camera.project(a, rect).0, camera.project(b, rect).0], stroke);
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn asymmetric_bounds_snap_outward_to_step() {
        let b = GridBounds::from_uv_points([[1.0, -3.0], [18.2, 6.4]], 10.0, 5.0);
        assert_eq!(b, GridBounds { u_min: -10.0, u_max: 30.0, v_min: -15.0, v_max: 20.0 });
    }
}
