//! Icon geometry, in unit-square coordinates (0,0 top-left to 1,1 bottom-right).

use egui::{Painter, Pos2, Shape, Stroke, Vec2};

/// Maps unit-square points onto a square of `side` at `origin`.
pub struct Frame {
    pub origin: Pos2,
    pub side: f32,
    pub stroke: Stroke,
}

impl Frame {
    fn at(&self, x: f32, y: f32) -> Pos2 {
        self.origin + Vec2::new(x, y) * self.side
    }

    fn closed(&self, painter: &Painter, points: &[(f32, f32)]) {
        let points = points.iter().map(|&(x, y)| self.at(x, y)).collect();
        painter.add(Shape::closed_line(points, self.stroke));
    }

    fn open(&self, painter: &Painter, points: &[(f32, f32)]) {
        let points = points.iter().map(|&(x, y)| self.at(x, y)).collect();
        painter.add(Shape::line(points, self.stroke));
    }

    /// Points along an axis-aligned ellipse from angle `from` to `to` (radians; 0 = right, π/2 = down).
    fn arc(&self, center: (f32, f32), radii: (f32, f32), from: f32, to: f32) -> Vec<(f32, f32)> {
        const SEGMENTS: usize = 24;
        (0..=SEGMENTS)
            .map(|k| {
                let t = from + (to - from) * k as f32 / SEGMENTS as f32;
                (center.0 + radii.0 * t.cos(), center.1 + radii.1 * t.sin())
            })
            .collect()
    }
}

/// A simple squared folder.
pub fn folder(painter: &Painter, f: &Frame) {
    f.closed(painter, &[(0.08, 0.22), (0.38, 0.22), (0.46, 0.31), (0.92, 0.31), (0.92, 0.80), (0.08, 0.80)]);
    f.open(painter, &[(0.08, 0.42), (0.92, 0.42)]);
}

/// A simple database cylinder.
pub fn database(painter: &Painter, f: &Frame) {
    use std::f32::consts::{PI, TAU};
    let (cx, rx, ry) = (0.5, 0.32, 0.11);
    f.closed(painter, &f.arc((cx, 0.22), (rx, ry), 0.0, TAU));
    for y in [0.42, 0.62, 0.80] {
        f.open(painter, &f.arc((cx, y), (rx, ry), 0.0, PI));
    }
    f.open(painter, &[(cx - rx, 0.22), (cx - rx, 0.80)]);
    f.open(painter, &[(cx + rx, 0.22), (cx + rx, 0.80)]);
}

/// A simple dogeared page.
pub fn page(painter: &Painter, f: &Frame) {
    f.closed(painter, &[(0.22, 0.10), (0.60, 0.10), (0.78, 0.28), (0.78, 0.90), (0.22, 0.90)]);
    f.open(painter, &[(0.60, 0.10), (0.60, 0.28), (0.78, 0.28)]);
}

/// A simple console >.
pub fn console(painter: &Painter, f: &Frame) {
    // Box
    f.closed(painter, &[(0.10, 0.10), (0.90, 0.10), (0.90, 0.90), (0.10, 0.90)]);
    // > chevron
    f.open(painter, &[(0.30, 0.33), (0.70, 0.50), (0.30, 0.77)]);
}