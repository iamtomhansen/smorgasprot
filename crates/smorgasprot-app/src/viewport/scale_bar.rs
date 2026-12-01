//! Scale references in the viewport's bottom-right corner. The camera is orthographic, so 1 Å spans
//! `zoom` pixels at any depth.

use egui::{Color32, FontId, Painter, Rect, Vec2, pos2, vec2};

/// Inset (px) from the viewport's right and bottom edges, kept however large the mark grows.
const MARGIN_PX: f32 = 16.0;
/// Space (px) between the mark and its label.
const LABEL_GAP_PX: f32 = 4.0;
const FONT_PX: f32 = 11.0;
/// Thickness (px) of a length bar.
const BAR_HEIGHT_PX: f32 = 5.0;

/// What the scale reference shows.
pub enum ScaleMark {
    /// A 1 Å² square, to read territory areas against.
    UnitArea,
    /// A bar this many Å long.
    Length(f32),
}

/// Paints `mark` with its label centered beneath it.
pub fn paint(painter: &Painter, viewport: Rect, zoom: f32, mark: ScaleMark, ink: Color32) {
    let (size, text) = match mark {
        ScaleMark::UnitArea => (Vec2::splat(zoom), "1 Å²".to_owned()),
        ScaleMark::Length(a) => (vec2(a * zoom, BAR_HEIGHT_PX), format!("{a} Å")),
    };
    let galley = painter.layout_no_wrap(text, FontId::proportional(FONT_PX), ink);
    // Right-align whichever is wider, so a mark grown by zooming in pushes left, not off the edge.
    let width = size.x.max(galley.size().x);
    let center_x = viewport.right() - MARGIN_PX - 0.5 * width;
    let label_top = viewport.bottom() - MARGIN_PX - galley.size().y;
    let mark_center = pos2(center_x, label_top - LABEL_GAP_PX - 0.5 * size.y);
    painter.rect_filled(Rect::from_center_size(mark_center, size), 0.0, ink);
    painter.galley(pos2(center_x - 0.5 * galley.size().x, label_top), galley, ink);
}
