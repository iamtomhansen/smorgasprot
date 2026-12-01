//! Vector icons painted with egui shapes: crisp at any size and independent of the font's glyph
//! coverage. Each icon is drawn in a unit square mapped onto the target rect.

mod draw;

use egui::{Color32, Painter, Rect, Response, Sense, Stroke, Ui, Vec2, Widget};

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Icon {
    /// Folder: open a file from disk.
    Open,
    /// Database cylinder: fetch from a structure database.
    Fetch,
    /// Blank page with a folded corner: start empty.
    Blank,
}

impl Icon {
    /// Paints the icon as strokes of `color` filling `rect` (best square).
    pub fn paint(self, painter: &Painter, rect: Rect, color: Color32) {
        let side = rect.width().min(rect.height());
        let frame = draw::Frame {
            origin: rect.center() - Vec2::splat(0.5 * side),
            side,
            stroke: Stroke::new((side / 16.0).max(1.0), color),
        };
        match self {
            Self::Open => draw::folder(painter, &frame),
            Self::Fetch => draw::database(painter, &frame),
            Self::Blank => draw::page(painter, &frame),
        }
    }
}

/// A tile-shaped button: an icon above a label, for prominent choices like the welcome screen's.
pub struct IconTile<'a> {
    icon: Icon,
    label: &'a str,
    size: Vec2,
}

impl<'a> IconTile<'a> {
    pub fn new(icon: Icon, label: &'a str) -> Self {
        Self { icon, label, size: Vec2::new(132.0, 104.0) }
    }

    pub fn size(mut self, size: Vec2) -> Self {
        self.size = size;
        self
    }
}

impl Widget for IconTile<'_> {
    fn ui(self, ui: &mut Ui) -> Response {
        let (rect, response) = ui.allocate_exact_size(self.size, Sense::click());
        if ui.is_rect_visible(rect) {
            let visuals = ui.style().interact(&response);
            let painter = ui.painter();
            painter.rect(rect, visuals.corner_radius, visuals.weak_bg_fill, visuals.bg_stroke, egui::StrokeKind::Inside);

            let icon_side = 0.42 * self.size.y;
            let icon_rect = Rect::from_center_size(
                egui::pos2(rect.center().x, rect.top() + 0.12 * self.size.y + 0.5 * icon_side),
                Vec2::splat(icon_side),
            );
            self.icon.paint(painter, icon_rect, visuals.fg_stroke.color);
            painter.text(
                egui::pos2(rect.center().x, rect.bottom() - 0.14 * self.size.y),
                egui::Align2::CENTER_CENTER,
                self.label,
                egui::FontId::proportional(14.0),
                visuals.text_color(),
            );
        }
        response
    }
}
