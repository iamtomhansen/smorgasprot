//! Vector icons painted with egui shapes: crisp at any size and independent of the font's glyph
//! coverage. Each icon is drawn in a unit square mapped onto the target rect.

mod draw;

use egui::{Color32, Painter, Rect, Response, Sense, Stroke, Ui, Vec2, Widget, WidgetInfo, WidgetType};

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Icon {
    /// Folder: open a file from disk.
    Open,
    /// Database cylinder: fetch from a structure database.
    Fetch,
    /// Blank page with a folded corner: start empty.
    Blank,
    /// Prompt chevron in a box: the message console.
    Console,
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
            Self::Console => draw::console(painter, &frame),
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

/// A compact selectable button: the icon at text height before a label, for toolbars and status
/// bars. Looks and behaves like `Ui::selectable_label`.
pub struct IconButton<'a> {
    icon: Icon,
    label: &'a str,
    selected: bool,
}

impl<'a> IconButton<'a> {
    pub fn new(icon: Icon, label: &'a str) -> Self {
        Self { icon, label, selected: false }
    }

    pub fn selected(mut self, selected: bool) -> Self {
        self.selected = selected;
        self
    }
}

impl Widget for IconButton<'_> {
    fn ui(self, ui: &mut Ui) -> Response {
        let font = egui::TextStyle::Button.resolve(ui.style());
        let galley = ui.painter().layout_no_wrap(self.label.to_owned(), font.clone(), Color32::PLACEHOLDER);
        let padding = ui.spacing().button_padding;
        let gap = ui.spacing().icon_spacing;
        let icon_side = font.size;
        let size = Vec2::new(
            2.0 * padding.x + icon_side + gap + galley.size().x,
            (2.0 * padding.y + galley.size().y.max(icon_side)).max(ui.spacing().interact_size.y),
        );
        let (rect, response) = ui.allocate_exact_size(size, Sense::click());
        response.widget_info(|| {
            WidgetInfo::selected(WidgetType::SelectableLabel, ui.is_enabled(), self.selected, self.label)
        });

        if ui.is_rect_visible(rect) {
            let visuals = ui.style().interact_selectable(&response, self.selected);
            let painter = ui.painter();
            if self.selected || response.hovered() || response.highlighted() || response.has_focus() {
                let frame = rect.expand(visuals.expansion);
                painter.rect(frame, visuals.corner_radius, visuals.weak_bg_fill, visuals.bg_stroke, egui::StrokeKind::Inside);
            }
            let color = visuals.text_color();
            let icon_rect = Rect::from_center_size(
                egui::pos2(rect.left() + padding.x + 0.5 * icon_side, rect.center().y),
                Vec2::splat(icon_side),
            );
            self.icon.paint(painter, icon_rect, color);
            let text_pos = egui::pos2(icon_rect.right() + gap, rect.center().y - 0.5 * galley.size().y);
            painter.galley(text_pos, galley, color);
        }
        response
    }
}

/// Decodes the embedded `assets/icon.png` into `(rgba, width, height)` pixels.
pub fn app_icon_rgba() -> Option<(Vec<u8>, u32, u32)> {
    const ICON_PNG: &[u8] = include_bytes!("../../../assets/icon.png");
    let mut decoder = png::Decoder::new(std::io::Cursor::new(ICON_PNG));
    decoder.set_transformations(png::Transformations::EXPAND | png::Transformations::ALPHA);
    let mut reader = decoder.read_info().ok()?;
    let mut rgba = vec![0; reader.output_buffer_size()?];
    let info = reader.next_frame(&mut rgba).ok()?;
    rgba.truncate(info.buffer_size());
    Some((rgba, info.width, info.height))
}

/// Uploads the embedded app icon to egui once per context and returns a cached texture handle.
pub fn app_icon_texture(ctx: &egui::Context) -> Option<egui::TextureHandle> {
    let key = egui::Id::new("smorgasprot_app_icon_tex");
    if let Some(tex) = ctx.data_mut(|d| d.get_temp::<egui::TextureHandle>(key)) {
        return Some(tex);
    }
    let (rgba, w, h) = app_icon_rgba()?;
    let image = egui::ColorImage::from_rgba_unmultiplied([w as usize, h as usize], &rgba);
    let tex = ctx.load_texture("smorgasprot_app_icon", image, egui::TextureOptions::LINEAR);
    ctx.data_mut(|d| d.insert_temp(key, tex.clone()));
    Some(tex)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn app_icon_decodes_to_rgba() {
        let (rgba, w, h) = app_icon_rgba().expect("embedded assets/icon.png should decode");
        assert_eq!((w, h), (256, 256));
        assert_eq!(rgba.len(), (w * h * 4) as usize);
        assert!(rgba.iter().any(|&b| b > 0));
    }
}
