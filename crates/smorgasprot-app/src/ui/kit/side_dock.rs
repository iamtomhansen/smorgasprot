//! Side panels that slide out of the way instead of vanishing, leaving a tab on the viewport's edge
//! to bring them back.

use egui::panel::Side;
use egui::{Context, CornerRadius, Rect, Sense, SidePanel, Stroke, Ui, Vec2, pos2};

/// Edge tab size (px): narrow so it covers little of the viewport.
const TAB_SIZE: Vec2 = Vec2::new(14.0, 44.0);

/// Shows `panel` while `open`, sliding between states.
pub fn show(ctx: &Context, panel: SidePanel, open: bool, add_contents: impl FnOnce(&mut Ui)) {
    panel.show_animated(ctx, open, add_contents);
}

/// The tab that toggles the panel on `side`, on that edge of `viewport` (the space the side panels
/// leave). Call from inside the central panel after its contents: it then takes clicks ahead of
/// the viewport and paints beneath floating windows. `name` labels its tooltip.
pub fn tab(ui: &mut Ui, viewport: Rect, side: Side, name: &str, open: &mut bool) {
    let edge_x = match side {
        Side::Left => viewport.left(),
        Side::Right => viewport.right() - TAB_SIZE.x,
    };
    let rect = Rect::from_min_size(pos2(edge_x, viewport.center().y - 0.5 * TAB_SIZE.y), TAB_SIZE);
    let response = ui.interact(rect, ui.id().with(("side_dock_tab", name)), Sense::click());
    let hint = if *open { format!("Hide {name}") } else { format!("Show {name}") };
    if response.clicked() {
        *open = !*open;
    }
    let response = response.on_hover_text(hint);

    let visuals = ui.style().interact(&response);
    let r = visuals.corner_radius.nw.max(4);
    let corners = match side {
        Side::Left => CornerRadius { nw: 0, sw: 0, ne: r, se: r },
        Side::Right => CornerRadius { nw: r, sw: r, ne: 0, se: 0 },
    };
    // The central panel's own clip rect stops at its margin; the tab sits flush on the edge.
    let painter = ui.painter().with_clip_rect(viewport);
    painter.rect(rect, corners, visuals.weak_bg_fill, visuals.bg_stroke, egui::StrokeKind::Inside);

    // Points toward the panel's side to tuck it in, away from it to bring it out.
    let points_left = (side == Side::Left) == *open;
    let (half_w, half_h) = (0.12 * rect.width(), 0.12 * rect.height());
    let (tip, back) = if points_left { (-half_w, half_w) } else { (half_w, -half_w) };
    let c = rect.center();
    let chevron = vec![pos2(c.x + back, c.y - half_h), pos2(c.x + tip, c.y), pos2(c.x + back, c.y + half_h)];
    painter.add(egui::Shape::line(chevron, Stroke::new(1.5_f32, visuals.fg_stroke.color)));
}
