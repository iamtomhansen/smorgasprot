//! Web build: dims the window while CPU work is about to freeze the page, saying what it is.

use egui::{Align2, Color32, Context, Id, Order, RichText, Sense};

/// Paints a full-window dimmer with `label`, which also swallows clicks until the work is done.
pub fn show(ctx: &Context, label: &str) {
    let screen = ctx.screen_rect();
    egui::Area::new(Id::new("busy_overlay"))
        .order(Order::Foreground)
        // Snap in: only one frame paints before the work freezes the page.
        .fade_in(false)
        .fixed_pos(screen.min)
        .show(ctx, |ui| {
            ui.allocate_rect(screen, Sense::click_and_drag());
            ui.painter().rect_filled(screen, 0.0, Color32::from_black_alpha(140));
        });
    egui::Area::new(Id::new("busy_overlay_message"))
        .order(Order::Tooltip)
        .fade_in(false)
        .anchor(Align2::CENTER_CENTER, egui::Vec2::ZERO)
        .show(ctx, |ui| {
            egui::Frame::popup(ui.style()).show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label(RichText::new(label).strong());
                });
                ui.weak("The browser version of SmörgåsProt uses only one thread. Working...");
            });
        });
}
