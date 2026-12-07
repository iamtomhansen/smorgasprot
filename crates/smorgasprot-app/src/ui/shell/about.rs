//! The About window: icon, name, version, author, and source repository.

use crate::icons;
use crate::state::UiState;
use egui::{Context, RichText, Vec2};

const ABOUT_ICON_SIZE_PX: f32 = 96.0;

pub fn show(ctx: &Context, state: &mut UiState) {
    let mut open = state.panels.about;
    egui::Window::new("About SmörgåsProt")
        .open(&mut open)
        .collapsible(false)
        .resizable(false)
        .anchor(egui::Align2::CENTER_CENTER, Vec2::ZERO)
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                if let Some(tex) = icons::app_icon_texture(ctx) {
                    let (rect, _) = ui.allocate_exact_size(Vec2::splat(ABOUT_ICON_SIZE_PX), egui::Sense::hover());
                    let uv = egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0));
                    ui.painter().image(tex.id(), rect, uv, egui::Color32::WHITE);
                    ui.add_space(10.0);
                }
                ui.vertical(|ui| {
                    ui.heading(RichText::new("SmörgåsProt").strong());
                    ui.label(format!("Version {}", env!("CARGO_PKG_VERSION")));
                    ui.add_space(6.0);
                    ui.label(format!("Created by {}", env!("CARGO_PKG_AUTHORS").replace(':', ", ")));
                    ui.hyperlink(env!("CARGO_PKG_REPOSITORY"));
                });
            });
        });
    state.panels.about = open;
}
