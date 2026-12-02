//! The About window: name, version, author, and source repository.

use crate::state::UiState;
use egui::{Context, RichText};

pub fn show(ctx: &Context, state: &mut UiState) {
    let mut open = state.panels.about;
    egui::Window::new("About SmörgåsProt")
        .open(&mut open)
        .collapsible(false)
        .resizable(false)
        .anchor(egui::Align2::CENTER_CENTER, egui::Vec2::ZERO)
        .show(ctx, |ui| {
            ui.vertical_centered(|ui| {
                ui.heading(RichText::new("SmörgåsProt").strong());
                ui.label(format!("Version {}", env!("CARGO_PKG_VERSION")));
                ui.add_space(6.0);
                ui.label(format!("Created by {}", env!("CARGO_PKG_AUTHORS").replace(':', ", ")));
                ui.hyperlink(env!("CARGO_PKG_REPOSITORY"));
            });
        });
    state.panels.about = open;
}
