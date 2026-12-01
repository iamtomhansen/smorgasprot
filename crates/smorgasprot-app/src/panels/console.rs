//! Console window: the full message history, newest last.

use super::status_bar::severity_color;
use crate::state::UiState;
use egui::{Context, RichText, ScrollArea};

pub fn show(ctx: &Context, state: &mut UiState) {
    let mut open = state.panels.console;
    let chrome = state.palette.chrome.clone();
    egui::Window::new("Console").open(&mut open).default_size([520.0, 260.0]).show(ctx, |ui| {
        ui.horizontal(|ui| {
            ui.weak(format!("{} messages", state.console.entries().len()));
            if ui.small_button("Clear").clicked() {
                state.console.clear();
            }
        });
        ui.separator();
        ScrollArea::vertical().stick_to_bottom(true).auto_shrink([false, false]).show(ui, |ui| {
            for entry in state.console.entries() {
                ui.horizontal_wrapped(|ui| {
                    ui.weak(RichText::new(format!("{:>8.2}s", entry.time)).monospace());
                    ui.colored_label(severity_color(entry.severity, &chrome), &entry.text);
                });
            }
        });
    });
    state.panels.console = open;
}
