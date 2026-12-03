//! Console window: the full message history, newest last.

use super::status_bar::severity_color;
use crate::state::UiState;
use egui::{Context, RichText, ScrollArea};
use std::time::Duration;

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
                    let clock = entry.clock.map_or_else(|| "--:--:--".to_owned(), |t| t.to_string());
                    let elapsed = entry.elapsed.map_or_else(String::new, format_elapsed);
                    ui.weak(RichText::new(format!("{clock} {elapsed:>8}")).monospace());
                    ui.colored_label(severity_color(entry.severity, &chrome), &entry.text);
                });
            }
        });
    });
    state.panels.console = open;
}

/// Milliseconds under a second, else seconds, so short and long jobs both read at a glance.
fn format_elapsed(elapsed: Duration) -> String {
    let s = elapsed.as_secs_f64();
    if s < 1.0 { format!("{:.0} ms", s * 1000.0) } else { format!("{s:.2} s") }
}
