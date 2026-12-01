//! Confirms quitting, whether from File → Quit or the window's close button.

use crate::state::UiState;
use egui::{Context, Key, ViewportCommand};

/// Intercepts the window's close request until confirmed, and shows the confirmation while asked.
pub fn show(ctx: &Context, state: &mut UiState) {
    let dialogs = &mut state.dialogs;
    if ctx.input(|i| i.viewport().close_requested()) && !dialogs.quit_confirmed {
        ctx.send_viewport_cmd(ViewportCommand::CancelClose);
        dialogs.confirm_quit = true;
    }
    if !dialogs.confirm_quit {
        return;
    }

    let (mut quit, mut cancel) = (false, false);
    egui::Window::new("Quit SmörgåsProt?")
        .collapsible(false)
        .resizable(false)
        .anchor(egui::Align2::CENTER_CENTER, egui::Vec2::ZERO)
        .show(ctx, |ui| {
            ui.label("Are you sure you want to quit?");
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                quit = ui.button("Quit").clicked() || ui.input(|i| i.key_pressed(Key::Enter));
                cancel = ui.button("Cancel").clicked() || ui.input(|i| i.key_pressed(Key::Escape));
            });
        });
    if quit {
        dialogs.confirm_quit = false;
        dialogs.quit_confirmed = true;
        ctx.send_viewport_cmd(ViewportCommand::Close);
    } else if cancel {
        dialogs.confirm_quit = false;
    }
}
