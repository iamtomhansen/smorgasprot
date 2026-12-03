//! Fetch from PDB dialog: type IDs, then submit a `LoadAction::FetchPdb`.

use crate::action::{Action, LoadAction};
use crate::platform::fetch::parse_pdb_ids;
use crate::state::UiState;
use egui::{Align2, Context, Key, TextEdit, Vec2};

pub fn show(ctx: &Context, state: &mut UiState, actions: &mut Vec<Action>) {
    let warning = state.palette.chrome.warning;
    let Some(input) = state.dialogs.fetch_pdb.as_mut() else { return };
    let mut open = true;
    let mut close = false;
    egui::Window::new("Fetch from PDB")
        .collapsible(false)
        .resizable(false)
        .anchor(Align2::CENTER_CENTER, Vec2::ZERO)
        .open(&mut open)
        .show(ctx, |ui| {
            ui.label("PDB IDs, separated by spaces or commas:");
            let field = ui.add(TextEdit::singleline(input).hint_text("e.g. 7JVB").desired_width(260.0));
            field.request_focus();
            let (ids, invalid) = parse_pdb_ids(input);
            if !invalid.is_empty() {
                ui.colored_label(warning, format!("Not a PDB ID: {}", invalid.join(", ")));
            }
            let valid = !ids.is_empty() && invalid.is_empty();
            let mut fetch = valid && ui.input(|i| i.key_pressed(Key::Enter));
            ui.horizontal(|ui| {
                fetch |= ui.add_enabled(valid, egui::Button::new("Fetch")).clicked();
                close |= ui.button("Cancel").clicked();
            });
            if fetch {
                actions.push(Action::Load(LoadAction::FetchPdb(ids)));
                close = true;
            }
            close |= ui.input(|i| i.key_pressed(Key::Escape));
        });
    if close || !open {
        state.dialogs.fetch_pdb = None;
    }
}
