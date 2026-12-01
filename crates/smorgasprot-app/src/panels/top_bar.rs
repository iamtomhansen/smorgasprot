//! Top menu bar: File and View menus, and the workspace tabs.

use crate::action::{Action, ExportAction, LoadAction, WorkspaceAction};
use crate::state::{UiState, WorkspaceTab};
use super::widgets::Tab;
use egui::Ui;

/// Renders the menu bar; app-level effects are pushed to `actions`.
pub fn show(ui: &mut Ui, has_dataset: bool, state: &mut UiState, actions: &mut Vec<Action>) {
    egui::menu::bar(ui, |ui| {
        // File menu
        ui.menu_button("File", |ui| {
            if ui.button("Open Structure…").clicked() {
                actions.push(Action::Load(LoadAction::OpenDialog));
                ui.close_menu();
            }
            if ui.button("Fetch from PDB…").clicked() {
                state.dialogs.fetch_pdb = Some(String::new());
                ui.close_menu();
            }
            if ui.button("Close Structure").clicked() {
                actions.push(Action::Workspace(WorkspaceAction::CloseActive));
                ui.close_menu();
            }
            ui.separator();
            if ui.button("Export Viewport PNG…").clicked() {
                actions.push(Action::Export(ExportAction::Png));
                ui.close_menu();
            }
            // Slated for future removal or refactor.
            // if ui.button("Export Standalone HTML Report…").clicked() {
            //     actions.push(Action::Export(ExportAction::Html));
            //     ui.close_menu();
            // }

            // Browsers own the tab lifecycle, so Quit is native-only.
            #[cfg(not(target_arch = "wasm32"))]
            {
                ui.separator();
                if ui.button("Quit").clicked() {
                    state.dialogs.confirm_quit = true;
                    ui.close_menu();
                }
            }
        });

        // Edit menu
        ui.menu_button("Edit", |ui| {
            if ui.button("Preferences…").clicked() {
                state.panels.preferences = !state.panels.preferences;
                ui.close_menu();
            }
        });

        // View menu
        ui.menu_button("View", |ui| {
            if ui.button("Reset Camera").clicked() {
                state.active_camera_mut().reset();
                ui.close_menu();
            }
            ui.separator();
            ui.checkbox(&mut state.dark_mode, "Dark Mode");
            ui.separator();
            ui.checkbox(&mut state.panels.left_controls, "Controls Panel");
            ui.checkbox(&mut state.panels.right_inspector, "Inspector Panel");
            ui.checkbox(&mut state.panels.status_bar, "Status Bar");
        });
    });

    if has_dataset {
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 2.0;
            for (tab, label) in [
                (WorkspaceTab::Slice, "1. Slice (Interfaces)"),
                (WorkspaceTab::Cartography, "2. Sandwich (2D/3D Cartography)"),
                (WorkspaceTab::Garnish, "3. Garnish (Presentation)"),
            ] {
                if ui.add(Tab::new(label, state.active_tab == tab)).clicked() {
                    state.switch_tab(tab);
                }
            }
        });
    }
}
