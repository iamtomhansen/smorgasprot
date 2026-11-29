//! Top menu bar: File and View menus, workspace tabs, and the dataset picker.

use crate::action::Action;
use crate::dataset::ViewerDataset;
use crate::state::{UiState, WorkspaceTab};
use egui::{Align, ComboBox, Layout, Ui};
use smorgasprot_core::InterfaceSide;

/// Renders the menu bar; app-level effects are pushed to `actions`.
pub fn show(ui: &mut Ui, datasets: &[ViewerDataset], active: usize, state: &mut UiState, actions: &mut Vec<Action>) {
    egui::menu::bar(ui, |ui| {
        ui.menu_button("File", |ui| {
            #[cfg(not(target_arch = "wasm32"))]
            {
                if ui.button("📂 Open Structure…").clicked() {
                    actions.push(Action::OpenFileDialog);
                    ui.close_menu();
                }
                ui.separator();
            }
            if ui.button("📷 Export Viewport PNG…").clicked() {
                actions.push(Action::ExportPng);
                ui.close_menu();
            }
            if ui.button("💾 Export Standalone HTML Report…").clicked() {
                actions.push(Action::ExportHtml);
                ui.close_menu();
            }
            ui.separator();
            if ui.button("⚙ Preferences…").clicked() {
                state.panels.preferences = !state.panels.preferences;
                ui.close_menu();
            }
            // Browsers own the tab lifecycle, so Quit is native-only.
            #[cfg(not(target_arch = "wasm32"))]
            {
                ui.separator();
                if ui.button("Quit").clicked() {
                    ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
                }
            }
        });

        ui.menu_button("View", |ui| {
            if ui.button("🧭 Reset Camera / Align to Tangent Plane Π").clicked() {
                state.active_camera_mut().reset();
                ui.close_menu();
            }
            ui.separator();
            let s = &mut state.cartography;
            if ui.button("🔵 Solo Group A").clicked() {
                s.solo(InterfaceSide::SideA);
                ui.close_menu();
            }
            if ui.button("🟠 Solo Group B").clicked() {
                s.solo(InterfaceSide::SideB);
                ui.close_menu();
            }
            if ui.button("👁️ Show Both Groups").clicked() {
                s.show_both();
                ui.close_menu();
            }
            ui.separator();
            ui.checkbox(&mut state.dark_mode, "Dark Mode");
            ui.separator();
            ui.checkbox(&mut state.panels.left_controls, "Controls Panel");
            ui.checkbox(&mut state.panels.right_inspector, "Inspector Panel");
            ui.checkbox(&mut state.panels.status_bar, "Status Bar");
        });

        // Right-aligned dataset picker (layout is right-to-left, so the label comes last).
        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
            let Some(current) = datasets.get(active) else { return };
            ComboBox::from_id_salt("dataset_select").selected_text(&current.title).show_ui(ui, |ui| {
                for (idx, ds) in datasets.iter().enumerate() {
                    if ui.selectable_label(idx == active, &ds.title).clicked() && idx != active {
                        actions.push(Action::SelectDataset(idx));
                    }
                }
            });
            ui.label("Dataset:");
        });
    });

    if !datasets.is_empty() {
        ui.separator();
        ui.horizontal(|ui| {
            for (tab, label) in [
                (WorkspaceTab::Slice, "1. Slice (Interfaces)"),
                (WorkspaceTab::Cartography, "2. Sandwich (2D/3D Cartography)"),
                (WorkspaceTab::Garnish, "3. Garnish (Presentation)"),
            ] {
                if ui.selectable_label(state.active_tab == tab, label).clicked() {
                    state.switch_tab(tab);
                }
            }
        });
    }
}
