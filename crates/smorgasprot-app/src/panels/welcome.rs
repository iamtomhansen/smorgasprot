//! Blank-slate welcome screen shown when no structure is loaded yet.

use crate::action::Action;
use crate::loader::DatasetSpec;
use egui::{Align, Layout, RichText, Ui};

/// Renders the welcome screen with quick instructions, an Open button, and bundled examples.
pub fn show(ui: &mut Ui, loading: bool, actions: &mut Vec<Action>) {
    let examples = DatasetSpec::builtin_examples();
    ui.centered_and_justified(|ui| {
        ui.allocate_ui_with_layout(
            egui::vec2(520.0, 0.0),
            Layout::top_down(Align::Center),
            |ui| {
                ui.heading(RichText::new("SmörgåsProt").size(28.0).strong());
                ui.add_space(6.0);
                ui.label(
                    RichText::new("Protein interface analysis and visualization.")
                        .weak()
                        .size(14.0),
                );
                ui.add_space(16.0);
                ui.label(
                    "Open a .pdb or .cif structure file (or drag and drop one onto this window) \
                     to inspect chain surfaces, define interface groups in Slice, explore 2D/3D \
                     projected territories in Sandwich, and style representations in Garnish.",
                );
                ui.add_space(16.0);

                #[cfg(not(target_arch = "wasm32"))]
                if ui
                    .add_enabled(!loading, egui::Button::new(RichText::new("📂 Open…").size(15.0)))
                    .clicked()
                {
                    actions.push(Action::OpenFileDialog);
                }

                if loading {
                    ui.add_space(12.0);
                    ui.horizontal(|ui| {
                        ui.spinner();
                        ui.label("Loading structure…");
                    });
                }

                if !examples.is_empty() {
                    ui.add_space(28.0);
                    ui.separator();
                    ui.add_space(12.0);
                    ui.label(
                        RichText::new(
                            "Want to see how it works? Here are some handpicked examples with pre-set interfaces for you to explore:",
                        )
                        .weak(),
                    );
                    ui.add_space(10.0);
                    for spec in examples {
                        if ui.add_enabled(!loading, egui::Button::new(&spec.title)).clicked() {
                            actions.push(Action::LoadExample(spec));
                        }
                        ui.add_space(4.0);
                    }
                }
            },
        );
    });
}
