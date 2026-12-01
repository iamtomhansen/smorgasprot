//! Blank-slate welcome screen shown when no structure is loaded yet.

use crate::action::{Action, LoadAction};
use crate::icons::{Icon, IconTile};
use crate::loader::DatasetSpec;
use crate::state::UiState;
use egui::{Align, Layout, RichText, Ui, Vec2};

/// Size of each start-option tile (px).
const TILE_SIZE: Vec2 = Vec2::new(132.0, 104.0);

/// Renders the welcome screen with quick instructions, the ways to start, and bundled examples.
pub fn show(ui: &mut Ui, loading: bool, state: &mut UiState, actions: &mut Vec<Action>) {
    let examples = DatasetSpec::builtin_examples();
    ui.centered_and_justified(|ui| {
        ui.allocate_ui_with_layout(
            egui::vec2(520.0, 0.0),
            Layout::top_down(Align::Center),
            |ui| {
                // Main title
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

                // Centered row of start options.
                let tiles = 3.0;
                let spacing = ui.spacing().item_spacing.x;
                let row_width = tiles * TILE_SIZE.x + (tiles - 1.0) * spacing;
                ui.allocate_ui(Vec2::new(row_width, TILE_SIZE.y), |ui| {
                    ui.horizontal(|row| {
                        if row
                            .add_enabled(!loading, IconTile::new(Icon::Open, "Open…").size(TILE_SIZE))
                            .on_hover_text("Open a .pdb or .cif file from disk")
                            .clicked()
                        {
                            actions.push(Action::Load(LoadAction::OpenDialog));
                        }
                        if row
                            .add_enabled(!loading, IconTile::new(Icon::Fetch, "Fetch from PDB…").size(TILE_SIZE))
                            .on_hover_text("Download a structure from the Protein Data Bank by ID")
                            .clicked()
                        {
                            state.dialogs.fetch_pdb = Some(String::new());
                        }
                        row.add_enabled(false, IconTile::new(Icon::Blank, "Empty…").size(TILE_SIZE))
                            .on_disabled_hover_text("Start from an empty scene (coming with the scene builder)");
                    });
                });

                #[cfg(target_arch = "wasm32")]
                {
                    ui.add_space(12.0);
                    ui.label(
                        RichText::new(
                            "This browser version runs on a single CPU thread, so large interfaces \
                             may be slow. For full speed and every feature, download the desktop app!",
                        )
                        .weak()
                        .color(egui::Color32::GOLD)
                        .small(),
                    );
                }

                if loading {
                    ui.add_space(12.0);
                    ui.horizontal(|ui| {
                        ui.spinner();
                        ui.label("Loading structure...");
                    });
                }

                // Left-aligned list of example buttons, if any exist. For local builds, this uses
                // the examples bundled in the crate; for web builds, this fetches from the server.
                if !examples.is_empty() {
                    ui.vertical(|col| {
                        col.add_space(28.0);
                        col.separator();
                        col.add_space(12.0);
                        col.label(
                            RichText::new(
                                "Want to see how it works? Here are some handpicked examples with pre-set interfaces for you to explore:",
                            )
                            .weak(),
                        );
                        col.add_space(10.0);
                        for spec in examples {
                            if col.add_enabled(!loading, egui::Button::new(&spec.title)).clicked() {
                                actions.push(Action::Load(LoadAction::Example(spec)));
                            }
                            col.add_space(4.0);
                        }
                    });
                }
            },
        );
    });
}
