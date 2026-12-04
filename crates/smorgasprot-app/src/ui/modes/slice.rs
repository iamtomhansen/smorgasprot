//! Slice workspace mode ("1. Slice"): interface slicing controls, 3D complex/interface canvas,
//! and selection/diagnostics/legend inspector.

mod interface_builder;

use crate::action::Action;
use crate::dataset::{InterfaceTarget, ViewerDataset};
use crate::render::GpuSurfaceRenderer;
use crate::state::{BoundaryLayerStyle, PresentationCaps, RenderingSettings, UiState};
use crate::style::InterfaceSidePalette;
use crate::ui::kit::widgets::{
    UNIT_RANGE, max_text_width, param_group_controls, presentation_popover, row_height, section,
    slider, sphere_popovers, tween_presets, tween_slider,
};
use crate::ui::kit::{cards, legend};
use crate::viewport;
use egui::{Color32, RichText, ScrollArea, Ui};
use interface_builder::{InterfaceDraft, builder_popover};
use smorgasprot_core::InterfaceSide;

pub const TAB_LABEL: &str = "1. Slice (Interfaces)";

const INTERFACE_MESH_REMESH_DEBOUNCE_S: f64 = 0.2;

/// Central 3D viewport for the Slice workspace.
pub fn central_view(
    ui: &mut Ui,
    ds: &ViewerDataset,
    state: &mut UiState,
    rendering: &RenderingSettings,
    gpu: Option<&mut GpuSurfaceRenderer>,
) {
    viewport::show_slice(ui, ds, state, rendering, gpu);
}

/// Right-hand inspector for the Slice workspace: generalized 3D mesh readout/selector (chains & cavities),
/// interface diagnostics, and legend.
pub fn right_panel(ui: &mut Ui, ds: &ViewerDataset, state: &mut UiState) {
    ui.heading("Interface Inspector");
    ui.add_space(4.0);

    let sides = &state.palette.sides;
    let hovered_cavity = state.selection.hovered_cavity;
    let hovered_chain = state.selection.hovered_chain;
    let selected_cavity = state.selection.selected_cavity;
    let selected_chain = state.selection.selected_chain;

    section(ui, "Selected Mesh", |ui| {
        // Priority: live hover (cavity or chain) → pinned selection (cavity or chain) → hint.
        if let Some(id) = hovered_cavity
            && let Some(iface) = ds.active_interface()
            && let Some(rec) = iface.draw_geometry.cavities.cavities.get(id)
        {
            let is_pinned = selected_cavity == Some(id);
            if cards::cavity_card(ui, ds, &iface.draw_geometry.cavities, rec, sides, is_pinned) {
                state.selection.selected_cavity = None;
            }
        } else if let Some(cid) = hovered_chain {
            let is_pinned = selected_chain == Some(cid);
            if cards::chain_card(ui, ds, cid, sides, is_pinned) {
                state.selection.selected_chain = None;
            }
        } else if let Some(id) = selected_cavity
            && let Some(iface) = ds.active_interface()
            && let Some(rec) = iface.draw_geometry.cavities.cavities.get(id)
        {
            if cards::cavity_card(ui, ds, &iface.draw_geometry.cavities, rec, sides, true) {
                state.selection.selected_cavity = None;
            }
        } else if let Some(cid) = selected_chain {
            if cards::chain_card(ui, ds, cid, sides, true) {
                state.selection.selected_chain = None;
            }
        } else {
            ui.label("Hover or click any visible chain or cavity mesh in the viewport, or pick one below.");
        }

        if !ds.chains.is_empty() {
            ui.add_space(4.0);
            ui.separator();
            ui.label(RichText::new(format!("Chains ({})", ds.chains.len())).strong());
            egui::ScrollArea::vertical()
                .id_salt("slice_chain_selector_scroll")
                .max_height(110.0)
                .show(ui, |ui| {
                    for (idx, ch) in ds.chains.iter().enumerate() {
                        let cid = smorgasprot_core::structure::ChainIdx(idx as u32);
                        let selected = state.selection.selected_chain == Some(cid);
                        let side = ds.chain_side(&ch.chain_id);
                        let label = format!("Chain {} • {} res", ch.chain_id, ch.residue_count);
                        if ui
                            .selectable_label(selected, RichText::new(label).color(sides.side_light(side)))
                            .clicked()
                        {
                            if selected {
                                state.selection.selected_chain = None;
                            } else {
                                state.selection.selected_chain = Some(cid);
                                state.selection.selected_cavity = None;
                            }
                        }
                    }
                });
        }

        if let Some(iface) = ds.active_interface() {
            let cav = &iface.draw_geometry.cavities;
            if !cav.cavities.is_empty() {
                ui.add_space(4.0);
                ui.separator();
                ui.label(RichText::new(format!("Probe Cavities ({})", cav.cavities.len())).strong());
                let mut order: Vec<usize> = (0..cav.cavities.len()).collect();
                order.sort_by(|&a, &b| cav.cavities[b].volume_a3.total_cmp(&cav.cavities[a].volume_a3));
                egui::ScrollArea::vertical()
                    .id_salt("slice_cavity_selector_scroll")
                    .max_height(130.0)
                    .show(ui, |ui| {
                        for id in order {
                            let rec = &cav.cavities[id];
                            let selected = state.selection.selected_cavity == Some(id);
                            let kind = if rec.is_buried { "Buried" } else { "Channel" };
                            let label = format!(
                                "#{} {} • {:.1} Å³ (R {:.2} Å)",
                                id + 1,
                                kind,
                                rec.volume_a3,
                                rec.max_internal_radius_a
                            );
                            let color = if rec.is_buried { sides.cavity_buried } else { sides.cavity_channel };
                            if ui.selectable_label(selected, RichText::new(label).color(color)).clicked() {
                                if selected {
                                    state.selection.selected_cavity = None;
                                } else {
                                    state.selection.selected_cavity = Some(id);
                                    state.selection.selected_chain = None;
                                }
                            }
                        }
                    });
            }
        }
    });

    section(ui, "Interface Metrics & Diagnostics", |ui| {
        cards::diagnostics(ui, ds, &state.palette.sides);
    });

    let cx = &state.slice;
    let g = &state.garnish;
    let pal = &state.palette;
    section(ui, "Active Legend", |ui| {
        let mut any = legend::render_representation_legends(
            ui,
            ds,
            g,
            pal,
            cx.show_surface,
            cx.show_ribbon,
            cx.show_cartoon,
            cx.show_ball_stick,
            cx.show_spheres,
            "Complex spheres",
        );
        any |= legend::render_interface_legend(ui, ds, cx, g.bfactor_mode, &pal.thresholds, pal);
        if !any {
            ui.weak("Enable a representation to see its legend.");
        }
    });
}

/// Left-hand controls panel for the Slice workspace.
pub fn left_panel(ui: &mut Ui, ds: &mut ViewerDataset, state: &mut UiState, actions: &mut Vec<Action>) {
    ui.heading("Interface slicing");
    ui.add_space(4.0);

    let danger_color = state.palette.chrome.error;
    section(ui, "Active interface", |ui| {
        interface_manager(ui, ds, &state.palette.sides, danger_color, actions);
        ui.add_enabled(
            ds.active_interface().is_some(),
            egui::Checkbox::new(&mut state.slice.show_non_interface_chains, "Show non-interface chains"),
        )
        .on_hover_text("Draw chains that belong to neither group of the active interface");
    });

    // Display-only rename and color customization; does not affect chain assignment.
    section(ui, "1. Interface group names & palette", |ui| {
        let mut chosen = None;
        ui.horizontal(|ui| {
            ui.label("Palette:");
            egui::ComboBox::from_id_salt("color_palette_preset")
                .selected_text(&state.palette.name)
                .width(ui.available_width())
                .show_ui(ui, |ui| {
                    for s in &state.palette.available {
                        if ui.selectable_label(s.name == state.palette.name, &s.name).clicked() {
                            chosen = Some(s.name.clone());
                        }
                    }
                });
        });
        if let Some(name) = chosen {
            state.palette.apply_by_name(&name);
        }

        if let Some(iface) = ds.active_interface_mut() {
            egui::Grid::new("cx_group_names_grid")
                .num_columns(3)
                .spacing([6.0, 4.0])
                .show(ui, |ui| {
                    ui.color_edit_button_srgba(&mut state.palette.sides.side_a);
                    ui.label(RichText::new("Group A:").color(state.palette.sides.side_light(InterfaceSide::SideA)));
                    ui.text_edit_singleline(&mut iface.partition.group_a_name);
                    ui.end_row();

                    ui.color_edit_button_srgba(&mut state.palette.sides.side_b);
                    ui.label(RichText::new("Group B:").color(state.palette.sides.side_light(InterfaceSide::SideB)));
                    ui.text_edit_singleline(&mut iface.partition.group_b_name);
                    ui.end_row();
                });
        } else {
            ui.weak("No active interface selected.");
        }
    });

    let void_color = state.palette.sides.void;
    let s = &mut state.slice;
    section(ui, "2. Complex display", |ui| {
        ui.checkbox(&mut s.show_surface, RichText::new("Surface mesh").strong());
        if s.show_surface {
            slider(ui, "Alpha:", &mut s.surface_alpha, UNIT_RANGE);
        }

        ui.checkbox(&mut s.show_ribbon, RichText::new("Ribbon").strong());
        if s.show_ribbon {
            slider(ui, "Alpha:", &mut s.ribbon_alpha, UNIT_RANGE);
        }

        ui.checkbox(&mut s.show_cartoon, RichText::new("Cartoon (DSSP)").strong());
        if s.show_cartoon {
            slider(ui, "Alpha:", &mut s.cartoon_alpha, UNIT_RANGE);
        }

        ui.checkbox(&mut s.show_ball_stick, RichText::new("Ball-and-stick").strong());
        if s.show_ball_stick {
            slider(ui, "Alpha:", &mut s.ball_stick_alpha, UNIT_RANGE);
        }

        ui.checkbox(&mut s.show_spheres, RichText::new("Atom spheres (whole complex)").strong());
        if s.show_spheres {
            slider(ui, "Alpha:", &mut s.spheres_alpha, UNIT_RANGE);
        }
    });

    section(ui, "3. Interface analysis", |ui| {
        let now = ui.input(|i| i.time);
        let sheet_dirty = !ds.is_default_draw_interface_mesh();
        let mut sheet_changed = false;
        let mut sheet_reset = false;
        boundary_layer_row(
            ui,
            &mut s.interface_sheet,
            "Smoothed interface sheet",
            "cx_sheet_pres",
            "Interface sheet presentation",
            sheet_dirty,
            |ui| {
                if param_group_controls(ui, &mut ds.draw_interface_mesh, None) {
                    sheet_changed = true;
                }
                ui.separator();
            },
            || sheet_reset = true,
        );
        if sheet_reset {
            ds.reset_draw_interface_mesh();
        } else if sheet_changed {
            ds.schedule_interface_sheet_remesh(now, INTERFACE_MESH_REMESH_DEBOUNCE_S);
        }

        boundary_layer_row(
            ui,
            &mut s.contact_envelope,
            "Surface envelope",
            "cx_envelope_pres",
            "Surface envelope presentation",
            false,
            |_| {},
            || {},
        );

        boundary_layer_row(
            ui,
            &mut s.negative_space,
            "Negative space (sub-solvent voids)",
            "cx_void_pres",
            "Negative space presentation",
            false,
            |_| {},
            || {},
        );
        if s.negative_space.visible
            && let Some(iface) = ds.active_interface()
        {
            ui.colored_label(void_color, format!("Sub-solvent void volume: {:.1} Å³", iface.analysis_void_volume_a3));
        }

        let cav_dirty = !ds.is_default_draw_cavities();
        let mut cav_changed = false;
        let mut cav_reset = false;
        boundary_layer_row(
            ui,
            &mut s.cavities,
            "Probe cavities",
            "cx_cavities_pres",
            "Probe cavities presentation",
            cav_dirty,
            |ui| {
                if param_group_controls(ui, &mut ds.draw_cavities, None) {
                    cav_changed = true;
                }
                ui.separator();
            },
            || cav_reset = true,
        );
        if cav_reset {
            ds.reset_draw_cavities();
        } else if cav_changed {
            ds.schedule_cavity_remesh(now, INTERFACE_MESH_REMESH_DEBOUNCE_S);
        }
        if s.cavities.visible
            && let Some(iface) = ds.active_interface()
        {
            let cav = &iface.draw_geometry.cavities;
            ui.weak(format!(
                "Buried: {} ({:.1} Å³) · Channels: {} ({:.1} Å³)",
                cav.buried_count, cav.buried_volume_a3, cav.channel_count, cav.channel_volume_a3
            ));
        }

        ui.separator();

        ui.horizontal(|ui| {
            ui.checkbox(&mut s.interface_spheres_visible, RichText::new("Interface spheres").strong());
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                sphere_popovers(ui, "cx_iface_spheres", "Interface spheres", &mut s.interface_spheres);
            });
        });
        if s.interface_spheres_visible {
            slider(ui, "Alpha:", &mut s.interface_spheres_alpha, UNIT_RANGE);
        }
    });

    let explode_params = &state.view_params.explode;
    let mean_complex_disp_a =
        ds.mean_chain_explode_distance_a() * s.complex_explode.value * explode_params.complex_explode_scale;
    section(ui, "4. Explode separation", |ui| {
        ui.add_enabled_ui(ds.chains.len() > 1, |ui| {
            ui.label(RichText::new("Complex subunits:").strong());
            let label = format!("{:.1} Å", mean_complex_disp_a);
            tween_slider(ui, &mut s.complex_explode, label);
            tween_presets(ui, &mut s.complex_explode, &[("Closed", 0.0), ("Half", 0.5), ("Exploded", 1.0)]);
        });

        ui.add_space(4.0);
        ui.separator();
        ui.add_space(2.0);

        ui.add_enabled_ui(ds.active_interface().is_some(), |ui| {
            ui.label(RichText::new("Active interface (±n):").strong());
            let label = format!("{:.1} Å", s.explode_distance_a(explode_params));
            tween_slider(ui, &mut s.explode, label);
            tween_presets(ui, &mut s.explode, &[("Closed", 0.0), ("Half", 0.5), ("Exploded", 1.0)]);
        });
    });
}

/// Stateful monitoring for short term UI interactions in the 'Complex' workspace.
#[derive(Clone, Default)]
struct InterfaceListUiState {
    renaming: Option<(usize, String)>,
    focus_rename: bool,
    confirm_delete: Option<ConfirmDelete>,
    builder: Option<InterfaceDraft>,
}

/// A pending deletion of a single interface or all interfaces, awaiting user confirmation.
#[derive(Clone, Copy, PartialEq, Eq)]
enum ConfirmDelete {
    Single(usize),
    All,
}

fn interface_display_name(ds: &ViewerDataset, idx: usize) -> String {
    match ds.interfaces.get(idx) {
        Some(iface) if !iface.partition.name.is_empty() => iface.partition.name.clone(),
        _ => format!("Interface {}", idx + 1),
    }
}

/// A set of controls to create, select, edit, and remove interfaces for the active dataset.
fn interface_manager(
    ui: &mut Ui,
    ds: &mut ViewerDataset,
    sides: &InterfaceSidePalette,
    danger_color: Color32,
    actions: &mut Vec<Action>,
) {
    let state_id = egui::Id::new("complex_active_interface_ui");
    let mut ui_state = ui
        .ctx()
        .data_mut(|d| d.get_temp::<InterfaceListUiState>(state_id))
        .unwrap_or_default();

    if let Some((idx, _)) = &ui_state.renaming {
        if *idx >= ds.interfaces.len() {
            ui_state.renaming = None;
            ui_state.focus_rename = false;
        }
    }

    const BUTTONS: [&str; 5] = ["New", "Edit", "Rename", "Delete", "Delete all"];
    let btn_w = max_text_width(ui, &BUTTONS, false) + ui.spacing().button_padding.x * 2.0 + 4.0;
    let spacing = ui.spacing().item_spacing;
    let row_h = row_height(ui);
    let list_w = (ui.available_width() - btn_w - spacing.x).max(80.0);
    // The list spans the button stack exactly: its frame adds the margin and stroke on each side.
    let inner_margin = 4;
    let stack_h = BUTTONS.len() as f32 * row_h + (BUTTONS.len() - 1) as f32 * spacing.y;
    let frame_extra = 2.0 * (inner_margin as f32 + ui.style().visuals.widgets.noninteractive.bg_stroke.width);
    let list_h = (stack_h - frame_extra).max(row_h);

    let mut active_idx = ds.active_interface.filter(|&i| i < ds.interfaces.len());

    ui.horizontal(|ui| {
        // The scrollable list of interfaces
        egui::Frame::group(ui.style())
            .inner_margin(egui::Margin::same(inner_margin))
            .show(ui, |ui| {
                ui.set_width((list_w - (inner_margin as f32) * 2.0 - 2.0).max(40.0));
                ScrollArea::vertical()
                    .id_salt("complex_active_interface_scroll")
                    // Without the minimum, a scroll area in a horizontal row stops at 64 px.
                    .min_scrolled_height(list_h)
                    .max_height(list_h)
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        ui.with_layout(egui::Layout::top_down_justified(egui::Align::LEFT), |ui| {
                            if ui
                                .selectable_label(ds.active_interface.is_none(), "(No active interface)")
                                .clicked()
                            {
                                ds.active_interface = None;
                                active_idx = None;
                                ui_state.renaming = None;
                            }

                            let mut clear_rename = false;
                            let mut commit_rename: Option<(usize, String)> = None;
                            let mut start_rename: Option<usize> = None;

                            for idx in 0..ds.interfaces.len() {
                                let is_renaming = ui_state.renaming.as_ref().is_some_and(|(r, _)| *r == idx);
                                if is_renaming {
                                    if let Some((_, buf)) = &mut ui_state.renaming {
                                        let resp = ui.add(
                                            egui::TextEdit::singleline(buf).desired_width(f32::INFINITY),
                                        );
                                        let requested_focus = std::mem::take(&mut ui_state.focus_rename);
                                        if requested_focus {
                                            resp.request_focus();
                                        }
                                        if ui.input(|i| i.key_pressed(egui::Key::Escape)) {
                                            clear_rename = true;
                                        } else if !requested_focus && resp.lost_focus() {
                                            let trimmed = buf.trim().to_owned();
                                            if !trimmed.is_empty() {
                                                commit_rename = Some((idx, trimmed));
                                            }
                                            clear_rename = true;
                                        }
                                    }
                                    continue;
                                }

                                let label = interface_display_name(ds, idx);
                                let resp = ui.selectable_label(ds.active_interface == Some(idx), label);
                                if resp.clicked() {
                                    ds.active_interface = Some(idx);
                                    active_idx = Some(idx);
                                    ui_state.renaming = None;
                                }
                                if resp.double_clicked() {
                                    ds.active_interface = Some(idx);
                                    active_idx = Some(idx);
                                    start_rename = Some(idx);
                                }
                            }

                            if let Some((idx, new_name)) = commit_rename {
                                ds.interfaces[idx].partition.name = new_name;
                            }
                            if clear_rename {
                                ui_state.renaming = None;
                            }
                            if let Some(idx) = start_rename {
                                ui_state.renaming = Some((idx, interface_display_name(ds, idx)));
                                ui_state.focus_rename = true;
                            }
                        });
                    });
            });

        // Action buttons to the right of the interface selector.
        ui.vertical(|ui| {
            let btn_size = egui::vec2(btn_w, row_h);
            let new_btn = ui.add(egui::Button::new("New").min_size(btn_size));
            builder_popover(ui, &new_btn, ds, InterfaceTarget::New, &mut ui_state.builder, sides, actions);
            let edit_btn = ui.add_enabled(active_idx.is_some(), egui::Button::new("Edit").min_size(btn_size));
            if let Some(idx) = active_idx {
                builder_popover(ui, &edit_btn, ds, InterfaceTarget::Edit(idx), &mut ui_state.builder, sides, actions);
            }
            if ui
                .add_enabled(active_idx.is_some(), egui::Button::new("Rename").min_size(btn_size))
                .clicked()
            {
                if let Some(idx) = active_idx {
                    ui_state.renaming = Some((idx, interface_display_name(ds, idx)));
                    ui_state.focus_rename = true;
                }
            }
            if ui
                .add_enabled(active_idx.is_some(), egui::Button::new("Delete").min_size(btn_size))
                .clicked()
            {
                if let Some(idx) = active_idx {
                    ui_state.confirm_delete = Some(ConfirmDelete::Single(idx));
                }
            }
            if ui
                .add_enabled(!ds.interfaces.is_empty(), egui::Button::new("Delete all").min_size(btn_size))
                .clicked()
            {
                ui_state.confirm_delete = Some(ConfirmDelete::All);
            }
        });
    });

    if ui_state.focus_rename {
        ui.ctx().request_repaint();
    }

    confirm_delete_dialog(ui.ctx(), ds, &mut ui_state, danger_color);
    ui.ctx().data_mut(|d| d.insert_temp(state_id, ui_state));
}

/// A pop-up confirming destructive deletion of an interface (or all interfaces) with a cancel button.
fn confirm_delete_dialog(
    ctx: &egui::Context,
    ds: &mut ViewerDataset,
    ui_state: &mut InterfaceListUiState,
    danger_color: Color32,
) {
    let Some(pending) = ui_state.confirm_delete else {
        return;
    };
    let message = match pending {
        ConfirmDelete::Single(idx) if idx < ds.interfaces.len() => {
            format!("Delete interface \"{}\"? This cannot be undone.", interface_display_name(ds, idx))
        }
        ConfirmDelete::All if !ds.interfaces.is_empty() => {
            format!("Delete all {} interfaces? This cannot be undone.", ds.interfaces.len())
        }
        _ => {
            ui_state.confirm_delete = None;
            return;
        }
    };

    if ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
        ui_state.confirm_delete = None;
        return;
    }

    egui::Window::new("Confirm deletion")
        .collapsible(false)
        .resizable(false)
        .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
        .show(ctx, |ui| {
            ui.label(message);
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                if ui.button("Cancel").clicked() {
                    ui_state.confirm_delete = None;
                }
                let delete_label = match pending {
                    ConfirmDelete::Single(_) => "Delete",
                    ConfirmDelete::All => "Delete all",
                };
                if ui
                    .add(
                        egui::Button::new(RichText::new(delete_label).strong().color(Color32::WHITE))
                            .fill(danger_color),
                    )
                    .clicked()
                {
                    match pending {
                        ConfirmDelete::Single(idx) => ds.remove_interface(idx),
                        ConfirmDelete::All => ds.remove_all_interfaces(),
                    }
                    ui_state.confirm_delete = None;
                    ui_state.renaming = None;
                }
            });
        });
}

#[allow(clippy::too_many_arguments)]
fn boundary_layer_row(
    ui: &mut Ui,
    layer: &mut BoundaryLayerStyle,
    label: &str,
    id_salt: &str,
    popover_title: &str,
    extra_dirty: bool,
    extra_ui: impl FnOnce(&mut Ui),
    on_reset: impl FnOnce(),
) {
    ui.horizontal(|ui| {
        ui.checkbox(&mut layer.visible, RichText::new(label).strong());
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if layer.visible
                && presentation_popover(
                    ui,
                    id_salt,
                    popover_title,
                    &mut layer.presentation,
                    &layer.baseline,
                    PresentationCaps {
                        shading: true,
                        culling: true,
                        border: true,
                        wireframe: true,
                        fill_alpha: true,
                    },
                    extra_dirty,
                    |ui, _| extra_ui(ui),
                )
            {
                on_reset();
            }
        });
    });
    if layer.visible {
        slider(ui, "Alpha:", &mut layer.alpha, UNIT_RANGE);
    }
}
