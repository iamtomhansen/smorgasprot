//! Floating layer-customization popovers (`named_popover`, `button_popover`, `presentation_popover`,
//! `sphere_popovers`) with click-outside and Escape dismissal.

use super::{choice_combo, color_channel_control, scalar_channel_control};
use crate::state::{
    AtomSizeMode, ColorLens, NodeStrokeColorLens, PresentationCaps, PresentationStyle, SphereRepStyle,
};
use egui::{RichText, Slider, Ui, vec2};

/// Minimum width of a layer customization popover so dropdown labels fit cleanly.
const POPOVER_MIN_WIDTH: f32 = 290.0;

/// Gap (px) kept between a popover and the window's bottom edge.
const POPOVER_SCREEN_MARGIN: f32 = 12.0;
/// Shortest a popover gets before it is pushed up instead (px).
const POPOVER_MIN_HEIGHT: f32 = 200.0;
/// Only one popover is open at a time; this holds its id.
const ACTIVE_POPOVER_KEY: &str = "active_customize_popover";

/// Toggle button opening a floating popover with click-outside and Escape dismissal.
pub fn named_popover(
    ui: &mut Ui,
    id_salt: &str,
    base_label: &str,
    modified: bool,
    add_contents: impl FnOnce(&mut Ui),
) {
    let label = if modified {
        format!("{base_label}*")
    } else {
        base_label.to_string()
    };
    let resp = ui.button(label);
    button_popover(ui, id_salt, &resp, add_contents);
}

/// Floating popover toggled by an already-drawn `button`; returns `true` on the frame it opens.
pub fn button_popover(ui: &mut Ui, id_salt: &str, button: &egui::Response, add_contents: impl FnOnce(&mut Ui)) -> bool {
    let state_key = egui::Id::new(ACTIVE_POPOVER_KEY);
    let this_id = ui.make_persistent_id(id_salt);
    let toggled_this_frame = button.clicked();
    let mut opened = false;
    if toggled_this_frame {
        ui.ctx().data_mut(|d| {
            let cur = d.get_temp::<Option<egui::Id>>(state_key).flatten();
            let next = if cur == Some(this_id) { None } else { Some(this_id) };
            opened = next.is_some();
            d.insert_temp(state_key, next);
        });
    }

    let is_open = ui.ctx().data(|d| d.get_temp::<Option<egui::Id>>(state_key)).flatten() == Some(this_id);
    if is_open {
        // Snapshot nested popup state before drawing so ComboBox selection doesn't close the outer popover.
        let nested_popup_was_open = ui.ctx().memory(|m| m.any_popup_open());
        let pos = button.rect.left_bottom() + vec2(0.0, 4.0);
        // Grow down to the window's margin, and scroll only once the content (as measured on an
        // earlier frame) would run past it.
        let screen = ui.ctx().screen_rect();
        let frame = egui::Frame::popup(ui.style());
        let room = (screen.bottom() - pos.y - POPOVER_SCREEN_MARGIN - frame.total_margin().sum().y)
            .max(POPOVER_MIN_HEIGHT);
        let height_key = this_id.with("content_height");
        if opened {
            ui.ctx().data_mut(|d| d.remove::<f32>(height_key));
        }
        let last_height: Option<f32> = ui.ctx().data(|d| d.get_temp(height_key));
        let overflows = last_height.is_some_and(|h| h > room);
        let area_resp = egui::Area::new(this_id)
            .order(egui::Order::Foreground)
            .fixed_pos(pos)
            .constrain_to(screen)
            .show(ui.ctx(), |ui| {
                // The first frame only measures, so the popover appears at its final size.
                if last_height.is_none() {
                    ui.set_invisible();
                }
                frame.show(ui, |ui| {
                    let contents = |ui: &mut Ui| {
                        ui.set_min_width(POPOVER_MIN_WIDTH);
                        add_contents(ui);
                        let height = ui.min_rect().height();
                        if last_height != Some(height) {
                            ui.ctx().data_mut(|d| d.insert_temp(height_key, height));
                            ui.ctx().request_repaint();
                        }
                    };
                    if overflows {
                        egui::ScrollArea::vertical().id_salt(this_id).max_height(room).show(ui, contents);
                    } else {
                        contents(ui);
                    }
                });
            });

        if !toggled_this_frame && !nested_popup_was_open {
            let pressed_outside = ui.input(|i| {
                i.pointer.any_pressed()
                    && i.pointer
                        .interact_pos()
                        .is_some_and(|p| !area_resp.response.rect.contains(p) && !button.rect.contains(p))
            });
            let escaped = ui.input(|i| i.key_pressed(egui::Key::Escape));
            if pressed_outside || escaped {
                close_popover(ui.ctx());
            }
        }
    }
    opened
}

/// Closes whichever popover is currently open.
pub fn close_popover(ctx: &egui::Context) {
    ctx.data_mut(|d| d.insert_temp::<Option<egui::Id>>(egui::Id::new(ACTIVE_POPOVER_KEY), None));
}

/// Title row inside a layer customization popover with a layer-wide reset button and optional close button.
pub fn popover_header(ui: &mut Ui, show_close: bool, title: &str, modified: bool, on_reset: impl FnOnce()) {
    ui.horizontal(|ui| {
        ui.label(RichText::new(title).strong());
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if show_close && ui.small_button("×").on_hover_text("Close").clicked() {
                close_popover(ui.ctx());
            }
            if modified && ui.small_button("Reset Layer").clicked() {
                on_reset();
            }
        });
    });
    ui.separator();
}

/// Shared `Presentation` popover for any representation's quality/geometry, shading, culling, border, wireframe, and alphas.
/// Returns `true` when "Reset Layer" was clicked so callers can reset any sibling state cleanly.
#[allow(clippy::too_many_arguments)]
pub fn presentation_popover<Q: PartialEq + Copy + 'static>(
    ui: &mut Ui,
    id_salt: &str,
    title: &str,
    pres: &mut PresentationStyle<Q>,
    baseline: &PresentationStyle<Q>,
    caps: PresentationCaps,
    extra_modified: bool,
    extra_geometry: impl FnOnce(&mut Ui, &mut PresentationStyle<Q>),
) -> bool {
    let mut reset_clicked = false;
    let modified = !pres.is_default_vs(baseline) || extra_modified;
    named_popover(ui, id_salt, "Presentation", modified, |ui| {
        popover_header(ui, false, title, modified, || {
            *pres = baseline.clone();
            reset_clicked = true;
        });
        extra_geometry(ui, pres);
        if caps.shading {
            ui.label("Shading:");
            choice_combo(ui, &format!("{id_salt}_shading"), &mut pres.shading);
        }
        if caps.culling {
            ui.label("Face culling:");
            choice_combo(ui, &format!("{id_salt}_culling"), &mut pres.culling);
        }
        if caps.fill_alpha {
            ui.horizontal(|ui| {
                ui.label("Fill alpha:");
                ui.add(Slider::new(&mut pres.alphas.fill, 0.0..=1.0).step_by(0.05));
            });
        }
        if caps.border {
            ui.separator();
            ui.horizontal(|ui| {
                ui.checkbox(&mut pres.border.enabled, RichText::new("Display border").strong());
                if pres.border.enabled {
                    ui.color_edit_button_srgba(&mut pres.border.color);
                }
            });
            if pres.border.enabled {
                ui.horizontal(|ui| {
                    ui.add(Slider::new(&mut pres.border.width_a, 0.02..=1.0).step_by(0.01).text("Å"));
                });
                ui.horizontal(|ui| {
                    ui.label("Border alpha:");
                    ui.add(Slider::new(&mut pres.alphas.border, 0.0..=1.0).step_by(0.05));
                });
            }
        }
        if caps.wireframe {
            ui.separator();
            ui.horizontal(|ui| {
                ui.checkbox(&mut pres.wireframe.enabled, RichText::new("Wireframe").strong());
                if pres.wireframe.enabled {
                    ui.add(Slider::new(&mut pres.wireframe.width_px, 0.5..=3.0).step_by(0.25).text("px"));
                }
            });
            if pres.wireframe.enabled {
                ui.horizontal(|ui| {
                    ui.label("Wireframe alpha:");
                    ui.add(Slider::new(&mut pres.alphas.wireframe, 0.0..=1.0).step_by(0.05));
                });
            }
        }
    });
    reset_clicked
}

/// Renders dedicated `Channels` and `Presentation` popovers for a [`SphereRepStyle`].
pub fn sphere_popovers(ui: &mut Ui, id_prefix: &str, title: &str, rep: &mut SphereRepStyle) {
    let baseline = SphereRepStyle::default_presentation();
    let pres_id = format!("{id_prefix}_pres");
    let chan_id = format!("{id_prefix}_chan");
    let is_mesh = rep.presentation.quality.geodesic_preset().is_some();
    presentation_popover(
        ui,
        &pres_id,
        &format!("{title} presentation"),
        &mut rep.presentation,
        &baseline,
        PresentationCaps {
            shading: false,
            culling: true,
            border: false,
            wireframe: is_mesh,
            fill_alpha: true,
        },
        false,
        |ui, pres| {
            ui.label(RichText::new("Quality / Geometry").strong());
            choice_combo(ui, &format!("{id_prefix}_quality"), &mut pres.quality);
            if pres.quality.geodesic_preset().is_some() {
                ui.label("Shading:");
                choice_combo(ui, &format!("{id_prefix}_shading"), &mut pres.shading);
                ui.separator();
                ui.horizontal(|ui| {
                    ui.checkbox(&mut pres.border.enabled, RichText::new("Display border").strong());
                    if pres.border.enabled {
                        ui.color_edit_button_srgba(&mut pres.border.color);
                    }
                });
                if pres.border.enabled {
                    ui.add(Slider::new(&mut pres.border.width_a, 0.02..=1.0).step_by(0.01).text("Å"));
                    ui.horizontal(|ui| {
                        ui.label("Border alpha:");
                        ui.add(Slider::new(&mut pres.alphas.border, 0.0..=1.0).step_by(0.05));
                    });
                }
            } else {
                ui.horizontal(|ui| {
                    ui.label("Border alpha:");
                    ui.add(Slider::new(&mut pres.alphas.border, 0.0..=1.0).step_by(0.05));
                });
            }
        },
    );
    named_popover(ui, &chan_id, "Channels", !rep.is_default_channels(), |ui| {
        popover_header(ui, false, &format!("{title} channels"), !rep.is_default_channels(), || {
            rep.reset_channels();
        });
        color_channel_control(ui, &format!("{id_prefix}_fill"), "Fill color", &mut rep.fill, ColorLens::Fixed);
        scalar_channel_control(
            ui,
            &format!("{id_prefix}_radius"),
            "Radius scale",
            &mut rep.radius,
            AtomSizeMode::Fixed,
            0.3..=2.5,
            "× vdW scale",
        );
        if rep.presentation.quality.geodesic_preset().is_none() {
            color_channel_control(
                ui,
                &format!("{id_prefix}_stroke_col"),
                "Border color",
                &mut rep.stroke_color,
                NodeStrokeColorLens::Fixed,
            );
            scalar_channel_control(
                ui,
                &format!("{id_prefix}_stroke_w"),
                "Border width",
                &mut rep.stroke_width,
                AtomSizeMode::Fixed,
                0.0..=5.0,
                "px",
            );
        }
    });
}
