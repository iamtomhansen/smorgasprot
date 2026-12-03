//! Small reusable widgets shared by the side panels.
//! Keeps section styling, sliders, and combo boxes consistent across tabs.
//!
//! Submodules:
//! - [`popovers`] — floating layer-customization popovers (`named_popover`, `presentation_popover`, `sphere_popovers`)
//! - [`param_editor`] — generic [`smorgasprot_core::params::ParamGroup`] editor (`param_group_controls`)

mod param_editor;
mod popovers;

pub use param_editor::param_group_controls;
pub use popovers::{
    button_popover, close_popover, named_popover, popover_header, presentation_popover,
    sphere_popovers,
};

use crate::state::{Choice, Tween};
use crate::style::ChromePalette;
use egui::{Color32, ComboBox, RichText, Slider, Ui, vec2};

/// Range for normalized `[0, 1]` sliders (opacity, flattening, book opening, explode).
pub const UNIT_RANGE: std::ops::RangeInclusive<f32> = 0.0..=1.0;
/// Slider range for atom radius / ribbon width scale multipliers.
pub const RADIUS_RANGE: std::ops::RangeInclusive<f32> = 0.0..=3.0;
/// Slider range for stroke and contact edge widths (px).
pub const EDGE_WIDTH_RANGE: std::ops::RangeInclusive<f32> = 0.0..=6.0;

/// A titled, grouped block of controls followed by a small gap.
pub fn section(ui: &mut Ui, title: &str, add_contents: impl FnOnce(&mut Ui)) {
    ui.group(|ui| {
        ui.set_min_width(ui.available_width());
        ui.label(RichText::new(title).strong().color(ChromePalette::default().accent));
        add_contents(ui);
    });
    ui.add_space(6.0);
}

/// Labelled scalar slider driving a [`Tween`].
pub fn slider(
    ui: &mut Ui,
    label: impl Into<egui::WidgetText>,
    tween: &mut Tween,
    range: std::ops::RangeInclusive<f32>,
) {
    ui.horizontal(|ui| {
        ui.label(label);
        bare_slider(ui, tween, range);
    });
}

/// Scalar slider driving a [`Tween`] without an inline label (for grid layouts).
pub fn bare_slider(ui: &mut Ui, tween: &mut Tween, range: std::ops::RangeInclusive<f32>) {
    tween_slider_widget(ui, tween, range, None);
}

/// `[0, 1]` slider driving a [`Tween`]; dragging jumps immediately, cancelling any preset animation.
pub fn tween_slider(ui: &mut Ui, tween: &mut Tween, text: impl Into<egui::WidgetText>) {
    tween_slider_widget(ui, tween, UNIT_RANGE, Some(text.into()));
}

fn tween_slider_widget(
    ui: &mut Ui,
    tween: &mut Tween,
    range: std::ops::RangeInclusive<f32>,
    text: Option<egui::WidgetText>,
) {
    let mut value = tween.value;
    // Format displayed decimals without modifying/rounding the underlying value.
    let mut widget = Slider::new(&mut value, range).custom_formatter(|v, _| format!("{v:.2}"));
    if let Some(t) = text {
        widget = widget.text(t);
    }
    let resp = ui.add(widget);
    // Only cancel an in-flight Tween on direct human interaction (never on formatting/programmatic updates).
    if resp.changed() && (resp.dragged() || resp.clicked() || resp.has_focus() || resp.lost_focus()) {
        tween.snap_to(value);
    }
}

/// Row of preset buttons that animate a [`Tween`]; returns the clicked target, if any.
pub fn tween_presets(ui: &mut Ui, tween: &mut Tween, presets: &[(&str, f32)]) -> Option<f32> {
    let mut clicked = None;
    ui.horizontal_wrapped(|ui| {
        for &(label, target) in presets {
            if ui.button(label).clicked() {
                tween.animate_to(target);
                clicked = Some(target);
            }
        }
    });
    clicked
}

/// Combo box over every option of a [`Choice`] enum.
pub fn choice_combo<T: Choice>(ui: &mut Ui, id_salt: &str, value: &mut T) {
    ComboBox::from_id_salt(id_salt)
        .selected_text(value.label())
        .width(ui.available_width())
        .truncate()
        .show_ui(ui, |ui| {
            for &option in T::ALL {
                ui.selectable_value(value, option, option.label());
            }
        });
}

/// Combo box over a [`Choice`] enum that trims parentheticals on the closed button while showing full labels in the menu.
pub fn choice_combo_short<T: Choice>(ui: &mut Ui, id_salt: &str, value: &mut T) {
    ComboBox::from_id_salt(id_salt)
        .selected_text(truncate_paren(value.label()))
        .width(ui.available_width())
        .truncate()
        .show_ui(ui, |ui| {
            for &option in T::ALL {
                ui.selectable_value(value, option, option.label());
            }
        });
}

/// Visual-channel combo box that inserts a visual divider after `Fixed` and `Off` (index 1).
pub fn channel_combo<T: Choice>(ui: &mut Ui, id_salt: &str, value: &mut T) {
    ComboBox::from_id_salt(id_salt)
        .selected_text(value.label())
        .width(ui.available_width())
        .truncate()
        .show_ui(ui, |ui| {
            for (idx, &option) in T::ALL.iter().enumerate() {
                ui.selectable_value(value, option, option.label());
                if idx == 1 && T::ALL.len() > 2 {
                    ui.separator();
                }
            }
        });
}

/// Color channel dropdown (`Fixed`, `Off`, divider, data lenses) + inline reset button + color picker when `Fixed`.
pub fn color_channel_control<T: Choice>(
    ui: &mut Ui,
    id_salt: &str,
    label: &str,
    ch: &mut crate::state::VisualChannel<T, Color32>,
    fixed_variant: T,
) {
    ui.horizontal(|ui| {
        ui.label(RichText::new(format!("{label}:")).strong());
        if !ch.is_default() && ui.small_button("Reset").on_hover_text("Reset channel to default").clicked() {
            ch.reset();
        }
    });
    channel_combo(ui, id_salt, &mut ch.lens);
    if ch.lens == fixed_variant {
        ui.horizontal(|ui| {
            ui.label("Fixed Color:");
            ui.color_edit_button_srgba(&mut ch.fixed);
        });
    }
    ui.add_space(4.0);
}

/// Scalar channel dropdown (`Fixed`, `Off`, divider, data lenses) + inline reset button + numeric slider when `Fixed`.
pub fn scalar_channel_control<T: Choice>(
    ui: &mut Ui,
    id_salt: &str,
    label: &str,
    ch: &mut crate::state::VisualChannel<T, f32>,
    fixed_variant: T,
    range: std::ops::RangeInclusive<f32>,
    unit: &str,
) {
    ui.horizontal(|ui| {
        ui.label(RichText::new(format!("{label}:")).strong());
        if !ch.is_default() && ui.small_button("Reset").on_hover_text("Reset channel to default").clicked() {
            ch.reset();
        }
    });
    channel_combo(ui, id_salt, &mut ch.lens);
    if ch.lens == fixed_variant {
        ui.add(Slider::new(&mut ch.fixed, range).step_by(0.05).text(unit));
    }
    ui.add_space(4.0);
}

/// Color swatch followed by a label (legends).
pub fn legend_swatch(ui: &mut Ui, color: Color32, label: &str) {
    ui.horizontal(|ui| {
        let (rect, _) = ui.allocate_exact_size(vec2(12.0, 12.0), egui::Sense::hover());
        ui.painter().rect_filled(rect, 2.0, color);
        ui.label(label);
    });
}

/// Trims a label to return only the text before the first opening parenthesis.
pub fn truncate_paren(s: &str) -> &str {
    s.split_once('(').map(|(before, _)| before.trim_end()).unwrap_or(s)
}

/// Computes the maximum rendered pixel width among `texts` in the current body font.
pub fn max_text_width(ui: &Ui, texts: &[&str], strong: bool) -> f32 {
    texts
        .iter()
        .map(|&s| {
            let mut text = RichText::new(s);
            if strong {
                text = text.strong();
            }
            egui::WidgetText::from(text)
                .into_galley(ui, Some(egui::TextWrapMode::Extend), f32::INFINITY, egui::TextStyle::Body)
                .size()
                .x
        })
        .fold(0.0_f32, f32::max)
}

/// Standard single-line widget row height scaled by the active body font and interact spacing.
pub fn row_height(ui: &Ui) -> f32 {
    ui.text_style_height(&egui::TextStyle::Body)
        .max(ui.spacing().interact_size.y)
}

/// A workspace tab: rounded top corners and a flat bottom, filled with the selection color when
/// selected. Styled like the side panels' edge tabs.
pub struct Tab<'a> {
    label: &'a str,
    selected: bool,
}

impl<'a> Tab<'a> {
    pub fn new(label: &'a str, selected: bool) -> Self {
        Self { label, selected }
    }
}

impl egui::Widget for Tab<'_> {
    fn ui(self, ui: &mut Ui) -> egui::Response {
        let padding = ui.spacing().button_padding + vec2(6.0, 2.0);
        let galley = egui::WidgetText::from(self.label).into_galley(
            ui,
            Some(egui::TextWrapMode::Extend),
            f32::INFINITY,
            egui::TextStyle::Button,
        );
        let (rect, response) = ui.allocate_exact_size(galley.size() + 2.0 * padding, egui::Sense::click());
        response.widget_info(|| {
            egui::WidgetInfo::selected(egui::WidgetType::SelectableLabel, ui.is_enabled(), self.selected, self.label)
        });
        if ui.is_rect_visible(rect) {
            let visuals = ui.style().interact_selectable(&response, self.selected);
            let r = visuals.corner_radius.nw.max(4);
            let corners = egui::CornerRadius { nw: r, ne: r, sw: 0, se: 0 };
            let fill = if self.selected { visuals.bg_fill } else { visuals.weak_bg_fill };
            ui.painter().rect(rect, corners, fill, visuals.bg_stroke, egui::StrokeKind::Inside);
            ui.painter().galley(rect.min + padding, galley, visuals.text_color());
        }
        response
    }
}
