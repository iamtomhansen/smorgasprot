//! Generic [`ParamGroup`] UI editor rendered via [`ParamVisitor`].

use egui::{ComboBox, Slider, Ui};
use smorgasprot_core::params::{ChoiceOption, ParamDefault, ParamGroup, ParamMeta, ParamVisitor};

/// Renders every field of a [`ParamGroup`] as labelled controls with tooltips and per-field reset buttons.
/// When `baseline` is `Some`, fields compare and reset against it instead of `ParamMeta::default`.
/// Returns `true` if any value changed this frame.
pub fn param_group_controls(
    ui: &mut Ui,
    group: &mut dyn ParamGroup,
    baseline: Option<&mut dyn ParamGroup>,
) -> bool {
    let collector = baseline.map(|b| {
        let mut c = DefaultCollector(Vec::new());
        b.visit(&mut c);
        c.0
    });
    let mut visitor = PopoverParamEditor {
        ui,
        defaults: collector.as_deref(),
        cursor: 0,
        changed: false,
    };
    group.visit(&mut visitor);
    visitor.changed
}

/// A field's value to compare and reset against: a compiled default, or a baseline group's
/// current value (owned, since a baseline's text is not `'static`).
#[derive(Clone)]
enum Baseline {
    Value(ParamDefault),
    Text(String),
}

impl Baseline {
    fn text(&self) -> Option<&str> {
        match self {
            Self::Value(ParamDefault::Text(t)) => Some(t),
            Self::Text(t) => Some(t),
            Self::Value(_) => None,
        }
    }
}

struct DefaultCollector(Vec<Baseline>);

impl ParamVisitor for DefaultCollector {
    fn visit_f32(&mut self, _meta: &ParamMeta, value: &mut f32) {
        self.0.push(Baseline::Value(ParamDefault::F32(*value)));
    }

    fn visit_usize(&mut self, _meta: &ParamMeta, value: &mut usize) {
        self.0.push(Baseline::Value(ParamDefault::Usize(*value)));
    }

    fn visit_bool(&mut self, _meta: &ParamMeta, value: &mut bool) {
        self.0.push(Baseline::Value(ParamDefault::Bool(*value)));
    }

    fn visit_choice(&mut self, _meta: &ParamMeta, _options: &'static [ChoiceOption], selected: &mut usize) {
        self.0.push(Baseline::Value(ParamDefault::Choice(*selected)));
    }

    fn visit_string(&mut self, _meta: &ParamMeta, value: &mut String) {
        self.0.push(Baseline::Text(value.clone()));
    }

    fn visit_path(&mut self, _meta: &ParamMeta, value: &mut std::path::PathBuf) {
        self.0.push(Baseline::Text(value.to_string_lossy().into_owned()));
    }
}

struct PopoverParamEditor<'a> {
    ui: &'a mut Ui,
    defaults: Option<&'a [Baseline]>,
    cursor: usize,
    changed: bool,
}

impl PopoverParamEditor<'_> {
    fn next_baseline(&mut self, meta: &ParamMeta) -> Baseline {
        let b = self
            .defaults
            .and_then(|list| list.get(self.cursor).cloned())
            .unwrap_or(Baseline::Value(meta.default));
        self.cursor += 1;
        b
    }

    /// The baseline as a scalar default; text fields use [`Self::next_baseline`] directly.
    fn next_default(&mut self, meta: &ParamMeta) -> ParamDefault {
        match self.next_baseline(meta) {
            Baseline::Value(d) => d,
            Baseline::Text(_) => meta.default,
        }
    }

    /// A text setting; with `pick_folder`, a Browse… button (desktop only) beside it fills it in.
    fn text_field(&mut self, meta: &ParamMeta, current: &str, hint: &str, pick_folder: bool) -> Option<String> {
        let baseline = self.next_baseline(meta);
        let target = baseline.text().unwrap_or("").to_owned();
        let mut edited = None;
        if self.field_header(meta, current == target) {
            edited = Some(target);
        }
        let mut text = edited.clone().unwrap_or_else(|| current.to_owned());
        // Only the desktop build has a folder picker to fill this.
        #[cfg_attr(target_arch = "wasm32", allow(unused_mut))]
        let mut browsed = None;
        let resp = self
            .ui
            .horizontal(|ui| {
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    #[cfg(not(target_arch = "wasm32"))]
                    if pick_folder && ui.button("Browse…").on_hover_text("Choose a folder").clicked() {
                        let start = std::path::Path::new(&text);
                        let dialog = rfd::FileDialog::new();
                        let dialog = if start.is_dir() { dialog.set_directory(start) } else { dialog };
                        browsed = dialog.pick_folder().map(|dir| dir.to_string_lossy().into_owned());
                    }
                    #[cfg(target_arch = "wasm32")]
                    let _ = pick_folder;
                    ui.add(egui::TextEdit::singleline(&mut text).hint_text(hint).desired_width(ui.available_width()))
                })
                .inner
            })
            .inner;
        if resp.changed() {
            edited = Some(text);
        }
        if browsed.is_some() {
            edited = browsed;
        }
        if edited.is_some() {
            self.changed = true;
        }
        self.ui.add_space(2.0);
        edited
    }

    fn field_header(&mut self, meta: &ParamMeta, is_default: bool) -> bool {
        let mut reset_clicked = false;
        self.ui.horizontal(|ui| {
            let lbl = ui.label(format!("{}:", meta.name));
            let desc = meta.description.trim();
            if !desc.is_empty() {
                lbl.on_hover_text(desc);
            }
            if !is_default
                && ui
                    .small_button("Reset")
                    .on_hover_text("Reset parameter to default")
                    .clicked()
            {
                reset_clicked = true;
            }
        });
        reset_clicked
    }

    fn finish_field(&mut self, resp: egui::Response) {
        if resp.changed() {
            self.changed = true;
        }
        self.ui.add_space(2.0);
    }
}

impl ParamVisitor for PopoverParamEditor<'_> {
    fn visit_f32(&mut self, meta: &ParamMeta, value: &mut f32) {
        let default = self.next_default(meta);
        let is_default = matches!(default, ParamDefault::F32(d) if *value == d);
        if self.field_header(meta, is_default) {
            if let ParamDefault::F32(d) = default {
                *value = d;
                self.changed = true;
            }
        }
        let resp = match (meta.min, meta.max) {
            (Some(lo), Some(hi)) => {
                let mut w = Slider::new(value, lo as f32..=hi as f32)
                    .custom_formatter(|v, _| format!("{v:.2}"));
                if !meta.unit.is_empty() {
                    w = w.text(meta.unit);
                }
                self.ui.add(w)
            }
            _ => self.ui.add(egui::DragValue::new(value).speed(0.01)),
        };
        self.finish_field(resp);
    }

    fn visit_usize(&mut self, meta: &ParamMeta, value: &mut usize) {
        let default = self.next_default(meta);
        let is_default = matches!(default, ParamDefault::Usize(d) if *value == d);
        if self.field_header(meta, is_default) {
            if let ParamDefault::Usize(d) = default {
                *value = d;
                self.changed = true;
            }
        }
        let resp = match (meta.min, meta.max) {
            (Some(lo), Some(hi)) => {
                let mut w = Slider::new(value, (lo as usize)..=(hi as usize));
                if !meta.unit.is_empty() {
                    w = w.text(meta.unit);
                }
                self.ui.add(w)
            }
            _ => self.ui.add(egui::DragValue::new(value)),
        };
        self.finish_field(resp);
    }

    fn visit_bool(&mut self, meta: &ParamMeta, value: &mut bool) {
        let default = self.next_default(meta);
        let is_default = matches!(default, ParamDefault::Bool(d) if *value == d);
        if self.field_header(meta, is_default) {
            if let ParamDefault::Bool(d) = default {
                *value = d;
                self.changed = true;
            }
        }
        let resp = self.ui.checkbox(value, "");
        self.finish_field(resp);
    }

    fn visit_choice(&mut self, meta: &ParamMeta, options: &'static [ChoiceOption], selected: &mut usize) {
        let default = self.next_default(meta);
        let is_default = matches!(default, ParamDefault::Choice(d) if *selected == d);
        if self.field_header(meta, is_default) {
            if let ParamDefault::Choice(d) = default {
                *selected = d;
                self.changed = true;
            }
        }
        let current_name = options.get(*selected).map(|o| o.name).unwrap_or("Unknown");
        let mut inner_changed = false;
        let resp = ComboBox::from_id_salt(meta.key)
            .selected_text(current_name)
            .show_ui(self.ui, |ui| {
                for (idx, opt) in options.iter().enumerate() {
                    let r = ui.selectable_value(selected, idx, opt.name);
                    if !opt.description.is_empty() {
                        r.clone().on_hover_text(opt.description);
                    }
                    if r.changed() {
                        inner_changed = true;
                    }
                }
            });
        if inner_changed {
            self.changed = true;
        }
        self.finish_field(resp.response);
    }

    fn visit_string(&mut self, meta: &ParamMeta, value: &mut String) {
        if let Some(text) = self.text_field(meta, &value.clone(), "", false) {
            *value = text;
        }
    }

    fn visit_path(&mut self, meta: &ParamMeta, value: &mut std::path::PathBuf) {
        let current = value.to_string_lossy().into_owned();
        // Every path setting so far is a folder.
        if let Some(text) = self.text_field(meta, &current, "not set", true) {
            *value = text.into();
        }
    }
}
