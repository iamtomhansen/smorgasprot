//! Floating app-wide Preferences window: Rendering backend, View defaults, Analysis defaults, and config actions.

use crate::ui::kit::widgets;
use crate::action::{Action, ConfigAction};
use crate::config::AppConfig;
use crate::state::{RenderBackend, RenderingSettings, TransparencyMode, UiState};
use egui::{CollapsingHeader, ComboBox, Context, RichText, ScrollArea, Ui, Window};
use crate::state::view_params;
use smorgasprot_core::params::ParamGroup;
use std::path::Path;

const MSAA_CHOICES: &[u16] = &[1, 2, 4, 8];
const PEEL_LAYER_CHOICES: &[u8] = &[2, 4, 6, 8];

/// What the renderer actually resolved to this session, for display next to the settings.
pub struct RenderRuntime {
    /// Graphics API of the `wgpu` adapter; `None` when `wgpu` isn't running.
    pub gpu_api: Option<&'static str>,
    /// Whether surfaces draw on the GPU under the current backend setting.
    pub gpu_surfaces: bool,
    pub wboit_supported: bool,
}

/// Renders the Preferences window when `state.panels.preferences` is open.
pub fn show(
    ctx: &Context,
    state: &mut UiState,
    config: &mut AppConfig,
    startup_rendering: &RenderingSettings,
    runtime: &RenderRuntime,
    config_path: Option<&Path>,
    actions: &mut Vec<Action>,
) {
    let mut open = state.panels.preferences;
    Window::new("Preferences")
        .open(&mut open)
        .default_width(420.0)
        .max_height(640.0)
        .show(ctx, |ui| {
            config_toolbar(ui, config_path, actions);
            ScrollArea::vertical().id_salt("preferences_scroll").show(ui, |ui| {
                rendering_section(ui, &mut config.rendering, startup_rendering, runtime);
                ui.add_space(4.0);
                ui.label(RichText::new("View & Hot-Reload Defaults").strong());
                let view = &mut state.view_params;
                let old_mode = view.theme.mode;
                let (mut light_bg, mut dark_bg, mut grid_color) = (view.viewport_bg, view.dark_viewport_bg, view.grid_color);
                let mut highlight_color = view.highlight_color;
                for group in view.groups_mut() {
                    let key = group.key();
                    let default_open = key == "config";
                    param_collapsing(ui, "view", group, default_open, |ui| match key {
                        "theme" => {
                            color_row(ui, "Light viewport bg:", &mut light_bg, view_params::default_viewport_bg());
                            color_row(ui, "Dark viewport bg:", &mut dark_bg, view_params::default_dark_viewport_bg());
                        }
                        "grid" => color_row(ui, "Grid color:", &mut grid_color, view_params::default_grid_color()),
                        "highlight" => color_row(
                            ui,
                            "Highlight color:",
                            &mut highlight_color,
                            view_params::default_highlight_color(),
                        ),
                        _ => {}
                    });
                }
                (view.viewport_bg, view.dark_viewport_bg, view.grid_color) = (light_bg, dark_bg, grid_color);
                view.highlight_color = highlight_color;
                // A new theme choice applies at once, as if the app had just started.
                if view.theme.mode != old_mode {
                    state.dark_mode = view.theme.mode.resolve();
                }
                ui.add_space(6.0);
                ui.label(RichText::new("Loading").strong());
                param_collapsing(ui, "loading", &mut config.fetch, false, |_| {});
                ccd_section(ui, &mut config.ccd, actions);
                ui.add_space(6.0);
                ui.label(RichText::new("Analysis Defaults (applies on next load)").strong());
                for group in config.analysis.groups_mut() {
                    param_collapsing(ui, "analysis", group, false, |_| {});
                }
            });
        });
    state.panels.preferences = open;
}

fn config_toolbar(ui: &mut Ui, config_path: Option<&Path>, actions: &mut Vec<Action>) {
    ui.horizontal(|ui| {
        let enabled = config_path.is_some();
        if ui.add_enabled(enabled, egui::Button::new("Save config")).clicked() {
            actions.push(Action::Config(ConfigAction::Save));
        }
        if ui.add_enabled(enabled, egui::Button::new("Reload")).clicked() {
            actions.push(Action::Config(ConfigAction::Reload));
        }
        if ui
            .button("Reset to Defaults")
            .on_hover_text("Overwrite the active config file with built-in defaults")
            .clicked()
        {
            actions.push(Action::Config(ConfigAction::Reset));
        }
    });
    match config_path {
        Some(path) => ui.small(format!("File: {}", path.display())),
        None => ui.small("No config path resolved (set HOME or XDG_CONFIG_HOME, or pass --config)."),
    };
    ui.separator();
}

fn rendering_section(
    ui: &mut Ui,
    rendering: &mut RenderingSettings,
    startup: &RenderingSettings,
    runtime: &RenderRuntime,
) {
    widgets::section(ui, "Rendering", |ui| {
        ui.horizontal(|ui| {
            ui.label("Backend:");
            widgets::choice_combo(ui, "pref_render_backend", &mut rendering.backend);
        });
        let surfaces = if runtime.gpu_surfaces { "GPU" } else { "CPU" };
        match runtime.gpu_api {
            Some(api) => ui.small(format!("Running: wgpu on {api}, {surfaces} surfaces.")),
            None => ui.small("Running: CPU surfaces (wgpu not initialized at startup)."),
        };
        if rendering.backend == RenderBackend::Auto && runtime.gpu_api.is_some() && !runtime.gpu_surfaces {
            ui.small("Auto keeps surfaces on the CPU for OpenGL/WebGL2 adapters; pick wgpu to force GPU.");
        }
        if rendering.backend.needs_restart_from(startup.backend) {
            restart_notice(ui, rendering.backend);
        }
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            ui.label("Transparency:");
            widgets::choice_combo(ui, "pref_transparency", &mut rendering.transparency);
        });
        if rendering.transparency == TransparencyMode::Wboit && runtime.gpu_api.is_some() && !runtime.wboit_supported {
            ui.small("Adapter doesn't support WBOIT; using depth peeling automatically.");
        } else if rendering.transparency == TransparencyMode::DepthPeeling {
            ui.horizontal(|ui| {
                ui.label("Depth peel layers:");
                ComboBox::from_id_salt("pref_peel_layers")
                    .selected_text(format!("{}", rendering.depth_peel_layers))
                    .show_ui(ui, |ui| {
                        for &layers in PEEL_LAYER_CHOICES {
                            ui.selectable_value(&mut rendering.depth_peel_layers, layers, format!("{layers}"));
                        }
                    });
            });
        }
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            ui.label("MSAA samples (restart):");
            ComboBox::from_id_salt("pref_msaa")
                .selected_text(format!("{}x", rendering.multisampling))
                .show_ui(ui, |ui| {
                    for &samples in MSAA_CHOICES {
                        ui.selectable_value(&mut rendering.multisampling, samples, format!("{samples}x"));
                    }
                });
        });
        if rendering.multisampling != startup.multisampling {
            ui.small("Restart required for MSAA sample count changes.");
        }
    });
}

#[cfg(not(target_arch = "wasm32"))]
fn restart_notice(ui: &mut Ui, _backend: RenderBackend) {
    ui.small("Restart required for this backend change.");
}

/// Web config isn't persisted, so the backend is carried across the reload in the URL.
#[cfg(target_arch = "wasm32")]
fn restart_notice(ui: &mut Ui, backend: RenderBackend) {
    if ui.small_button("Reload to apply").clicked() {
        let search = format!("?backend={}", backend.url_key());
        if let Some(window) = eframe::web_sys::window() {
            let _ = window.location().set_search(&search);
        }
    }
}

/// The chemical component settings, plus (native) the resolved folder and a whole-dictionary
/// download.
fn ccd_section(ui: &mut Ui, params: &mut crate::platform::ccd::CcdParams, actions: &mut Vec<Action>) {
    #[cfg(not(target_arch = "wasm32"))]
    let (folder, can_save) = (crate::platform::ccd::local::dir(params), params.save_downloads);
    param_collapsing(ui, "loading", params, false, |ui| {
        #[cfg(not(target_arch = "wasm32"))]
        {
            match folder {
                Some(dir) => ui.small(format!("Folder: {}", dir.display())),
                None => ui.small("No folder: set one, or HOME or XDG_CACHE_HOME."),
            };
            let button = egui::Button::new("Download whole dictionary");
            let response = ui
                .add_enabled(can_save, button)
                .on_hover_text("Every CCD definition: ~120 MB to download, ~165 MB on disk as one indexed file")
                .on_disabled_hover_text("Turn on saving definitions to disk first");
            if response.clicked() {
                actions.push(Action::Ccd(crate::action::CcdAction::DownloadDictionary));
            }
        }
        #[cfg(target_arch = "wasm32")]
        let _ = (ui, actions);
    });
}

fn param_collapsing(ui: &mut Ui, scope: &str, group: &mut dyn ParamGroup, default_open: bool, extra: impl FnOnce(&mut Ui)) {
    CollapsingHeader::new(group.name())
        .id_salt((scope, group.key()))
        .default_open(default_open)
        .show(ui, |ui| {
            extra(ui);
            widgets::param_group_controls(ui, group, None);
        });
}

/// A color setting with a Reset button while it differs from `default`.
fn color_row(ui: &mut Ui, label: &str, color: &mut egui::Color32, default: egui::Color32) {
    ui.horizontal(|ui| {
        ui.label(label);
        ui.color_edit_button_srgba(color);
        if *color != default && ui.small_button("Reset").clicked() {
            *color = default;
        }
    });
}
