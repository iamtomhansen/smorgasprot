//! `SmorgasprotApp`: the `eframe::App` that owns each domain (workspace, jobs, config, export) and
//! lays out the panels. Each frame: advance animations, draw panels, then route queued `Action`s
//! to their domain's handler.

use crate::action::{Action, CcdAction, LoadAction};
use crate::ccd::CcdStore;
use crate::config::{self, AppConfig, ConfigWatcher, StartupConfig};
use crate::dataset::ViewerDataset;
use crate::export::Exporter;
use crate::platform::files;
use crate::jobs::{JobOutput, JobQueue, JobResult};
use crate::loader;
use crate::render::GpuSurfaceRenderer;
use crate::session;
use crate::state::{RenderingSettings, UiState};
use crate::ui::kit::side_dock;
use crate::ui::modes::{self, ModeCtx};
use crate::ui::shell;
use crate::workspace::Workspace;
use egui::panel::Side;
use egui::{CentralPanel, Context, SidePanel, TopBottomPanel};

/// Default width of the left controls panel (px).
const LEFT_PANEL_WIDTH: f32 = 320.0;
/// Default width of the right inspector panel (px).
const RIGHT_PANEL_WIDTH: f32 = 31.0;
/// Resize limits for both side panels (px), per `docs/visual_grammar.md`.
const SIDE_PANEL_RANGE: std::ops::RangeInclusive<f32> = 220.0..=560.0;
/// Longest frame step fed to animations (s), so a stalled frame doesn't teleport tweens.
const MAX_DT_S: f32 = 0.1;

/// Top-level application: the open datasets, session UI state, and app-wide services.
pub struct SmorgasprotApp {
    workspace: Workspace,
    state: UiState,
    config: AppConfig,
    startup_rendering: RenderingSettings,
    config_watcher: ConfigWatcher,
    jobs: JobQueue,
    /// Chemical component definitions the open datasets use.
    ccd: CcdStore,
    exporter: Exporter,
    /// `None` on the glow escape hatch or a wgpu init failure; `complex_scene` falls back to
    /// its CPU `DrawList` path for surfaces in that case (the "GPU check").
    gpu_surfaces: Option<GpuSurfaceRenderer>,
}

impl SmorgasprotApp {
    pub fn new(cc: &eframe::CreationContext<'_>, datasets: Vec<ViewerDataset>, loaded_cfg: StartupConfig) -> Self {
        crate::style::configure_fonts(&cc.egui_ctx);
        let gpu_surfaces = cc.wgpu_render_state.as_ref().map(GpuSurfaceRenderer::new);
        if gpu_surfaces.is_none() {
            eprintln!("Warning: no wgpu render state available; molecular surfaces will use the CPU fallback path.");
        }
        let StartupConfig { config, path, warning } = loaded_cfg;
        let startup_rendering = config.rendering.clone();
        let mut state = UiState::default();
        state.view_params = config.view.clone();
        state.dark_mode = config.view.theme.mode.resolve();
        if let Some(warning) = warning {
            state.console.warning(warning);
        }
        let mut app = Self {
            workspace: Workspace::new(datasets),
            state,
            config,
            startup_rendering,
            config_watcher: ConfigWatcher::new(path),
            jobs: JobQueue::default(),
            ccd: CcdStore::new(),
            exporter: Exporter::default(),
            gpu_surfaces,
        };
        app.provide_components(&cc.egui_ctx);
        app
    }

    /// Gives every open dataset the chemical component definitions it lacks.
    fn provide_components(&mut self, ctx: &Context) {
        for ds in self.workspace.datasets_mut() {
            self.ccd.provide(ds, ctx, &mut self.jobs, &self.config.ccd, &mut self.state.console);
        }
    }

    /// Routes one panel-requested command to the handler for its domain.
    fn apply(&mut self, action: Action, ctx: &Context) {
        match action {
            Action::Workspace(a) => self.workspace.apply(a, &mut self.state),
            Action::Interface(a) => self.workspace.build_interface(a, ctx, &mut self.jobs, &mut self.state.console),
            Action::Load(a) => {
                loader::apply(a, ctx, &mut self.jobs, &self.config.analysis, &self.config.fetch, &mut self.state.console);
            }
            Action::Export(a) => self.exporter.apply(a, ctx, &self.workspace, &mut self.state.console),
            Action::Config(a) => config::apply(a, &mut self.config, &mut self.config_watcher, &mut self.state),
            Action::Jobs(a) => self.jobs.apply(a, &mut self.state.console),
            Action::Session(a) => session::apply(a, &self.workspace, &mut self.state),
            Action::Ccd(CcdAction::DownloadDictionary) => {
                #[cfg(not(target_arch = "wasm32"))]
                self.ccd.download_dictionary(ctx, &mut self.jobs, &self.config.ccd, &mut self.state.console);
            }
        }
    }

    /// Applies a finished background job.
    fn apply_job(&mut self, result: JobResult, ctx: &Context) {
        match result {
            Ok(JobOutput::Opened { datasets, elapsed, view }) => {
                self.workspace.open(datasets, elapsed, view, &mut self.state);
                self.provide_components(ctx);
            }
            Ok(JobOutput::InterfaceBuilt { dataset, target, interface, elapsed }) => {
                self.workspace.finish_interface(dataset, target, *interface, elapsed, &mut self.state);
            }
            Ok(JobOutput::Received { file, warning }) => {
                if let Some(warning) = warning {
                    self.state.console.warning(warning);
                }
                if let Some(file) = file {
                    self.apply(Action::Load(LoadAction::Files(vec![file])), ctx);
                }
            }
            Ok(JobOutput::Components { dataset, downloads }) => {
                let datasets = self.workspace.datasets_mut();
                let _updated = self.ccd.finish_downloads(datasets, dataset, downloads, &self.config.ccd, &mut self.state.console);
                // TODO(chematic): when `_updated` is true, recompute CCD-dependent bonds/chemistry for `dataset`.
            }
            Ok(JobOutput::DictionaryInstalled { components, dir, elapsed }) => {
                let message = format!("Saved {components} chemical component definitions to {}", dir.display());
                self.state.console.success_after(message, elapsed);
                #[cfg(not(target_arch = "wasm32"))]
                self.ccd.dictionary_installed();
                self.provide_components(ctx);
            }
            Err(e) => self.state.console.error(e),
        }
    }
}

impl eframe::App for SmorgasprotApp {
    /// Transparent while capturing a transparent PNG, so nothing shows through behind the scene.
    fn clear_color(&self, visuals: &egui::Visuals) -> [f32; 4] {
        if self.state.transparent_capture { [0.0; 4] } else { visuals.panel_fill.to_normalized_gamma_f32() }
    }

    fn update(&mut self, ctx: &Context, _frame: &mut eframe::Frame) {
        let (now, dt) = ctx.input(|i| (i.time, i.stable_dt.min(MAX_DT_S)));
        self.state.console.tick(now);
        self.exporter.poll(ctx, &mut self.state.console);
        self.state.transparent_capture = self.exporter.begin_frame(ctx);
        if self.state.step_animations(dt) {
            ctx.request_repaint();
        }

        // Apply any debounced presentation surface or interface sheet remesh whose timer has elapsed before rendering.
        for ds in self.workspace.datasets_mut() {
            ds.poll_draw_surface_remesh(now);
            ds.poll_interface_sheet_remesh(now);
            ds.poll_cavity_remesh(now);
            ds.poll_contour_remesh(now);
        }

        if let Some(delay) = config::poll(now, &mut self.config, &mut self.config_watcher, &mut self.state) {
            ctx.request_repaint_after(std::time::Duration::from_secs_f64(delay));
        }

        // Apply finished loads before drawing, so their message shows this frame.
        for result in self.jobs.poll() {
            self.apply_job(result, ctx);
        }

        let mut actions = Vec::new();

        // Dropped files load the same way the Open dialog does.
        let dropped = files::take_dropped(ctx);
        if !dropped.is_empty() {
            actions.push(Action::Load(LoadAction::Files(dropped)));
        }

        if self.jobs.is_busy() {
            ctx.request_repaint();
        }

        ctx.set_visuals(if self.state.dark_mode { egui::Visuals::dark() } else { egui::Visuals::light() });
        if self.state.dark_mode {
            self.state.palette.chrome.viewport_bg = self.state.view_params.dark_viewport_bg;
            self.state.palette.chrome.ink = egui::Color32::from_rgb(226, 232, 240);
        } else {
            self.state.palette.chrome.viewport_bg = self.state.view_params.viewport_bg;
            self.state.palette.chrome.ink = egui::Color32::from_rgb(15, 23, 42);
        }

        // Edge panels must be added before the central panel.
        TopBottomPanel::top("top_bar").show(ctx, |ui| {
            shell::top_bar::show(ui, self.workspace.active().is_some(), &mut self.state, &mut actions);
        });
        if self.state.panels.status_bar {
            TopBottomPanel::bottom("status_bar").show(ctx, |ui| {
                let running: Vec<_> = self.jobs.running().collect();
                shell::status_bar::show(ui, self.workspace.active(), &running, &mut self.state, &mut actions);
            });
        }

        if let Some(ds) = self.workspace.active_mut() {
            let backend = self.config.rendering.backend;
            let active_gpu = self.gpu_surfaces.as_mut().filter(|gpu| gpu.enabled_for(backend));
            let mut mode_ctx = ModeCtx {
                ds,
                state: &mut self.state,
                rendering: &self.config.rendering,
                gpu: active_gpu,
                actions: &mut actions,
            };

            let controls = SidePanel::left("controls")
                .resizable(true)
                .default_width(LEFT_PANEL_WIDTH)
                .width_range(SIDE_PANEL_RANGE);
            side_dock::show(ctx, controls, mode_ctx.state.panels.left_controls, |ui| {
                modes::left_panel(ui, &mut mode_ctx);
            });
            let inspector = SidePanel::right("inspector")
                .resizable(true)
                .default_width(RIGHT_PANEL_WIDTH)
                .width_range(SIDE_PANEL_RANGE);
            side_dock::show(ctx, inspector, mode_ctx.state.panels.right_inspector, |ui| {
                modes::right_panel(ui, &mut mode_ctx);
            });
            let viewport_rect = ctx.available_rect();
            let central = if mode_ctx.state.transparent_capture {
                CentralPanel::default().frame(egui::Frame::central_panel(&ctx.style()).fill(egui::Color32::TRANSPARENT))
            } else {
                CentralPanel::default()
            };
            central.show(ctx, |ui| {
                self.exporter.viewport_rect = Some(ui.max_rect());
                modes::central_view(ui, &mut mode_ctx);
                // The edge tabs sit over the viewport, so a transparent capture would include them.
                if !mode_ctx.state.transparent_capture {
                    let panels = &mut mode_ctx.state.panels;
                    side_dock::tab(ui, viewport_rect, Side::Left, "controls", &mut panels.left_controls);
                    side_dock::tab(ui, viewport_rect, Side::Right, "inspector", &mut panels.right_inspector);
                }
            });
        } else {
            let loading = self.jobs.is_busy();
            CentralPanel::default().show(ctx, |ui| {
                shell::welcome::show(ui, loading, &mut self.state, &mut actions);
            });
        }

        if self.state.panels.preferences {
            let gpu = self.gpu_surfaces.as_ref();
            let runtime = shell::preferences::RenderRuntime {
                gpu_api: gpu.map(GpuSurfaceRenderer::api_name),
                gpu_surfaces: gpu.is_some_and(|g| g.enabled_for(self.config.rendering.backend)),
                wboit_supported: gpu.is_some_and(GpuSurfaceRenderer::wboit_supported),
            };
            shell::preferences::show(
                ctx,
                &mut self.state,
                &mut self.config,
                &self.startup_rendering,
                &runtime,
                self.config_watcher.path(),
                &mut actions,
            );
        }
        if self.state.panels.console {
            shell::console::show(ctx, &mut self.state);
        }
        shell::fetch_dialog::show(ctx, &mut self.state, &mut actions);
        shell::about::show(ctx, &mut self.state);
        #[cfg(target_arch = "wasm32")]
        if let Some(label) = self.jobs.blocking_label() {
            shell::busy_overlay::show(ctx, label);
        }
        #[cfg(not(target_arch = "wasm32"))]
        shell::quit_dialog::show(ctx, &mut self.state);
        shell::drop_overlay::show(ctx, &self.state);

        for action in actions {
            self.apply(action, ctx);
        }

        // Wake for the status-bar banner to expire.
        if let Some(remaining) = self.state.console.banner_remaining_s(self.state.view_params.status.lifetime_s) {
            ctx.request_repaint_after(std::time::Duration::from_secs_f64(remaining));
        }

        // Schedule wake-up if a panel scheduled a debounced remesh during this frame.
        for ds in self.workspace.datasets_mut() {
            if let Some(rem) = ds.poll_draw_surface_remesh(now) {
                ctx.request_repaint_after(std::time::Duration::from_secs_f64(rem));
            }
            if let Some(rem) = ds.poll_interface_sheet_remesh(now) {
                ctx.request_repaint_after(std::time::Duration::from_secs_f64(rem));
            }
            if let Some(rem) = ds.poll_cavity_remesh(now) {
                ctx.request_repaint_after(std::time::Duration::from_secs_f64(rem));
            }
            if let Some(rem) = ds.poll_contour_remesh(now) {
                ctx.request_repaint_after(std::time::Duration::from_secs_f64(rem));
            }
        }
    }
}
