//! Entry point: native CLI/GUI runner and `wasm32` `eframe::WebRunner` (`WebGPU` + `WebGL2`).
//! 
//! The `main` function is defined twice: once for `wasm32` and once for native targets. The
//! `wasm32` version is async and uses `eframe::WebRunner`, while the native version uses
//! `eframe::run_native`.

// Hide the console window on Windows for release builds (debug builds keep it for stdout/stderr).
#![cfg_attr(all(target_os = "windows", not(debug_assertions)), windows_subsystem = "windows")]

/// Desktop GUI runner. For web, see `target_arch = "wasm32"` below.
#[cfg(not(target_arch = "wasm32"))]
fn main() -> std::process::ExitCode {
    native::main()
}

/// eframe's `wgpu` setup for `backend`: wgpu's default backends unless OpenGL is requested.
fn wgpu_options(backend: smorgasprot_app::state::RenderBackend) -> egui_wgpu::WgpuConfiguration {
    let mut setup = egui_wgpu::WgpuSetupCreateNew::default();
    if backend == smorgasprot_app::state::RenderBackend::WgpuGl {
        setup.instance_descriptor.backends = wgpu::Backends::GL;
    }
    egui_wgpu::WgpuConfiguration { wgpu_setup: setup.into(), ..Default::default() }
}

/// Web app runner using WebAssembly. For desktop, see main() above.
#[cfg(target_arch = "wasm32")]
fn main() {
    use eframe::wasm_bindgen::JsCast as _;
    use smorgasprot_app::state::RenderBackend;

    // Routes `log` output (including wgpu's backend/adapter selection) to the browser console.
    let _ = eframe::WebLogger::init(log::LevelFilter::Info);

    wasm_bindgen_futures::spawn_local(async {
        let window = eframe::web_sys::window().expect("no window");
        let document = window.document().expect("no document");
        let canvas = document
            .get_element_by_id("smorgasprot_canvas")
            .expect("missing #smorgasprot_canvas")
            .dyn_into::<eframe::web_sys::HtmlCanvasElement>()
            .expect("#smorgasprot_canvas is not a HtmlCanvasElement");
        let status = document.get_element_by_id("status");

        let mut loaded_cfg = smorgasprot_app::config::AppConfig::load(None);
        let query = window.location().search().unwrap_or_default();
        let backend = query
            .trim_start_matches('?')
            .split('&')
            .find_map(|pair| pair.strip_prefix("backend="))
            .and_then(RenderBackend::from_url_key);
        if let Some(backend) = backend {
            loaded_cfg.config.rendering.backend = backend;
        }
        let web_options = eframe::WebOptions {
            wgpu_options: wgpu_options(loaded_cfg.config.rendering.backend),
            ..Default::default()
        };
        let start_result = eframe::WebRunner::new()
            .start(
                canvas,
                web_options,
                Box::new(|cc| Ok(Box::new(smorgasprot_app::SmorgasprotApp::new(cc, Vec::new(), loaded_cfg)))),
            )
            .await;
        // A failed start leaves a blank canvas, so the reason goes on the page as well as the console.
        match (start_result, status) {
            (Ok(()), Some(status)) => status.remove(),
            (Err(err), Some(status)) => {
                log::error!("Failed to start eframe WebRunner: {err:?}");
                status.set_text_content(Some(&format!("Failed to start: {err:?}")));
            }
            (Err(err), None) => log::error!("Failed to start eframe WebRunner: {err:?}"),
            (Ok(()), None) => {}
        }
    });
}

#[cfg(not(target_arch = "wasm32"))]
mod native {
    //! Native desktop app bootstrap: CLI parsing, config loading, dataset loading, and `eframe::run_native`.

    use smorgasprot_app::config::{AppConfig, StartupConfig};
    use smorgasprot_app::loader::{self, DatasetSpec};
    use smorgasprot_app::state::RenderBackend;
    use smorgasprot_app::{SmorgasprotApp, dataset::ViewerDataset};
    use smorgasprot_core::AnalysisParams;
    use std::path::PathBuf;
    use std::process::ExitCode;

    const GUI_SIZE: [f32; 2] = [1400.0, 900.0];
    const GUI_MIN_SIZE: [f32; 2] = [960.0, 600.0];
    const USAGE: &str = "\
Usage: smorgasprot [FILE.cif|FILE.pdb] [OPTIONS]

Without a file, the app opens to its welcome screen.

Options:
  -i, --cif, --pdb FILE        Structure file to load
  -a, -b, --group-a, --binder  Chain for interface group A (default: A)
  -t, --group-b, --target      Chain for interface group B (default: C)
  -c, --config FILE            App config file (.ron)
      --reset-config           Overwrite the active config file with defaults before starting
  -v, -V, --version            Show version and exit
  -h, --help                   Show this help";

    /// Parsed command-line options.
    struct Args {
        input: Option<String>,
        chain_a: Option<String>,
        chain_b: Option<String>,
        config_path: Option<PathBuf>,
        reset_config: bool,
    }

    enum CliAction {
        Run(Args),
        Help,
        Version,
    }

    impl Args {
        /// Parses `std::env::args`.
        fn parse() -> Result<CliAction, String> {
            let mut args = Self {
                input: None,
                chain_a: None,
                chain_b: None,
                config_path: None,
                reset_config: false,
            };
            let mut it = std::env::args().skip(1).peekable();
            while let Some(arg) = it.next() {
                let mut value = |flag: &str| it.next().ok_or_else(|| format!("{flag} requires a value"));
                match arg.as_str() {
                    "-h" | "--help" => return Ok(CliAction::Help),
                    "-v" | "-V" | "--version" => return Ok(CliAction::Version),
                    "-i" | "--cif" | "--pdb" => args.input = Some(value(&arg)?),
                    "-a" | "-b" | "--group-a" | "--binder" => args.chain_a = Some(value(&arg)?),
                    "-t" | "--group-b" | "--target" => args.chain_b = Some(value(&arg)?),
                    "-c" | "--config" => args.config_path = Some(PathBuf::from(value(&arg)?)),
                    "--reset-config" => args.reset_config = true,
                    flag if flag.starts_with('-') => return Err(format!("Unknown option: {flag}")),
                    path => args.input = Some(path.to_owned()),
                }
            }
            Ok(CliAction::Run(args))
        }

        /// Datasets to load: the user's file, if given.
        fn specs(&self) -> Vec<DatasetSpec> {
            let Some(path) = &self.input else { return Vec::new() };
            let a = self.chain_a.as_deref().unwrap_or("A");
            let b = self.chain_b.as_deref().unwrap_or("C");
            vec![DatasetSpec::custom(path, a, b)]
        }
    }

    pub(super) fn main() -> ExitCode {
        let args = match Args::parse() {
            Ok(CliAction::Run(args)) => args,
            Ok(CliAction::Help) => {
                println!("{USAGE}");
                return ExitCode::SUCCESS;
            }
            Ok(CliAction::Version) => {
                println!("smorgasprot {}", env!("CARGO_PKG_VERSION"));
                return ExitCode::SUCCESS;
            }
            Err(e) => {
                eprintln!("Error: {e}\n\n{USAGE}");
                return ExitCode::FAILURE;
            }
        };

        let loaded_cfg = if args.reset_config {
            let path = smorgasprot_app::config::resolve_config_path(args.config_path.as_deref());
            let default_cfg = AppConfig::default();
            let warning = match path.as_deref() {
                Some(p) => match default_cfg.save_to(p) {
                    Ok(()) => {
                        println!("Reset config to defaults: {}", p.display());
                        None
                    }
                    Err(err) => Some(err),
                },
                None => Some("No config path resolved to reset.".to_owned()),
            };
            StartupConfig { config: default_cfg, path, warning }
        } else {
            AppConfig::load(args.config_path.as_deref())
        };
        if let Some(ref warn) = loaded_cfg.warning {
            eprintln!("Warning: {warn}");
        }

        let specs = args.specs();
        let datasets = if specs.is_empty() {
            Vec::new()
        } else {
            match load_all(&specs, &loaded_cfg.config.analysis) {
                Ok(loaded) => loaded,
                Err(e) => {
                    eprintln!("Error: {e}");
                    return ExitCode::FAILURE;
                }
            }
        };

        match run_gui(datasets, loaded_cfg) {
            Ok(()) => ExitCode::SUCCESS,
            Err(e) => {
                eprintln!("Error: {e}");
                ExitCode::FAILURE
            }
        }
    }

    /// Loads every spec, printing a short interface summary for each.
    fn load_all(
        specs: &[DatasetSpec],
        analysis: &AnalysisParams,
    ) -> Result<Vec<ViewerDataset>, String> {
        let mut datasets = Vec::with_capacity(specs.len());
        for spec in specs {
            println!("Loading {} ...", spec.title);
            let loaded = loader::load(spec, analysis, &smorgasprot_app::jobs::CancelToken::default())?;
            let s = loaded.dataset.active_stats();
            let (a_at, a_ter, b_at, b_ter) = s.map_or((0, 0, 0, 0), |s| (s.side_a_atoms, s.side_a_territories, s.side_b_atoms, s.side_b_territories));
            println!(
                "  -> Loaded {} total chains; active interface has {} Group A atoms ({} territories) & {} Group B atoms ({} territories)",
                loaded.complex.chains.len(),
                a_at,
                a_ter,
                b_at,
                b_ter
            );
            let (intra, cross) = s.map_or((0, 0), |s| (s.intra_edges, s.cross_contacts));
            println!("  -> 1st-shell edges: {}, cross-interface contacts: {}", intra, cross);
            let (rmse_b, rmse_a, ov_b, ov_a) = s.map_or((0.0, 0.0, 0, 0), |s| (s.edge_rmse_before_a, s.edge_rmse_after_a, s.overlaps_before, s.overlaps_after));
            println!(
                "  -> Relaxation reduced edge RMSE: {:.2} Å -> {:.2} Å | 2D overlaps: {} -> {}",
                rmse_b, rmse_a, ov_b, ov_a
            );
            datasets.push(loaded.dataset);
        }
        Ok(datasets)
    }

    /// Decodes the embedded PNG logo into RGBA pixels for the OS window/taskbar icon.
    fn load_app_icon() -> Option<egui::IconData> {
        let (rgba, width, height) = smorgasprot_app::icons::app_icon_rgba()?;
        Some(egui::IconData { rgba, width, height })
    }

    /// Opens the egui desktop window.
    fn run_gui(datasets: Vec<ViewerDataset>, loaded_cfg: StartupConfig) -> Result<(), String> {
        println!("\nLaunching SmörgåsProt desktop application (egui)...");
        let backend = loaded_cfg.config.rendering.backend;
        let renderer = match backend {
            RenderBackend::Auto | RenderBackend::Wgpu | RenderBackend::WgpuGl => eframe::Renderer::Wgpu,
            RenderBackend::Cpu => eframe::Renderer::Glow,
        };
        let mut viewport = egui::ViewportBuilder::default()
            .with_app_id("smorgasprot")
            .with_inner_size(GUI_SIZE)
            .with_min_inner_size(GUI_MIN_SIZE)
            .with_title("SmörgåsProt");
        if let Some(icon) = load_app_icon() {
            viewport = viewport.with_icon(std::sync::Arc::new(icon));
        }
        let options = eframe::NativeOptions {
            viewport,
            // Custom scene meshes are not feathered by egui, so MSAA smooths their edges.
            multisampling: loaded_cfg.config.rendering.multisampling,
            renderer,
            wgpu_options: super::wgpu_options(backend),
            ..Default::default()
        };
        eframe::run_native(
            "SmörgåsProt",
            options,
            Box::new(|cc| Ok(Box::new(SmorgasprotApp::new(cc, datasets, loaded_cfg)))),
        )
        .map_err(|e| format!("Failed to run the desktop app: {e}"))
    }
}
