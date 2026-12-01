//! Turns a structure file plus chain grouping into a render-ready `ViewerDataset`.
//! Runs the full core pipeline (parse → group → interface map → surfaces); expensive, call once per load.

use crate::action::LoadAction;
use crate::console::Console;
use crate::dataset::ViewerDataset;
use crate::fetch::{FetchParams, PdbId};
use crate::files::{FileKind, InputFile};
use crate::jobs::{CancelToken, JobKind, JobOutput, JobQueue};
use smorgasprot_core::{AnalysisParams, interface::InterfacePartition};
use smorgasprot_core::structure::{ChainName, Structure, load_structure_from_bytes};

/// Default display names for the two interface groups.
pub const GROUP_A_NAME: &str = "Group A";
pub const GROUP_B_NAME: &str = "Group B";

/// A bundled example structure and its pre-set interface.
struct Example {
    id: &'static str,
    title: &'static str,
    /// File name under `examples/`.
    file_name: &'static str,
    /// (Group A, Group B) chains, or `None` to open as a bare complex.
    chains: Option<(&'static str, &'static str)>,
}

const EXAMPLES: [Example; 3] = [
    Example {
        id: "7JVB",
        title: "examples/7JVB.cif — 4-Chain Assembly (Chains A, C, B, D)",
        file_name: "7JVB.cif",
        chains: Some(("A", "C")),
    },
    Example {
        id: "LatentX",
        title: "examples/fold_r8s15_mp3_model_0.cif — 2-Chain Complex (Chains A, B)",
        file_name: "fold_r8s15_mp3_model_0.cif",
        chains: Some(("B", "A")),
    },
    Example {
        id: "8DCK",
        title: "examples/8DCK.cif — 24-Chain Assembly (Chains A–X)",
        file_name: "8DCK.cif",
        chains: None,
    },
];

/// The web build has no filesystem, so it embeds only the smallest example.
#[cfg(target_arch = "wasm32")]
const EMBEDDED_EXAMPLE: (&str, &[u8]) =
    ("fold_r8s15_mp3_model_0.cif", include_bytes!("../../../examples/fold_r8s15_mp3_model_0.cif"));

/// What to load: a structure file and which chains form each side of the interface.
#[derive(Clone, Debug, PartialEq)]
pub struct DatasetSpec {
    pub id: String,
    pub title: String,
    pub file: InputFile,
    pub group_a_chains: Vec<ChainName>,
    pub group_b_chains: Vec<ChainName>,
}

impl DatasetSpec {
    /// A user-supplied file with one chain per side.
    pub fn custom(path: &str, chain_a: &str, chain_b: &str) -> Self {
        Self {
            id: path.to_owned(),
            title: format!("{path} (Group A: {chain_a} vs Group B: {chain_b})"),
            file: InputFile::from_path(path),
            group_a_chains: vec![ChainName::new(chain_a)],
            group_b_chains: vec![ChainName::new(chain_b)],
        }
    }

    /// A user-supplied structure file loaded as a bare complex with no initial interface partition.
    pub fn bare(file: InputFile) -> Self {
        Self {
            id: file.display_name().to_owned(),
            title: format!("{} (Bare complex)", file.name),
            file,
            group_a_chains: Vec::new(),
            group_b_chains: Vec::new(),
        }
    }

    /// Bundled examples available on this platform: those present under `./examples` natively,
    /// or the embedded one on the web.
    pub fn builtin_examples() -> Vec<Self> {
        EXAMPLES
            .into_iter()
            .filter_map(|Example { id, title, file_name, chains }| {
                let (group_a_chains, group_b_chains) = match chains {
                    Some((a, b)) => (vec![ChainName::new(a)], vec![ChainName::new(b)]),
                    None => (Vec::new(), Vec::new()),
                };
                Some(Self {
                    id: id.to_owned(),
                    title: title.to_owned(),
                    file: example_file(file_name)?,
                    group_a_chains,
                    group_b_chains,
                })
            })
            .collect()
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn example_file(file_name: &str) -> Option<InputFile> {
    let path = format!("examples/{file_name}");
    std::path::Path::new(&path).exists().then(|| InputFile::from_path(path))
}

#[cfg(target_arch = "wasm32")]
fn example_file(file_name: &str) -> Option<InputFile> {
    // Cached because the welcome screen lists examples every frame.
    static BYTES: std::sync::OnceLock<std::sync::Arc<[u8]>> = std::sync::OnceLock::new();
    let (name, bytes) = EMBEDDED_EXAMPLE;
    (file_name == name).then(|| InputFile::from_bytes(name, BYTES.get_or_init(|| bytes.into()).clone()))
}

/// A loaded dataset plus the parsed complex it came from (kept for live recomputation).
pub struct Loaded {
    pub dataset: ViewerDataset,
    pub complex: Structure,
}

/// Handles a [`LoadAction`]. Each load runs as a background job whose result replaces the
/// workspace.
pub fn apply(
    action: LoadAction,
    ctx: &egui::Context,
    jobs: &mut JobQueue,
    analysis: &AnalysisParams,
    fetch: &FetchParams,
    console: &mut Console,
) {
    match action {
        LoadAction::OpenDialog => open_dialog(ctx, jobs, analysis),
        LoadAction::FetchPdb(ids) => {
            let mut ids = ids.into_iter();
            let Some(id) = ids.next() else { return };
            let skipped: Vec<String> = ids.map(|id| id.to_string()).collect();
            if !skipped.is_empty() {
                console.warning(format!(
                    "Fetching {id}; one structure can be open at a time, so {} was ignored.",
                    skipped.join(", ")
                ));
            }
            fetch_entry(ctx, jobs, id, fetch, analysis);
        }
        LoadAction::Files(files) => {
            // One structure is open at a time until the scene builder lands.
            let (mut structures, others): (Vec<_>, Vec<_>) =
                files.into_iter().partition(|f| f.kind() == FileKind::Structure);
            if structures.is_empty() {
                if !others.is_empty() {
                    console.warning(
                        "Only PDB/mmCIF structure files can be opened here (session files aren't supported yet).",
                    );
                }
                return;
            }
            let file = structures.remove(0);
            let skipped: Vec<String> = structures.iter().chain(&others).map(|f| f.name.clone()).collect();
            if !skipped.is_empty() {
                console.warning(format!(
                    "Opening {}; one file can be open at a time, so {} was ignored.",
                    file.name,
                    skipped.join(", ")
                ));
            }
            spawn_file(ctx, jobs, file, analysis);
        }
        LoadAction::Example(spec) => spawn_load(ctx, jobs, spec, analysis),
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn open_dialog(ctx: &egui::Context, jobs: &mut JobQueue, analysis: &AnalysisParams) {
    if let Some(file) = crate::files::dialogs::pick_structure() {
        spawn_file(ctx, jobs, file, analysis);
    }
}

/// The browser's picker resolves asynchronously, so it runs as a job that delivers the chosen file
/// (`JobOutput::Received`) for loading. Some browsers never report a dismissed picker; the job's
/// Cancel button covers that.
#[cfg(target_arch = "wasm32")]
fn open_dialog(ctx: &egui::Context, jobs: &mut JobQueue, _analysis: &AnalysisParams) {
    jobs.cancel_kind(JobKind::Pick);
    jobs.spawn_with(ctx, JobKind::Pick, "Choosing a file…", |completer| {
        wasm_bindgen_futures::spawn_local(async move {
            let picked = rfd::AsyncFileDialog::new()
                .add_filter("PDB / mmCIF", crate::files::STRUCTURE_EXTENSIONS)
                .pick_file()
                .await;
            let file = match picked {
                Some(handle) => Some(InputFile::from_bytes(handle.file_name(), handle.read().await.into())),
                None => None,
            };
            completer.finish(Ok(JobOutput::Received { file, warning: None }));
        });
    });
}

/// Loads entry `id`: from a local copy when there is one (native), else downloaded by a job that
/// delivers the file (`JobOutput::Received`) for loading, saving it first if asked.
fn fetch_entry(ctx: &egui::Context, jobs: &mut JobQueue, id: PdbId, params: &FetchParams, analysis: &AnalysisParams) {
    #[cfg(not(target_arch = "wasm32"))]
    if let Some(path) = crate::fetch::local::find(params, &id) {
        return spawn_file(ctx, jobs, InputFile::from_path(path.to_string_lossy()), analysis);
    }
    #[cfg(target_arch = "wasm32")]
    let _ = analysis;

    // A fetch is the first half of a load, so it replaces, and is replaced by, any other load.
    jobs.cancel_kind(JobKind::Load);
    jobs.cancel_kind(JobKind::Interface);
    let server = params.server;
    #[cfg(not(target_arch = "wasm32"))]
    let save_params = params.save_downloads.then(|| params.clone());
    let label = format!("Fetching {id} from {}…", server.site_name());
    jobs.spawn_with(ctx, JobKind::Load, label, move |completer| {
        ehttp::fetch(ehttp::Request::get(server.url(&id)), move |response| {
            let result = server.read_response(&id, response).map(|bytes| {
                #[cfg(not(target_arch = "wasm32"))]
                let warning = save_params
                    .and_then(|params| crate::fetch::local::save(&params, &id, &bytes).err())
                    .map(|e| format!("Loaded {id}, but didn't save it: {e}"));
                #[cfg(target_arch = "wasm32")]
                let warning = None;
                let file = InputFile::from_bytes(format!("{id}.cif"), bytes);
                JobOutput::Received { file: Some(file), warning }
            });
            completer.finish(result);
        });
    });
}

/// Spawns a background load of `file` as a bare complex.
fn spawn_file(ctx: &egui::Context, jobs: &mut JobQueue, file: InputFile, analysis: &AnalysisParams) {
    spawn_load(ctx, jobs, DatasetSpec::bare(file), analysis);
}

/// Spawns a background load of `spec`, replacing any load still in flight (one structure is open
/// at a time); interface builds for the outgoing structure are cancelled too.
fn spawn_load(ctx: &egui::Context, jobs: &mut JobQueue, spec: DatasetSpec, analysis: &AnalysisParams) {
    jobs.cancel_kind(JobKind::Load);
    jobs.cancel_kind(JobKind::Interface);
    let analysis = analysis.clone();
    let label = format!("Loading {}…", spec.file.name);
    jobs.spawn(ctx, JobKind::Load, label, move |cancel| {
        let started = web_time::Instant::now();
        let loaded = load(&spec, &analysis, cancel)?;
        Ok(JobOutput::Opened { datasets: vec![loaded.dataset], elapsed: started.elapsed() })
    });
}

/// Parses, groups, maps, and meshes one structure.
/// If no interface chains are requested (or the requested chains form no interface, e.g. a monomer),
/// loads the structure as a bare 3D complex with zero interfaces. Stops between stages once
/// `cancel` is set.
pub fn load(spec: &DatasetSpec, params: &AnalysisParams, cancel: &CancelToken) -> Result<Loaded, String> {
    let bytes = spec.file.read()?;
    cancel.check()?;
    let complex = load_structure_from_bytes(&spec.file.name, &bytes, &params.dssp)
        .map_err(|e| format!("Failed to load {}: {e}", spec.file.display_name()))?;
    cancel.check()?;
    let partitions = if spec.group_a_chains.is_empty() || spec.group_b_chains.is_empty() {
        Vec::new()
    } else {
        vec![InterfacePartition::from_chains(
            &complex,
            &spec.id,
            GROUP_A_NAME,
            spec.group_a_chains.clone(),
            GROUP_B_NAME,
            spec.group_b_chains.clone(),
        )]
    };

    let dataset = match ViewerDataset::new(&spec.id, &spec.title, &complex, partitions, params) {
        Ok(ds) => ds,
        Err(_) => {
            cancel.check()?;
            ViewerDataset::new(&spec.id, &spec.title, &complex, Vec::new(), params)?
        }
    };
    Ok(Loaded { dataset, complex })
}
