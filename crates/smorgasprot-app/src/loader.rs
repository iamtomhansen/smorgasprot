//! Turns a structure file plus interface definitions (or a session file) into a render-ready
//! `ViewerDataset`.
//! Runs the full core pipeline (parse → group → interface map → surfaces); expensive, call once per load.

use crate::action::LoadAction;
use crate::console::Console;
use crate::dataset::ViewerDataset;
use crate::platform::fetch::{FetchParams, PdbId};
use crate::platform::files::{FileKind, InputFile};
use crate::jobs::{CancelToken, JobKind, JobOutput, JobQueue};
use crate::session::Session;
use smorgasprot_core::{AnalysisParams, interface::InterfacePartition};
use smorgasprot_core::structure::{ChainName, Structure, load_structure_from_bytes};

/// Default display names for the two interface groups.
pub const GROUP_A_NAME: &str = "Group A";
pub const GROUP_B_NAME: &str = "Group B";

/// Title of the bundled example session, for the welcome screen.
pub const EXAMPLE_TITLE: &str = "13AJ: cryo-EM structure of E. coli catalase HPII";
/// The bundled example, embedded so it opens offline and on the web.
const EXAMPLE_SESSION: (&str, &[u8]) = ("13AJ.smorg", include_bytes!("../../../examples/13AJ.smorg"));

/// What to load: a structure file and the interfaces to build on it.
#[derive(Clone, Debug, PartialEq)]
pub struct DatasetSpec {
    pub id: String,
    pub title: String,
    pub file: InputFile,
    /// Interface definitions; atom membership is (re)evaluated on the loaded structure.
    pub partitions: Vec<InterfacePartition>,
}

impl DatasetSpec {
    /// A user-supplied file with one chain per side.
    pub fn custom(path: &str, chain_a: &str, chain_b: &str) -> Self {
        Self {
            id: path.to_owned(),
            title: format!("{path} (Group A: {chain_a} vs Group B: {chain_b})"),
            file: InputFile::from_path(path),
            partitions: vec![InterfacePartition::new(
                path,
                GROUP_A_NAME,
                vec![ChainName::new(chain_a)],
                GROUP_B_NAME,
                vec![ChainName::new(chain_b)],
            )],
        }
    }

    /// A user-supplied structure file loaded as a bare complex with no initial interface partition.
    pub fn bare(file: InputFile) -> Self {
        Self {
            id: file.display_name().to_owned(),
            title: format!("{} (Bare complex)", file.name),
            file,
            partitions: Vec::new(),
        }
    }
}

/// The bundled example session file.
pub fn example_session() -> InputFile {
    let (name, bytes) = EXAMPLE_SESSION;
    InputFile::from_bytes(name, bytes.into())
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
            let (mut openable, others): (Vec<_>, Vec<_>) =
                files.into_iter().partition(|f| f.kind() != FileKind::Unknown);
            if openable.is_empty() {
                if !others.is_empty() {
                    console.warning(format!(
                        "Only PDB/mmCIF structure files and .{} sessions can be opened.",
                        crate::session::EXTENSION
                    ));
                }
                return;
            }
            let file = openable.remove(0);
            let skipped: Vec<String> = openable.iter().chain(&others).map(|f| f.name.clone()).collect();
            if !skipped.is_empty() {
                console.warning(format!(
                    "Opening {}; one file can be open at a time, so {} was ignored.",
                    file.name,
                    skipped.join(", ")
                ));
            }
            open_file(ctx, jobs, file, analysis);
        }
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn open_dialog(ctx: &egui::Context, jobs: &mut JobQueue, analysis: &AnalysisParams) {
    if let Some(file) = crate::platform::files::dialogs::pick_openable() {
        open_file(ctx, jobs, file, analysis);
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
                .add_filter("Structures and sessions", &crate::platform::files::openable_extensions())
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
    if let Some(path) = crate::platform::fetch::local::find(params, &id) {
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
                    .and_then(|params| crate::platform::fetch::local::save(&params, &id, &bytes).err())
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

/// Opens `file` as a session or, otherwise, as a bare structure.
fn open_file(ctx: &egui::Context, jobs: &mut JobQueue, file: InputFile, analysis: &AnalysisParams) {
    match file.kind() {
        FileKind::Session => spawn_session(ctx, jobs, file),
        _ => spawn_file(ctx, jobs, file, analysis),
    }
}

/// Spawns a background load of session `file`, rebuilding its interfaces with the analysis
/// parameters it was saved with.
fn spawn_session(ctx: &egui::Context, jobs: &mut JobQueue, file: InputFile) {
    jobs.cancel_kind(JobKind::Load);
    jobs.cancel_kind(JobKind::Interface);
    let label = format!("Opening {}…", file.name);
    jobs.spawn(ctx, JobKind::Load, label, move |cancel| {
        let started = web_time::Instant::now();
        let mut session = Session::decode(&file.name, &file.read()?)?;
        let active = session.active_interface;
        let view = std::mem::take(&mut session.view);
        let presentation = session.presentation.take();
        let components = session.take_components();
        let (spec, analysis) = session.into_spec();
        let saved = spec.partitions.len();
        let mut dataset = load(&spec, &analysis, cancel)?.dataset;
        dataset.components = components;
        if dataset.interfaces.len() != saved {
            return Err(format!("Couldn't rebuild the interfaces saved in {}", file.name));
        }
        if let Some(active) = active.filter(|&i| i < saved) {
            dataset.active_interface = Some(active);
        }
        if let Some(presentation) = presentation {
            cancel.check()?;
            presentation.apply(&mut dataset);
        }
        Ok(JobOutput::Opened { datasets: vec![dataset], elapsed: started.elapsed(), view: Some(view) })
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
        Ok(JobOutput::Opened { datasets: vec![loaded.dataset], elapsed: started.elapsed(), view: None })
    });
}

/// Parses, groups, maps, and meshes one structure.
/// If no interfaces are requested (or the requested ones fail to build, e.g. on a monomer),
/// loads the structure as a bare 3D complex with zero interfaces. Stops between stages once
/// `cancel` is set.
pub fn load(spec: &DatasetSpec, params: &AnalysisParams, cancel: &CancelToken) -> Result<Loaded, String> {
    let bytes = spec.file.read()?;
    cancel.check()?;
    let complex = load_structure_from_bytes(&spec.file.name, &bytes, &params.dssp)
        .map_err(|e| format!("Failed to load {}: {e}", spec.file.display_name()))?;
    cancel.check()?;
    let partitions: Vec<InterfacePartition> = spec
        .partitions
        .iter()
        .cloned()
        .map(|mut partition| {
            partition.recompute_membership(&complex);
            partition
        })
        .collect();

    let source = InputFile::from_bytes(spec.file.name.clone(), bytes);
    let dataset = match ViewerDataset::new(&spec.id, &spec.title, source.clone(), &complex, partitions, params) {
        Ok(ds) => ds,
        Err(_) => {
            cancel.check()?;
            ViewerDataset::new(&spec.id, &spec.title, source, &complex, Vec::new(), params)?
        }
    };
    Ok(Loaded { dataset, complex })
}
