//! Turns a structure file plus chain grouping into a render-ready `ViewerDataset`.
//! Runs the full core pipeline (parse → group → interface map → surfaces); expensive, call once per load.

use crate::dataset::ViewerDataset;
use crate::files::InputFile;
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

/// Loads every file as a bare 3D complex, in order; stops at the first failure.
pub fn load_files(files: Vec<InputFile>, params: &AnalysisParams) -> Result<Vec<Loaded>, String> {
    files.into_iter().map(|file| load(&DatasetSpec::bare(file), params)).collect()
}

/// Parses, groups, maps, and meshes one structure.
/// If no interface chains are requested (or the requested chains form no interface, e.g. a monomer),
/// loads the structure as a bare 3D complex with zero interfaces.
pub fn load(spec: &DatasetSpec, params: &AnalysisParams) -> Result<Loaded, String> {
    let bytes = spec.file.read()?;
    let complex = load_structure_from_bytes(&spec.file.name, &bytes, &params.dssp)
        .map_err(|e| format!("Failed to load {}: {e}", spec.file.display_name()))?;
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
        Err(_) => ViewerDataset::new(&spec.id, &spec.title, &complex, Vec::new(), params)?,
    };
    Ok(Loaded { dataset, complex })
}
