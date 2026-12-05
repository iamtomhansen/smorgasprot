//! Session files (`.smorg`): gzipped JSON holding a structure's text, the recipe that rebuilds
//! its analysis (parameters, interface definitions), its presentation settings and the view.
//! Results and meshes are recomputed on open.

use crate::action::SessionAction;
use crate::camera::CameraState;
use crate::dataset::ViewerDataset;
use crate::platform::files::InputFile;
use crate::loader::DatasetSpec;
use crate::state::{LabelBuilder, SurfaceCulling, UiState, WorkspaceTab};
use crate::workspace::Workspace;
use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use serde::{Deserialize, Serialize};
use smorgasprot_core::AnalysisParams;
use smorgasprot_core::interface::InterfacePartition;
use smorgasprot_core::interface::cavities::CavityParams;
use smorgasprot_core::interface::contour::ContourParams;
use smorgasprot_core::interface::uv_mesh::InterfaceMeshParams;
use smorgasprot_core::geometry::GeodesicPreset;
use smorgasprot_core::mesh::SurfaceParams;
use smorgasprot_core::structure::decode_structure_text;
use smorgasprot_core::chemistry::ccd::{CcdLibrary, ComponentId};
use std::collections::BTreeMap;
use std::io::Read as _;
use std::sync::Arc;

/// File extension of session files.
pub const EXTENSION: &str = "smorg";
/// Bump when older builds can no longer read new files; additions rely on `#[serde(default)]`.
const FORMAT_VERSION: u32 = 1;
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// One saved structure and its analysis.
#[derive(Serialize, Deserialize)]
pub struct Session {
    pub format_version: u32,
    /// Version of the app that wrote the file (informational).
    pub app_version: String,
    pub title: String,
    #[serde(default)]
    pub analysis: AnalysisParams,
    #[serde(default)]
    pub interfaces: Vec<InterfacePartition>,
    #[serde(default)]
    pub active_interface: Option<usize>,
    /// `None` (older files) keeps the defaults a fresh load picks.
    #[serde(default)]
    pub presentation: Option<SessionPresentation>,
    #[serde(default)]
    pub view: SessionView,
    /// The CCD definition (verbatim `data_` block) of every component the structure uses that
    /// was known when saved. They take precedence over the app's own on open, so the session
    /// reopens with exactly the chemistry it was saved with, offline and in the browser too.
    #[serde(default)]
    pub components: BTreeMap<ComponentId, String>,
    /// Last, so the recipe above stays readable at the top of the file.
    pub structure: SessionStructure,
}

/// The structure file, decompressed to text.
#[derive(Serialize, Deserialize)]
pub struct SessionStructure {
    /// Original file name (without `.gz`); it selects the format when parsed.
    pub file_name: String,
    pub text: String,
}

/// A dataset's presentation settings: its own copies of parameter groups, tuned in the popovers
/// without touching the analysis.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct SessionPresentation {
    pub surface_preset: GeodesicPreset,
    pub surface: SurfaceParams,
    pub culling: SurfaceCulling,
    pub interface_mesh: InterfaceMeshParams,
    pub cavities: CavityParams,
    pub contour: ContourParams,
}

impl SessionPresentation {
    fn capture(ds: &ViewerDataset) -> Self {
        Self {
            surface_preset: ds.draw_preset,
            surface: ds.draw_mesh.clone(),
            culling: ds.culling,
            interface_mesh: ds.draw_interface_mesh.clone(),
            cavities: ds.draw_cavities.clone(),
            contour: ds.draw_contour.clone(),
        }
    }

    /// Installs the settings on a freshly loaded `ds`, remeshing whatever they change (as the
    /// popovers do, only the active interface's sheet, cavities and contours).
    pub fn apply(self, ds: &mut ViewerDataset) {
        if (self.surface_preset, &self.surface) != (ds.draw_preset, &ds.draw_mesh) {
            ds.draw_preset = self.surface_preset;
            ds.draw_mesh = self.surface;
            ds.recompute_draw_surfaces();
        }
        ds.culling = self.culling;
        // Contours follow the sheet, so the sheet goes first.
        if self.interface_mesh != ds.draw_interface_mesh {
            ds.draw_interface_mesh = self.interface_mesh;
            ds.recompute_active_interface_sheet();
        }
        if self.cavities != ds.draw_cavities {
            ds.draw_cavities = self.cavities;
            ds.recompute_active_interface_cavities();
        }
        if self.contour != ds.draw_contour {
            ds.draw_contour = self.contour;
            ds.recompute_active_interface_contours();
        }
    }
}

/// The tab shown, each tab's camera, and Sandwich's label styling.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
#[serde(default)]
pub struct SessionView {
    pub tab: WorkspaceTab,
    pub slice_camera: CameraState,
    pub cartography_camera: CameraState,
    pub garnish_camera: CameraState,
    /// Garnish shows Slice's camera instead of its own.
    pub garnish_syncs_with_slice: bool,
    /// `None` (older files) leaves the current labels alone.
    #[serde(default)]
    pub sandwich_labels: Option<SandwichLabels>,
}

/// Sandwich's label text and styling.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct SandwichLabels {
    pub atoms: LabelBuilder,
    pub territories: LabelBuilder,
}

impl Default for SessionView {
    fn default() -> Self {
        let state = UiState::default();
        Self::capture(&state)
    }
}

impl SessionView {
    fn capture(state: &UiState) -> Self {
        Self {
            tab: state.active_tab,
            slice_camera: state.slice.camera.clone(),
            cartography_camera: state.cartography.camera.clone(),
            garnish_camera: state.garnish.camera.clone(),
            garnish_syncs_with_slice: state.garnish.sync_with_slice,
            sandwich_labels: Some(SandwichLabels {
                atoms: state.cartography.atoms.labels.clone(),
                territories: state.cartography.territories.labels.clone(),
            }),
        }
    }

    pub fn restore(self, state: &mut UiState) {
        // In-flight tweens would otherwise carry on and move the restored cameras.
        state.slice.finish_animations();
        state.cartography.finish_animations();
        state.garnish.finish_animations();
        state.slice.camera = self.slice_camera;
        state.cartography.camera = self.cartography_camera;
        state.garnish.camera = self.garnish_camera;
        state.garnish.sync_with_slice = self.garnish_syncs_with_slice;
        if let Some(labels) = self.sandwich_labels {
            state.cartography.atoms.labels = labels.atoms;
            state.cartography.territories.labels = labels.territories;
        }
        state.switch_tab(self.tab);
    }
}

impl Session {
    /// Snapshots `ds`'s source file and interface definitions, and the view in `state`.
    pub fn capture(ds: &ViewerDataset, state: &UiState) -> Result<Self, String> {
        let text = decode_structure_text(&ds.source.name, &ds.source.read()?)?;
        let interfaces = ds
            .interfaces
            .iter()
            .map(|iface| {
                // Membership is re-derived from the rules on open.
                let mut partition = iface.partition.clone();
                partition.side_a_atoms.clear();
                partition.side_b_atoms.clear();
                partition
            })
            .collect();
        Ok(Self {
            format_version: FORMAT_VERSION,
            app_version: env!("CARGO_PKG_VERSION").to_owned(),
            title: ds.title.clone(),
            analysis: ds.analysis_params().clone(),
            interfaces,
            active_interface: ds.active_interface,
            presentation: Some(SessionPresentation::capture(ds)),
            view: SessionView::capture(state),
            components: ds.components.iter().map(|(id, block)| (id.clone(), block.to_owned())).collect(),
            structure: SessionStructure { file_name: strip_gz(&ds.source.name).to_owned(), text },
        })
    }

    pub fn encode(&self) -> Result<Vec<u8>, String> {
        let mut gz = GzEncoder::new(Vec::new(), Compression::default());
        serde_json::to_writer_pretty(&mut gz, self).map_err(|e| format!("Failed to write session: {e}"))?;
        gz.finish().map_err(|e| format!("Failed to compress session: {e}"))
    }

    /// Parses a session file (gzipped or plain JSON), rejecting one from a newer format.
    pub fn decode(name: &str, bytes: &[u8]) -> Result<Self, String> {
        let mut json = Vec::new();
        let bytes = if bytes.starts_with(&GZIP_MAGIC) {
            MultiGzDecoder::new(bytes).read_to_end(&mut json).map_err(|e| format!("Failed to decompress {name}: {e}"))?;
            &json[..]
        } else {
            bytes
        };
        let session: Self =
            serde_json::from_slice(bytes).map_err(|e| format!("{name} is not a valid session file: {e}"))?;
        if session.format_version > FORMAT_VERSION {
            return Err(format!(
                "{name} was saved by a newer SmörgåsProt (session format {}); please update to open it.",
                session.format_version
            ));
        }
        Ok(session)
    }

    /// The embedded definitions as a library (take before [`Self::into_spec`]).
    pub fn take_components(&mut self) -> CcdLibrary {
        let mut library = CcdLibrary::new();
        for block in std::mem::take(&mut self.components).values() {
            // A block that doesn't read is left out; the app then provides the component itself.
            let _ = library.add_bytes("session", block.as_bytes());
        }
        library
    }

    /// What to load, and the analysis parameters it was saved with (take `view` first).
    pub fn into_spec(self) -> (DatasetSpec, AnalysisParams) {
        let SessionStructure { file_name, text } = self.structure;
        let spec = DatasetSpec {
            id: file_stem(&file_name).to_owned(),
            title: self.title,
            file: InputFile::from_bytes(file_name, Arc::from(text.into_bytes())),
            partitions: self.interfaces,
        };
        (spec, self.analysis)
    }
}

pub fn apply(action: SessionAction, workspace: &Workspace, state: &mut UiState) {
    match action {
        SessionAction::Save => {
            if let Some(ds) = workspace.active() {
                save(ds, state);
            }
        }
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn save(ds: &ViewerDataset, state: &mut UiState) {
    let Some(path) = crate::platform::files::dialogs::pick_session_save(&default_file_name(ds)) else { return };
    let written = Session::capture(ds, state).and_then(|s| s.encode()).and_then(|bytes| {
        std::fs::write(&path, bytes).map_err(|e| format!("Failed to write {}: {e}", path.display()))
    });
    match written {
        Ok(()) => state.console.success(format!("Saved session to {}", path.display())),
        Err(e) => state.console.error(e),
    }
}

/// Browsers have no save dialog, so the session downloads under its default name.
#[cfg(target_arch = "wasm32")]
fn save(ds: &ViewerDataset, state: &mut UiState) {
    let name = default_file_name(ds);
    match Session::capture(ds, state).and_then(|s| s.encode()).and_then(|bytes| download(&name, &bytes)) {
        Ok(()) => state.console.success(format!("Downloaded session {name}")),
        Err(e) => state.console.error(e),
    }
}

#[cfg(target_arch = "wasm32")]
fn download(name: &str, bytes: &[u8]) -> Result<(), String> {
    use eframe::wasm_bindgen::JsCast as _;
    let fail = |e: eframe::wasm_bindgen::JsValue| format!("Couldn't download {name}: {e:?}");
    let parts = js_sys::Array::of1(&js_sys::Uint8Array::from(bytes));
    let options = web_sys::BlobPropertyBag::new();
    options.set_type("application/gzip");
    let blob = web_sys::Blob::new_with_u8_array_sequence_and_options(&parts, &options).map_err(fail)?;
    let url = web_sys::Url::create_object_url_with_blob(&blob).map_err(fail)?;
    let document = web_sys::window().and_then(|w| w.document()).ok_or("Couldn't download: no document")?;
    let anchor: web_sys::HtmlAnchorElement =
        document.create_element("a").map_err(fail)?.dyn_into().map_err(|_| "Couldn't download: no anchor")?;
    anchor.set_href(&url);
    anchor.set_download(name);
    anchor.click();
    web_sys::Url::revoke_object_url(&url).map_err(fail)
}

fn default_file_name(ds: &ViewerDataset) -> String {
    format!("{}.{EXTENSION}", file_stem(&ds.source.name))
}

fn strip_gz(name: &str) -> &str {
    name.strip_suffix(".gz").or_else(|| name.strip_suffix(".GZ")).unwrap_or(name)
}

/// `name` without `.gz` and its extension.
fn file_stem(name: &str) -> &str {
    let name = strip_gz(name);
    name.rsplit_once('.').map_or(name, |(stem, _)| stem)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn session(format_version: u32) -> Session {
        Session {
            format_version,
            app_version: "0.0.0".to_owned(),
            title: "t".to_owned(),
            analysis: AnalysisParams::default(),
            interfaces: vec![InterfacePartition::new("E–F", "Chain E", vec!["E".into()], "Chain F", vec!["F".into()])],
            active_interface: Some(0),
            presentation: None,
            view: SessionView { tab: WorkspaceTab::Garnish, garnish_syncs_with_slice: false, ..SessionView::default() },
            components: BTreeMap::from([(ComponentId::new("HOH"), "data_HOH\n_chem_comp.id HOH\n".to_owned())]),
            structure: SessionStructure { file_name: "x.cif".to_owned(), text: "data_x\n".to_owned() },
        }
    }

    #[test]
    fn encode_then_decode_round_trips() {
        let bytes = session(FORMAT_VERSION).encode().unwrap();
        assert!(bytes.starts_with(&GZIP_MAGIC));
        let back = Session::decode("x.smorg", &bytes).unwrap();
        assert_eq!(back.interfaces, session(FORMAT_VERSION).interfaces);
        assert_eq!(back.structure.text, "data_x\n");
        assert_eq!(back.active_interface, Some(0));
        assert_eq!(back.view, session(FORMAT_VERSION).view);
        let mut back = back;
        let components = back.take_components();
        assert_eq!(components.block_text(&ComponentId::new("HOH")), Some("data_HOH\n_chem_comp.id HOH\n"));
    }

    #[test]
    fn label_styles_round_trip_and_older_views_leave_them_alone() {
        let mut state = UiState::default();
        state.cartography.atoms.labels.style.size_scale = 2.0;
        state.cartography.atoms.labels.style.pill = true;
        let view = SessionView::capture(&state);
        let json = serde_json::to_string(&view).unwrap();
        let back: SessionView = serde_json::from_str(&json).unwrap();
        assert_eq!(back.sandwich_labels.as_ref().unwrap().atoms.style.size_scale, 2.0);

        let older: SessionView = serde_json::from_str(r#"{"tab": "Slice"}"#).unwrap();
        assert!(older.sandwich_labels.is_none());
    }

    #[test]
    fn newer_formats_are_rejected() {
        let bytes = session(FORMAT_VERSION + 1).encode().unwrap();
        assert!(Session::decode("x.smorg", &bytes).is_err());
    }

    #[test]
    fn file_stems_drop_gz_and_extension() {
        assert_eq!(file_stem("13AJ.cif.gz"), "13AJ");
        assert_eq!(file_stem("model.pdb"), "model");
        assert_eq!(strip_gz("13AJ.cif.gz"), "13AJ.cif");
    }
}
