//! File input/output: native dialogs (via `rfd`), drag-and-drop, and file-type detection.
//! Dropped files carry a path natively and raw bytes on the web; [`InputFile`] hides the difference.

use smorgasprot_core::structure::StructureFormat;
use std::sync::Arc;

/// What a file contains, judged by its name.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum FileKind {
    Structure,
    Session,
    Unknown,
}

/// A file chosen by the user, by path (native) or by content (web drops).
#[derive(Clone, Debug, PartialEq)]
pub struct InputFile {
    pub name: String,
    pub path: Option<String>,
    pub bytes: Option<Arc<[u8]>>,
}

impl InputFile {
    pub fn from_path(path: impl Into<String>) -> Self {
        let path = path.into();
        let name = std::path::Path::new(&path).file_name().map_or_else(|| path.clone(), |n| n.to_string_lossy().into_owned());
        Self { name, path: Some(path), bytes: None }
    }

    pub fn from_bytes(name: impl Into<String>, bytes: Arc<[u8]>) -> Self {
        Self { name: name.into(), path: None, bytes: Some(bytes) }
    }

    /// The path when there is one, else the file name; for messages and dataset ids.
    pub fn display_name(&self) -> &str {
        self.path.as_deref().unwrap_or(&self.name)
    }

    pub fn kind(&self) -> FileKind {
        let lower = self.name.to_ascii_lowercase();
        if lower.rsplit_once('.').is_some_and(|(_, ext)| ext == crate::session::EXTENSION) {
            FileKind::Session
        } else if StructureFormat::from_file_name(&lower).is_some() {
            FileKind::Structure
        } else {
            FileKind::Unknown
        }
    }

    /// Returns the file contents, reading from disk if needed (call off the UI thread).
    pub fn read(&self) -> Result<Arc<[u8]>, String> {
        if let Some(bytes) = &self.bytes {
            return Ok(bytes.clone());
        }
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(path) = &self.path {
            return std::fs::read(path).map(Arc::from).map_err(|e| format!("Failed to read {path}: {e}"));
        }
        Err(format!("{} has no readable contents", self.name))
    }
}

/// Takes files dropped onto the window this frame.
pub fn take_dropped(ctx: &egui::Context) -> Vec<InputFile> {
    ctx.input_mut(|i| std::mem::take(&mut i.raw.dropped_files))
        .into_iter()
        .map(|f| {
            let path = f.path.as_ref().map(|p| p.to_string_lossy().into_owned());
            let name = match (&path, f.name.is_empty()) {
                (Some(p), true) => InputFile::from_path(p.clone()).name,
                _ => f.name,
            };
            InputFile { name, path, bytes: f.bytes }
        })
        .collect()
}

/// True while files are dragged over the window (for the drop overlay).
pub fn is_hovering_files(ctx: &egui::Context) -> bool {
    ctx.input(|i| !i.raw.hovered_files.is_empty())
}

/// Extensions offered by structure file pickers (`gz` because filters match only the last one).
pub const STRUCTURE_EXTENSIONS: &[&str] = &["pdb", "pdb1", "ent", "cif", "mmcif", "gz"];

/// Extensions of every file the Open picker accepts: structures and sessions.
pub fn openable_extensions() -> Vec<&'static str> {
    STRUCTURE_EXTENSIONS.iter().copied().chain([crate::session::EXTENSION]).collect()
}

/// Native file dialogs; they block the UI thread while open, which is acceptable for modal pickers.
#[cfg(not(target_arch = "wasm32"))]
pub mod dialogs {
    use super::{InputFile, STRUCTURE_EXTENSIONS, openable_extensions};
    use crate::session::EXTENSION as SESSION_EXTENSION;
    use std::path::PathBuf;

    /// Picks a structure or session file.
    pub fn pick_openable() -> Option<InputFile> {
        rfd::FileDialog::new()
            .set_title("Open")
            .add_filter("Structures and sessions", &openable_extensions())
            .add_filter("PDB / mmCIF", STRUCTURE_EXTENSIONS)
            .add_filter("SmörgåsProt session", &[SESSION_EXTENSION])
            .add_filter("All files", &["*"])
            .pick_file()
            .map(|p| InputFile::from_path(p.to_string_lossy().into_owned()))
    }

    pub fn pick_session_save(default_name: &str) -> Option<PathBuf> {
        rfd::FileDialog::new()
            .set_title("Save Session")
            .add_filter("SmörgåsProt session", &[SESSION_EXTENSION])
            .set_file_name(default_name)
            .save_file()
    }

    pub fn pick_html_save() -> Option<PathBuf> {
        rfd::FileDialog::new()
            .set_title("Export HTML Report")
            .add_filter("HTML", &["html"])
            .set_file_name("viewer.html")
            .save_file()
    }

    pub fn pick_png_save(default_name: &str) -> Option<PathBuf> {
        rfd::FileDialog::new()
            .set_title("Export Viewport PNG")
            .add_filter("PNG image", &["png"])
            .set_file_name(default_name)
            .save_file()
    }
}
