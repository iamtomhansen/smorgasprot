//! App-level commands emitted by UI panels and applied once per frame by `SmorgasprotApp`,
//! grouped by the domain whose module handles them.

use crate::platform::fetch::PdbId;
use crate::dataset::InterfaceTarget;
use crate::platform::files::InputFile;
use crate::jobs::JobId;
use smorgasprot_core::interface::InterfacePartition;

/// Commands queued by panels during frame layout; the app routes each group to its handler.
#[derive(Clone, Debug, PartialEq)]
pub enum Action {
    /// Handled by [`crate::workspace::Workspace::apply`].
    Workspace(WorkspaceAction),
    /// Handled by [`crate::workspace::Workspace::build_interface`].
    Interface(InterfaceAction),
    /// Handled by [`crate::loader::apply`].
    Load(LoadAction),
    /// Handled by [`crate::export::Exporter::apply`].
    Export(ExportAction),
    /// Handled by [`crate::config::apply`].
    Config(ConfigAction),
    /// Handled by [`crate::jobs::JobQueue::apply`].
    Jobs(JobAction),
    /// Handled by [`crate::session::apply`].
    Session(SessionAction),
    /// Handled by [`crate::ccd::CcdStore`].
    Ccd(CcdAction),
}

/// The Chemical Component Dictionary outside memory.
#[derive(Clone, Debug, PartialEq)]
pub enum CcdAction {
    /// Download the whole dictionary into the definition folder (native).
    DownloadDictionary,
}

/// Session files; opening one goes through [`LoadAction`].
#[derive(Clone, Debug, PartialEq)]
pub enum SessionAction {
    /// Save the active dataset as a session file.
    Save,
}

/// Control of running background jobs.
#[derive(Clone, Debug, PartialEq)]
pub enum JobAction {
    /// Stop job `JobId`, discarding its result.
    Cancel(JobId),
}

/// Changes to the set of open datasets.
#[derive(Clone, Debug, PartialEq)]
pub enum WorkspaceAction {
    /// Close the active dataset; closing the last returns to the welcome panel.
    CloseActive,
}

/// Changes to the active dataset's interfaces; builds run as background jobs.
#[derive(Clone, Debug, PartialEq)]
pub enum InterfaceAction {
    /// Compute `partition` and add it as a new interface or replace an existing one.
    Build { target: InterfaceTarget, partition: InterfacePartition },
}

/// Ways of bringing structures in; each load runs as a background job.
#[derive(Clone, Debug, PartialEq)]
pub enum LoadAction {
    /// Open a structure or session file via the native file dialog or the browser's file picker.
    OpenDialog,
    /// Fetch entries from the PDB.
    FetchPdb(Vec<PdbId>),
    /// Load files already in hand (e.g. dropped onto the window, or the bundled example).
    Files(Vec<InputFile>),
}

/// Writing the current view out of the app.
#[derive(Clone, Debug, PartialEq)]
pub enum ExportAction {
    /// Capture and save the active viewport as a PNG image, with a transparent background or the
    /// viewport's own.
    Png { transparent: bool },
}

/// App-wide preferences on disk.
#[derive(Clone, Debug, PartialEq)]
pub enum ConfigAction {
    /// Persist app-wide preferences to the resolved config file.
    Save,
    /// Reload app-wide preferences from disk.
    Reload,
    /// Reset app-wide preferences to compiled defaults and overwrite the config file.
    Reset,
}
