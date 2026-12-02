//! The open datasets and which one is active. A container of `ViewerDataset`s, not a second model
//! of one.

use std::time::Duration;

use crate::action::{InterfaceAction, WorkspaceAction};
use crate::console::Console;
use crate::dataset::{InterfaceTarget, InterfaceViewData, ViewerDataset};
use crate::jobs::{JobKind, JobOutput, JobQueue};
use crate::session::SessionView;
use crate::state::{SurfaceCulling, UiState, WorkspaceTab};

#[derive(Default)]
pub struct Workspace {
    datasets: Vec<ViewerDataset>,
    active: usize,
}

impl Workspace {
    pub fn new(datasets: Vec<ViewerDataset>) -> Self {
        Self { datasets, active: 0 }
    }

    pub fn datasets(&self) -> &[ViewerDataset] {
        &self.datasets
    }

    pub fn datasets_mut(&mut self) -> &mut [ViewerDataset] {
        &mut self.datasets
    }

    pub fn active(&self) -> Option<&ViewerDataset> {
        self.datasets.get(self.active)
    }

    pub fn active_mut(&mut self) -> Option<&mut ViewerDataset> {
        self.datasets.get_mut(self.active)
    }

    pub fn apply(&mut self, action: WorkspaceAction, state: &mut UiState) {
        match action {
            WorkspaceAction::CloseActive => {
                if self.active < self.datasets.len() {
                    let closed = self.datasets.remove(self.active);
                    self.active = self.active.min(self.datasets.len().saturating_sub(1));
                    state.selection.clear();
                    state.console.info(format!("Closed {}", closed.title));
                }
            }
        }
    }

    /// Starts an interface build for the active dataset as a background job.
    pub fn build_interface(
        &mut self,
        action: InterfaceAction,
        ctx: &egui::Context,
        jobs: &mut JobQueue,
        console: &mut Console,
    ) {
        let InterfaceAction::Build { target, partition } = action;
        let Some(ds) = self.active() else { return };
        let inputs = match ds.interface_build_inputs() {
            Ok(inputs) => inputs,
            Err(e) => return console.error(e),
        };
        let dataset = ds.instance_id();
        jobs.spawn(ctx, JobKind::Interface, format!("Building {}…", partition.name), move |cancel| {
            cancel.check()?;
            let started = web_time::Instant::now();
            let interface = Box::new(inputs.compute(partition)?);
            Ok(JobOutput::InterfaceBuilt { dataset, target, interface, elapsed: started.elapsed() })
        });
    }

    /// Installs a finished interface build, if its dataset is still open.
    pub fn finish_interface(
        &mut self,
        dataset: u64,
        target: InterfaceTarget,
        interface: InterfaceViewData,
        elapsed: Duration,
        state: &mut UiState,
    ) {
        let Some(ds) = self.datasets.iter_mut().find(|ds| ds.instance_id() == dataset) else {
            return;
        };
        let name = interface.partition.name.clone();
        let edits_existing = matches!(target, InterfaceTarget::Edit(idx) if idx < ds.interfaces.len());
        if target != InterfaceTarget::New && !edits_existing {
            state.console.warning(format!("The interface being edited was removed; added {name} as a new interface."));
        }
        ds.install_interface(target, interface);
        if !edits_existing {
            // A new interface becomes active, so defaults that depend on having one apply now.
            state.garnish.retarget_color_defaults(true);
        }
        state.console.success_after(format!("Built {name}"), elapsed);
    }

    /// Replaces the open datasets with a finished load, restoring a session's `view` if given, and
    /// reports it to the console.
    pub fn open(
        &mut self,
        datasets: Vec<ViewerDataset>,
        elapsed: Duration,
        view: Option<SessionView>,
        state: &mut UiState,
    ) {
        let what = match datasets.as_slice() {
            [one] => one.title.clone(),
            many => format!("{} structures", many.len()),
        };
        self.datasets = datasets;
        self.active = 0;
        state.selection.clear();
        state.switch_tab(WorkspaceTab::Slice);
        if let Some(view) = view {
            view.restore(state);
        }
        let has_interface = self.active().is_some_and(|ds| ds.active_interface().is_some());
        state.garnish.retarget_color_defaults(has_interface);

        // Large structures start at coarser display detail, decided in `ViewerDataset::new`; this
        // only reads it back to phrase the message.
        let detail_note = match self.active() {
            Some(ds) if ds.culling == SurfaceCulling::Backfaces => " (reduced display detail due to size)",
            _ => "",
        };
        state.console.success_after(format!("Loaded {what}{detail_note}"), elapsed);
    }
}

