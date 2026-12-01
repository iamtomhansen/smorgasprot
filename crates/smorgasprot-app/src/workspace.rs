//! The open datasets and which one is active. A container of `ViewerDataset`s, not a second model
//! of one.

use std::time::Duration;

use crate::action::{InterfaceAction, WorkspaceAction};
use crate::console::Console;
use crate::dataset::{InterfaceTarget, InterfaceViewData, ViewerDataset};
use crate::jobs::{JobKind, JobOutput, JobQueue};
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
            let interface = Box::new(inputs.compute(partition)?);
            Ok(JobOutput::InterfaceBuilt { dataset, target, interface })
        });
    }

    /// Installs a finished interface build, if its dataset is still open.
    pub fn finish_interface(
        &mut self,
        dataset: u64,
        target: InterfaceTarget,
        interface: InterfaceViewData,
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
        state.console.success(format!("Built {name}"));
    }

    /// Replaces the open datasets with a finished load, reporting it to the console.
    pub fn open(&mut self, datasets: Vec<ViewerDataset>, elapsed: Duration, state: &mut UiState) {
        let what = match datasets.as_slice() {
            [one] => one.title.clone(),
            many => format!("{} structures", many.len()),
        };
        self.datasets = datasets;
        self.active = 0;
        state.selection.clear();
        state.switch_tab(WorkspaceTab::Slice);
        let has_interface = self.active().is_some_and(|ds| ds.active_interface().is_some());
        state.garnish.retarget_color_defaults(has_interface);

        // Large structures start at coarser display detail, decided in `ViewerDataset::new`; this
        // only reads it back to phrase the message.
        let detail_note = match self.active() {
            Some(ds) if ds.culling == SurfaceCulling::Backfaces => " (reduced display detail due to size)",
            _ => "",
        };
        state.console.success(format!("Loaded {what} in {:.2}s{detail_note}", elapsed.as_secs_f64()));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::files::InputFile;
    use crate::jobs::{CancelToken, JobResult};
    use crate::loader::{DatasetSpec, load};
    use smorgasprot_core::AnalysisParams;
    use smorgasprot_core::interface::InterfacePartition;
    use smorgasprot_core::structure::ChainName;

    fn workspace_with_7jvb() -> Workspace {
        let spec = DatasetSpec::bare(InputFile::from_path("../../examples/7JVB.cif"));
        let loaded = load(&spec, &AnalysisParams::default(), &CancelToken::default()).unwrap();
        Workspace::new(vec![loaded.dataset])
    }

    fn build(target: InterfaceTarget) -> InterfaceAction {
        let partition = InterfacePartition::new(
            "A vs C",
            "Group A",
            vec![ChainName::new("A")],
            "Group B",
            vec![ChainName::new("C")],
        );
        InterfaceAction::Build { target, partition }
    }

    fn wait_for(jobs: &mut JobQueue) -> JobResult {
        for _ in 0..2000 {
            if let Some(result) = jobs.poll().pop() {
                return result;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        panic!("job did not finish");
    }

    fn finish(workspace: &mut Workspace, result: JobResult, state: &mut UiState) {
        match result {
            Ok(JobOutput::InterfaceBuilt { dataset, target, interface }) => {
                workspace.finish_interface(dataset, target, *interface, state);
            }
            Ok(_) => panic!("unexpected job output"),
            Err(e) => panic!("build failed: {e}"),
        }
    }

    #[test]
    fn interface_build_runs_as_a_job_and_installs() {
        let ctx = egui::Context::default();
        let (mut workspace, mut jobs, mut state) = (workspace_with_7jvb(), JobQueue::default(), UiState::default());
        workspace.build_interface(build(InterfaceTarget::New), &ctx, &mut jobs, &mut state.console);
        assert!(jobs.is_busy());
        assert!(workspace.active().unwrap().interfaces.is_empty(), "nothing installs before the job finishes");

        let result = wait_for(&mut jobs);
        finish(&mut workspace, result, &mut state);
        let ds = workspace.active().unwrap();
        assert_eq!(ds.interfaces.len(), 1);
        assert_eq!(ds.active_interface, Some(0));
        assert!(!ds.interfaces[0].map.nodes.is_empty());
    }

    #[test]
    fn build_for_a_closed_dataset_is_ignored() {
        let ctx = egui::Context::default();
        let (mut workspace, mut jobs, mut state) = (workspace_with_7jvb(), JobQueue::default(), UiState::default());
        workspace.build_interface(build(InterfaceTarget::New), &ctx, &mut jobs, &mut state.console);
        workspace.apply(WorkspaceAction::CloseActive, &mut state);
        let result = wait_for(&mut jobs);
        finish(&mut workspace, result, &mut state);
        assert!(workspace.active().is_none());
    }

    #[test]
    fn edit_of_a_removed_interface_is_added_as_new() {
        let ctx = egui::Context::default();
        let (mut workspace, mut jobs, mut state) = (workspace_with_7jvb(), JobQueue::default(), UiState::default());
        workspace.build_interface(build(InterfaceTarget::Edit(3)), &ctx, &mut jobs, &mut state.console);
        let result = wait_for(&mut jobs);
        finish(&mut workspace, result, &mut state);
        assert_eq!(workspace.active().unwrap().interfaces.len(), 1);
        assert!(state.console.entries().iter().any(|e| e.severity == crate::console::Severity::Warning));
    }
}
