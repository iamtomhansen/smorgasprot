//! Jobs: work whose result arrives on a later frame. The queue tracks what is in flight (for the
//! status bar), lets the user cancel it, and hands finished results to the app.
//!
//! How a job runs is up to its starter. [`JobQueue::spawn`] runs CPU work on a thread natively;
//! wasm has no threads, so it runs on the UI thread once a frame showing its label (and the busy
//! overlay) has painted, since the page is frozen until it finishes. [`JobQueue::spawn_with`] completes whenever something external
//! does (a download, a browser file picker). Either way the result comes back through a channel.
//!
//! Cancellation is cooperative: [`JobQueue::cancel`] drops the job at once, discarding any later
//! result, and flags its [`CancelToken`] so the work can stop at its next checkpoint.

use crate::action::JobAction;
use crate::ccd::ComponentDownloads;
use crate::console::Console;
use crate::dataset::{InterfaceTarget, InterfaceViewData, ViewerDataset};
use crate::platform::files::InputFile;
use crate::session::SessionView;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, Sender, TryRecvError};
use std::time::Duration;

/// Result of a finished job, applied by the app.
pub enum JobOutput {
    /// A newly opened structure, how long the load took, and the view to restore (sessions).
    Opened { datasets: Vec<ViewerDataset>, elapsed: Duration, view: Option<SessionView> },
    /// A computed interface for the dataset with instance id `dataset`, and how long it took.
    InterfaceBuilt { dataset: u64, target: InterfaceTarget, interface: Box<InterfaceViewData>, elapsed: Duration },
    /// A file ready to load: chosen in the browser's picker (`None` if dismissed) or downloaded.
    /// `warning` notes anything that went wrong on the way without stopping the load.
    Received { file: Option<InputFile>, warning: Option<String> },
    /// Chemical component definitions downloaded for the dataset with instance id `dataset`.
    Components { dataset: u64, downloads: ComponentDownloads },
    /// The whole CCD saved into the definition folder `dir`: how many components, and how long
    /// it took.
    DictionaryInstalled { components: usize, dir: std::path::PathBuf, elapsed: Duration },
}

/// A unit of background work; `Err` carries a user-facing message.
pub type JobResult = Result<JobOutput, String>;

/// Identifies a job for cancellation.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct JobId(u64);

/// What a job does, so related jobs can be cancelled together.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum JobKind {
    /// Loading a structure; only one structure is open at a time, so a new load replaces any other.
    Load,
    /// Computing an interface for an open dataset.
    Interface,
    /// Waiting on a file picker.
    Pick,
    /// Downloading chemical component definitions for an opened structure.
    Components,
    /// Downloading the whole Chemical Component Dictionary.
    Dictionary,
}

/// Set when the user cancels; work checks it between stages.
#[derive(Clone, Debug, Default)]
pub struct CancelToken(Arc<AtomicBool>);

impl CancelToken {
    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::Relaxed)
    }

    /// `Err` once cancelled, for `?` at checkpoints; the message is never shown, since a cancelled
    /// job's result is discarded.
    pub fn check(&self) -> Result<(), String> {
        if self.is_cancelled() { Err("cancelled".to_owned()) } else { Ok(()) }
    }

    fn cancel(&self) {
        self.0.store(true, Ordering::Relaxed);
    }
}

/// Delivers a [`JobQueue::spawn_with`] job's result, from any thread or callback, and wakes the UI.
pub struct Completer {
    tx: Sender<JobResult>,
    ctx: egui::Context,
    pub cancel: CancelToken,
}

impl Completer {
    pub fn finish(self, result: JobResult) {
        // The receiver is gone if the job was cancelled or the app closed; nothing to do then.
        let _ = self.tx.send(result);
        self.ctx.request_repaint();
    }
}

struct Job {
    id: JobId,
    kind: JobKind,
    label: String,
    cancel: CancelToken,
    rx: Receiver<JobResult>,
    /// wasm CPU work waiting to run, and whether a frame has been laid out since it was queued.
    #[cfg(target_arch = "wasm32")]
    deferred: Option<(Box<dyn FnOnce() -> JobResult>, Completer)>,
    #[cfg(target_arch = "wasm32")]
    shown: bool,
}

/// A job in flight, as shown in the status bar.
pub struct RunningJob<'a> {
    pub id: JobId,
    pub label: &'a str,
}

/// Jobs in flight; poll once per frame.
#[derive(Default)]
pub struct JobQueue {
    jobs: Vec<Job>,
    next_id: u64,
}

impl JobQueue {
    /// Runs CPU-bound `work` off the UI where possible; `label` shows while it runs.
    pub fn spawn(
        &mut self,
        ctx: &egui::Context,
        kind: JobKind,
        label: impl Into<String>,
        work: impl FnOnce(&CancelToken) -> JobResult + Send + 'static,
    ) -> JobId {
        let (job, completer) = self.prepare(ctx, kind, label.into());
        let id = job.id;
        #[cfg(not(target_arch = "wasm32"))]
        {
            std::thread::spawn(move || {
                let result = work(&completer.cancel);
                completer.finish(result);
            });
            self.jobs.push(job);
        }
        #[cfg(target_arch = "wasm32")]
        {
            let mut job = job;
            let cancel = completer.cancel.clone();
            job.deferred = Some((Box::new(move || work(&cancel)), completer));
            ctx.request_repaint();
            self.jobs.push(job);
        }
        id
    }

    /// Starts a job that `start` completes later through its [`Completer`] (e.g. from a network
    /// callback); `label` shows until then.
    pub fn spawn_with(
        &mut self,
        ctx: &egui::Context,
        kind: JobKind,
        label: impl Into<String>,
        start: impl FnOnce(Completer),
    ) -> JobId {
        let (job, completer) = self.prepare(ctx, kind, label.into());
        let id = job.id;
        self.jobs.push(job);
        start(completer);
        id
    }

    fn prepare(&mut self, ctx: &egui::Context, kind: JobKind, label: String) -> (Job, Completer) {
        let id = JobId(self.next_id);
        self.next_id += 1;
        let (tx, rx) = std::sync::mpsc::channel();
        let cancel = CancelToken::default();
        let job = Job {
            id,
            kind,
            label,
            cancel: cancel.clone(),
            rx,
            #[cfg(target_arch = "wasm32")]
            deferred: None,
            #[cfg(target_arch = "wasm32")]
            shown: false,
        };
        (job, Completer { tx, ctx: ctx.clone(), cancel })
    }

    pub fn apply(&mut self, action: JobAction, console: &mut Console) {
        match action {
            JobAction::Cancel(id) => {
                if let Some(label) = self.cancel(id) {
                    console.info(format!("Cancelled: {label}"));
                }
            }
        }
    }

    /// Cancels job `id`, returning its label if it was still running.
    pub fn cancel(&mut self, id: JobId) -> Option<String> {
        let index = self.jobs.iter().position(|j| j.id == id)?;
        let job = self.jobs.remove(index);
        job.cancel.cancel();
        Some(job.label)
    }

    /// Cancels every running job of `kind`.
    pub fn cancel_kind(&mut self, kind: JobKind) {
        self.jobs.retain(|job| {
            if job.kind == kind {
                job.cancel.cancel();
            }
            job.kind != kind
        });
    }

    /// Removes and returns every finished job's result.
    pub fn poll(&mut self) -> Vec<JobResult> {
        let mut done = Vec::new();
        self.jobs.retain_mut(|job| match job.try_take() {
            Some(result) => {
                done.push(result);
                false
            }
            None => true,
        });
        done
    }

    /// Jobs still running, oldest first.
    pub fn running(&self) -> impl Iterator<Item = RunningJob<'_>> {
        self.jobs.iter().map(|j| RunningJob { id: j.id, label: &j.label })
    }

    pub fn is_busy(&self) -> bool {
        !self.jobs.is_empty()
    }

    /// The label of the job that will freeze the page when it runs, if one is queued (wasm runs
    /// CPU work on the UI thread).
    #[cfg(target_arch = "wasm32")]
    pub fn blocking_label(&self) -> Option<&str> {
        self.jobs.iter().find(|j| j.deferred.is_some()).map(|j| j.label.as_str())
    }
}

impl Job {
    fn try_take(&mut self) -> Option<JobResult> {
        #[cfg(target_arch = "wasm32")]
        if self.deferred.is_some() {
            // The first poll lets a frame paint the label; the next runs the work (see `spawn`).
            if !self.shown {
                self.shown = true;
                if let Some((_, completer)) = &self.deferred {
                    completer.ctx.request_repaint();
                }
                return None;
            }
            if let Some((work, completer)) = self.deferred.take() {
                completer.finish(work());
            }
        }
        match self.rx.try_recv() {
            Ok(result) => Some(result),
            Err(TryRecvError::Empty) => None,
            // A panicking worker drops its sender without sending.
            Err(TryRecvError::Disconnected) => Some(Err(format!("{} failed unexpectedly", self.label))),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn opened() -> JobResult {
        Ok(JobOutput::Opened { datasets: Vec::new(), elapsed: Duration::ZERO, view: None })
    }

    fn wait_for(queue: &mut JobQueue) -> Vec<JobResult> {
        for _ in 0..200 {
            let done = queue.poll();
            if !done.is_empty() {
                return done;
            }
            std::thread::sleep(Duration::from_millis(5));
        }
        Vec::new()
    }

    #[test]
    fn spawned_work_completes() {
        let ctx = egui::Context::default();
        let mut queue = JobQueue::default();
        queue.spawn(&ctx, JobKind::Load, "work", |_| opened());
        assert_eq!(wait_for(&mut queue).len(), 1);
        assert!(!queue.is_busy());
    }

    #[test]
    fn cancelling_discards_the_result_and_signals_the_work() {
        let ctx = egui::Context::default();
        let mut queue = JobQueue::default();
        let (seen_tx, seen_rx) = std::sync::mpsc::channel();
        let id = queue.spawn(&ctx, JobKind::Load, "slow", move |cancel| {
            while !cancel.is_cancelled() {
                std::thread::sleep(Duration::from_millis(1));
            }
            seen_tx.send(()).unwrap();
            opened()
        });
        assert_eq!(queue.cancel(id).as_deref(), Some("slow"));
        assert!(!queue.is_busy());
        seen_rx.recv_timeout(Duration::from_secs(2)).expect("work saw the cancellation");
        assert!(queue.poll().is_empty());
    }

    #[test]
    fn spawn_with_completes_from_a_callback() {
        let ctx = egui::Context::default();
        let mut queue = JobQueue::default();
        let mut stash = None;
        queue.spawn_with(&ctx, JobKind::Load, "external", |completer| stash = Some(completer));
        assert!(queue.poll().is_empty());
        stash.unwrap().finish(opened());
        assert_eq!(queue.poll().len(), 1);
    }

    #[test]
    fn cancel_kind_clears_matching_jobs() {
        let ctx = egui::Context::default();
        let mut queue = JobQueue::default();
        queue.spawn_with(&ctx, JobKind::Load, "a", |_| {});
        queue.spawn_with(&ctx, JobKind::Load, "b", |_| {});
        queue.cancel_kind(JobKind::Load);
        assert!(!queue.is_busy());
    }
}
