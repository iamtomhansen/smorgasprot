//! Bottom status bar: the newest console message, or a one-line summary of the active dataset.

use crate::action::{Action, JobAction};
use crate::console::Severity;
use crate::dataset::ViewerDataset;
use crate::icons::{Icon, IconButton};
use crate::jobs::RunningJob;
use crate::state::UiState;
use crate::style::ChromePalette;
use egui::{Align, Color32, Layout, Ui};

/// Renders the status bar. Running jobs (oldest first) take priority over the console banner, and
/// the oldest can be cancelled.
pub fn show(
    ui: &mut Ui,
    ds: Option<&ViewerDataset>,
    running: &[RunningJob<'_>],
    state: &mut UiState,
    actions: &mut Vec<Action>,
) {
    let chrome = state.palette.chrome.clone();
    let lifetime_s = state.view_params.status.lifetime_s;
    ui.horizontal(|ui| {
        let console_button = IconButton::new(Icon::Console, "Console").selected(state.panels.console);
        if ui.add(console_button).on_hover_text("Show or hide the message console").clicked() {
            state.panels.console = !state.panels.console;
        }
        ui.separator();
        if let Some(job) = running.first() {
            ui.spinner();
            ui.colored_label(chrome.accent, job.label);
            if running.len() > 1 {
                ui.weak(format!("(+{} more)", running.len() - 1));
            }
            if ui.small_button("Cancel").on_hover_text("Stop this job and discard its result").clicked() {
                actions.push(Action::Jobs(JobAction::Cancel(job.id)));
            }
        } else if let Some(entry) = state.console.banner(lifetime_s) {
            // One line keeps the bar's height; the full text is on hover and in the console.
            let first_line = entry.text.lines().next().unwrap_or_default();
            ui.colored_label(severity_color(entry.severity, &chrome), first_line).on_hover_text(&entry.text);
            if ui.small_button("×").on_hover_text("Dismiss message").clicked() {
                state.console.dismiss_banner();
            }
        } else if let Some(ds) = ds {
            if let Some(iface) = ds.active_interface() {
                ui.label(format!(
                    "Active Complex: {} | {} Nodes | {} Cross-Contacts | Tangent Plane Hinge: {:.1} Å",
                    ds.id,
                    iface.map.nodes.len(),
                    ds.cross_contact_count(),
                    iface.map.hinge_u(),
                ));
            } else {
                let total_atoms: usize = ds.chains.iter().map(|c| c.atom_count).sum();
                ui.label(format!(
                    "Active Complex: {} (Bare Complex) | {} Chains | {} Heavy Atoms",
                    ds.id,
                    ds.chains.len(),
                    total_atoms,
                ));
            }
        }
        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
            ui.weak("Orbit: Left Drag • Pan: Shift+Left / Right Drag • Zoom: Scroll / Pinch • Click gizmo to snap");
        });
    });
}

/// Text color for a console message of `severity`.
pub fn severity_color(severity: Severity, chrome: &ChromePalette) -> Color32 {
    match severity {
        Severity::Info => chrome.accent,
        Severity::Success => chrome.success,
        Severity::Warning => chrome.warning,
        Severity::Error => chrome.error,
    }
}
