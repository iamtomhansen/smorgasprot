//! Principle UI panels: side, top, and bottom surrounding the viewport.

pub mod about;
mod cartography_controls;
#[cfg(target_arch = "wasm32")]
pub mod busy_overlay;
pub mod console;
pub mod drop_overlay;
pub mod fetch_dialog;
mod garnish_controls;
mod inspector;
pub mod preferences;
#[cfg(not(target_arch = "wasm32"))]
pub mod quit_dialog;
pub mod side_dock;
mod slice_controls;
pub mod status_bar;
pub mod top_bar;
pub mod welcome;
mod widgets;

use crate::action::Action;
use crate::dataset::ViewerDataset;
use crate::state::{UiState, WorkspaceTab};
use egui::{ScrollArea, Ui};

/// Left-hand controls for the active workspace tab.
pub fn controls(ui: &mut Ui, ds: &mut ViewerDataset, state: &mut UiState, actions: &mut Vec<Action>) {
    ScrollArea::vertical().show(ui, |ui| match state.active_tab {
        WorkspaceTab::Slice => slice_controls::show(ui, ds, state, actions),
        WorkspaceTab::Cartography => cartography_controls::show(ui, ds, state),
        WorkspaceTab::Garnish => garnish_controls::show(ui, ds, state),
    });
}

/// Right-hand inspector / palette panel, scrollable.
pub fn inspector(ui: &mut Ui, ds: &ViewerDataset, state: &mut UiState) {
    ScrollArea::vertical().id_salt("inspector_scroll").show(ui, |ui| inspector::show(ui, ds, state));
}
