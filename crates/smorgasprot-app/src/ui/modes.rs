//! Workspace mode registry and single dispatch contract (`left_panel`, `central_view`, `right_panel`).
//!
//! Adding a new workspace (e.g. `Assemble`, `Raw`) requires only adding a [`WorkspaceTab`] variant
//! and a mode module here — `app.rs`, `top_bar.rs`, `viewport.rs`, and `ui/kit/` stay untouched.

mod cartography;
mod garnish;
mod slice;

use crate::action::Action;
use crate::dataset::ViewerDataset;
use crate::render::GpuSurfaceRenderer;
use crate::state::{RenderingSettings, UiState, WorkspaceTab};
use egui::{ScrollArea, Ui};

/// Ordered list of workspace tabs displayed in the top bar.
pub const ALL_TABS: [WorkspaceTab; 3] = [
    WorkspaceTab::Slice,
    WorkspaceTab::Cartography,
    WorkspaceTab::Garnish,
];

/// Display label for a workspace tab in the top bar.
pub fn tab_label(tab: WorkspaceTab) -> &'static str {
    match tab {
        WorkspaceTab::Slice => slice::TAB_LABEL,
        WorkspaceTab::Cartography => cartography::TAB_LABEL,
        WorkspaceTab::Garnish => garnish::TAB_LABEL,
    }
}

/// Shared mutable context passed into a workspace mode's panels and central view.
pub struct ModeCtx<'a> {
    pub ds: &'a mut ViewerDataset,
    pub state: &'a mut UiState,
    pub rendering: &'a RenderingSettings,
    pub gpu: Option<&'a mut GpuSurfaceRenderer>,
    pub actions: &'a mut Vec<Action>,
}

/// Left-hand controls dock for the active workspace mode.
pub fn left_panel(ui: &mut Ui, ctx: &mut ModeCtx<'_>) {
    ScrollArea::vertical().show(ui, |ui| match ctx.state.active_tab {
        WorkspaceTab::Slice => slice::left_panel(ui, ctx.ds, ctx.state, ctx.actions),
        WorkspaceTab::Cartography => cartography::left_panel(ui, ctx.ds, ctx.state),
        WorkspaceTab::Garnish => garnish::left_panel(ui, ctx.ds, ctx.state),
    });
}

/// Central workspace view (3D viewport canvas for 3D modes, or custom 2D/table view for data modes).
pub fn central_view(ui: &mut Ui, ctx: &mut ModeCtx<'_>) {
    match ctx.state.active_tab {
        WorkspaceTab::Slice => slice::central_view(ui, ctx.ds, ctx.state, ctx.rendering, ctx.gpu.as_deref_mut()),
        WorkspaceTab::Cartography => {
            cartography::central_view(ui, ctx.ds, ctx.state, ctx.rendering, ctx.gpu.as_deref_mut())
        }
        WorkspaceTab::Garnish => garnish::central_view(ui, ctx.ds, ctx.state, ctx.rendering, ctx.gpu.as_deref_mut()),
    }
}

/// Right-hand inspector / palette dock for the active workspace mode.
pub fn right_panel(ui: &mut Ui, ctx: &mut ModeCtx<'_>) {
    ScrollArea::vertical().id_salt("inspector_scroll").show(ui, |ui| match ctx.state.active_tab {
        WorkspaceTab::Slice => slice::right_panel(ui, ctx.ds, ctx.state),
        WorkspaceTab::Cartography => cartography::right_panel(ui, ctx.ds, ctx.state),
        WorkspaceTab::Garnish => garnish::right_panel(ui, ctx.ds, ctx.state),
    });
}
