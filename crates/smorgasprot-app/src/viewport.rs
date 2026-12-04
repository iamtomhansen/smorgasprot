//! Reusable 3D viewport canvas: orbit camera input, orientation gizmo, right-click menu,
//! and scene dispatch. Individual workspace modes call [`show_slice`], [`show_cartography`],
//! or [`show_garnish`] from their `central_view` slot; this module does not branch on `WorkspaceTab`.

mod cartography_scene;
mod draw_list;
mod gizmo;
mod grid;
pub mod picking;
mod plane_space;
mod scale_bar;
mod scene_common;
mod slice_scene;

use crate::dataset::ViewerDataset;
use crate::render::GpuSurfaceRenderer;
use crate::state::{RenderingSettings, UiState};
use cartography_scene::Pick;
use egui::{CursorIcon, Painter, PointerButton, Pos2, Rect, Response, Sense, Ui};

struct CanvasFrame<'a> {
    rect: Rect,
    response: Response,
    painter: Painter,
    pointer: Option<Pos2>,
    over_gizmo: bool,
    gizmo_cap: Option<crate::camera::ViewAxis>,
    over_roll_ring: bool,
    show_gizmo: bool,
    _marker: std::marker::PhantomData<&'a ()>,
}

/// Shared 3D canvas scaffold: allocates space, fills backdrop, handles gizmo & camera input,
/// invokes `paint_scene`, then paints the gizmo, hover cursor, and right-click menu.
fn run_canvas(
    ui: &mut Ui,
    state: &mut UiState,
    flat_pan: bool,
    paint_scene: impl FnOnce(&CanvasFrame<'_>, &mut UiState),
) {
    let (rect, response) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
    let painter = ui.painter_at(rect);
    painter.rect_filled(rect, 0.0, state.backdrop());

    // A hidden gizmo takes no input either.
    let show_gizmo = state.view_params.overlays.show_orientation;
    let gizmo_pointer = response.hover_pos().filter(|_| show_gizmo);
    let over_gizmo = gizmo_pointer.is_some_and(|p| gizmo::contains(rect, p));
    let over_roll_ring = gizmo_pointer.is_some_and(|p| gizmo::is_over_roll_ring(rect, p));
    let gizmo_cap = gizmo_pointer.and_then(|p| gizmo::hit_test(rect, state.active_camera(), p));
    let pointer = response.hover_pos();

    // Latch roll-ring dragging so the user can move the mouse freely anywhere once grabbed.
    let roll_id = response.id.with("gizmo_roll_drag");
    let was_rolling = ui.ctx().data_mut(|d| d.get_temp::<bool>(roll_id).unwrap_or(false));
    let mut roll_dragging = was_rolling;
    if show_gizmo && response.drag_started_by(PointerButton::Primary) && over_roll_ring {
        roll_dragging = true;
    } else if !response.dragged_by(PointerButton::Primary) {
        roll_dragging = false;
    }
    ui.ctx().data_mut(|d| d.insert_temp(roll_id, roll_dragging));

    let free_camera = state.view_params.navigation.free_camera;

    // Gizmo roll ring or caps take precedence over main orbit navigation.
    if roll_dragging {
        if let Some(p) = ui.input(|i| i.pointer.interact_pos()) {
            gizmo::handle_roll_drag(rect, state.active_camera_mut(), p, response.drag_delta());
        }
    } else {
        if was_rolling && free_camera {
            state.active_camera_mut().bake_orientation();
        }
        if response.double_clicked() && over_roll_ring {
            state.active_camera_mut().roll = 0.0;
        } else if response.clicked()
            && let Some(axis) = gizmo_cap
        {
            state.active_camera_mut().snap_to(axis, free_camera);
        } else {
            let nav = state.view_params.navigation.clone();
            state.active_camera_mut().handle_input(ui, &response, flat_pan, &nav);
        }
    }

    let frame = CanvasFrame {
        rect,
        response,
        painter,
        pointer,
        over_gizmo,
        gizmo_cap,
        over_roll_ring: over_roll_ring || roll_dragging,
        show_gizmo,
        _marker: std::marker::PhantomData,
    };
    paint_scene(&frame, state);

    if frame.show_gizmo {
        gizmo::paint(
            &frame.painter,
            frame.rect,
            state.active_camera(),
            frame.gizmo_cap,
            frame.over_roll_ring,
            &state.palette.gizmo,
            &state.palette.chrome,
        );
    }

    if roll_dragging {
        ui.ctx().set_cursor_icon(CursorIcon::Grabbing);
    } else if frame.gizmo_cap.is_some() {
        ui.ctx().set_cursor_icon(CursorIcon::PointingHand);
    } else if frame.over_roll_ring {
        ui.ctx().set_cursor_icon(CursorIcon::Grab);
    }

    frame.response.context_menu(|ui| context_menu(ui, state));
}

/// Renders the 3D Slice ("1. Slice") scene in the central canvas with generalized 3D mesh picking.
pub fn show_slice(
    ui: &mut Ui,
    ds: &ViewerDataset,
    state: &mut UiState,
    rendering: &RenderingSettings,
    gpu_surfaces: Option<&mut GpuSurfaceRenderer>,
) {
    let mut viewport_hit = false;
    run_canvas(ui, state, false, |frame, state| {
        state.selection.clear_hover();
        let pick = frame
            .pointer
            .filter(|_| !frame.over_gizmo)
            .map_or(slice_scene::SlicePick::Background, |p| {
                slice_scene::pick(frame.rect, ds, state, p)
            });
        viewport_hit = pick.is_hit();

        match pick {
            slice_scene::SlicePick::Cavity(id) => state.selection.hovered_cavity = Some(id),
            slice_scene::SlicePick::Chain(idx) => state.selection.hovered_chain = Some(idx),
            slice_scene::SlicePick::Background => {}
        }

        slice_scene::paint(&frame.painter, frame.rect, ds, state, rendering, gpu_surfaces);

        if frame.response.clicked() && !frame.over_gizmo {
            match pick {
                slice_scene::SlicePick::Cavity(id) => {
                    state.selection.selected_cavity = Some(id);
                    state.selection.selected_chain = None;
                }
                slice_scene::SlicePick::Chain(idx) => {
                    state.selection.selected_chain = Some(idx);
                    state.selection.selected_cavity = None;
                }
                slice_scene::SlicePick::Background => {
                    state.selection.selected_cavity = None;
                    state.selection.selected_chain = None;
                }
            }
        }
    });
    if viewport_hit {
        ui.ctx().set_cursor_icon(CursorIcon::PointingHand);
    }
}

/// Renders the 2D/3D Cartography ("2. Sandwich") scene with hover & click picking.
pub fn show_cartography(
    ui: &mut Ui,
    ds: &ViewerDataset,
    state: &mut UiState,
    rendering: &RenderingSettings,
    gpu_surfaces: Option<&mut GpuSurfaceRenderer>,
) {
    let flat_pan = state.cartography.flatten.value > state.view_params.navigation.flat_pan_threshold;
    run_canvas(ui, state, flat_pan, |frame, state| {
        let nodes = cartography_scene::project_nodes(ds, frame.rect, &state.cartography);
        // Update hover before painting so the outline shows on the same frame; picking
        // is skipped over the gizmo so caps stay clickable.
        let hover = frame
            .pointer
            .filter(|_| !frame.over_gizmo)
            .map_or(Pick::Background, |p| {
                cartography_scene::pick(&frame.painter, frame.rect, ds, state, &nodes, p)
            });
        let (ha, hr, he) = hover.targets(ds);
        state.selection.hovered_atom = ha;
        state.selection.hovered_residue = hr;
        state.selection.hovered_edge = he;

        cartography_scene::paint(&frame.painter, frame.rect, ds, state, rendering, &nodes, gpu_surfaces);

        if frame.response.clicked() && !frame.over_gizmo {
            let (sa, sr, se) = hover.targets(ds);
            state.selection.selected_atom = sa;
            state.selection.selected_residue = sr;
            state.selection.selected_edge = se;
        }
    });
}

/// Renders the 3D Garnish ("3. Garnish") presentation studio scene in the central canvas.
pub fn show_garnish(
    ui: &mut Ui,
    ds: &ViewerDataset,
    state: &mut UiState,
    rendering: &RenderingSettings,
    gpu_surfaces: Option<&mut GpuSurfaceRenderer>,
) {
    run_canvas(ui, state, false, |frame, state| {
        state.selection.clear_hover();
        slice_scene::paint_garnish(&frame.painter, frame.rect, ds, state, rendering, gpu_surfaces);
    });
}

fn context_menu(ui: &mut Ui, state: &mut UiState) {
    let view = &mut state.view_params;
    ui.checkbox(&mut view.navigation.free_camera, "Free camera");
    ui.separator();
    ui.checkbox(&mut view.grid.show, "Show grid");
    ui.checkbox(&mut view.overlays.show_orientation, "Show orientation gizmo");
    ui.checkbox(&mut view.overlays.show_scale_bar, "Show scale bar");
}
