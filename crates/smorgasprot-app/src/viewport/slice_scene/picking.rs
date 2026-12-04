//! Slice workspace pickable targets (probe cavities & chain surfaces) evaluated via
//! the shared [`crate::viewport::picking::RayCast`] engine.

use super::{View, chain_total_offset, interface_complex_offset, presentation_active};
use crate::dataset::ViewerDataset;
use crate::state::{ChainColorLens, InterfaceDisplayMode, UiState};
use crate::viewport::picking::RayCast;
use crate::viewport::plane_space::PlaneFrame;
use egui::{Pos2, Rect};
use smorgasprot_core::structure::ChainIdx;

/// Front-most 3D object hit by a ray cast from the Slice viewport.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum SlicePick {
    /// A probe-accessible cavity (`CavityAnalysis::cavities` index).
    Cavity(usize),
    /// A macromolecular chain surface (`ViewerDataset::chains` index).
    Chain(ChainIdx),
    /// Empty viewport background.
    Background,
}

impl SlicePick {
    pub fn is_hit(self) -> bool {
        !matches!(self, Self::Background)
    }
}

/// Casts an orthographic ray at `pointer` against every visible pickable mesh in the Slice scene,
/// returning the nearest (largest orthographic depth) intersection.
pub fn pick(rect: Rect, ds: &ViewerDataset, state: &UiState, pointer: Pos2) -> SlicePick {
    let iface = ds.active_interface();
    let frame = iface.map_or_else(
        || PlaneFrame::world_centered(ds.default_origin),
        |i| PlaneFrame::from(&i.map.plane),
    );
    let cx = &state.slice;
    let min_alpha = state.view_params.opacity.min_draw_alpha;

    let view = View {
        frame,
        camera: &cx.camera,
        explode_val: cx.explode.value,
        complex_explode_val: cx.complex_explode.value,
        explode: &state.view_params.explode,
        grid: &state.view_params.grid,
        grid_bounds: crate::viewport::grid::GridBounds::symmetric(crate::viewport::grid::FALLBACK_EXTENT_A),
        grid_color: state.view_params.grid_color,
        opacity: &state.view_params.opacity,
        atom_draw: &state.view_params.atom_draw,
        lenses: &state.palette.thresholds,
        bfactor_mode: state.garnish.bfactor_mode,
        pal: &state.palette,
        backdrop: state.backdrop(),
        rect,
        hide_unassigned: !cx.show_non_interface_chains && iface.is_some(),
        selection: &state.selection,
        highlight: &state.view_params.highlight,
        highlight_color: state.view_params.highlight_color,
    };

    let mut ray = RayCast::new(pointer);

    // 1. Visible probe-accessible cavity meshes (buried pockets and/or solvent channels).
    if let Some(iface) = iface {
        let layer_visible = |target: InterfaceDisplayMode| {
            cx.boundary_layers().iter().any(|&(mode, b)| {
                mode == target && b.visible && presentation_active(&b.presentation, b.alpha.value, min_alpha)
            })
        };
        let show_buried = layer_visible(InterfaceDisplayMode::CavitiesBuried);
        let show_channel = layer_visible(InterfaceDisplayMode::CavitiesChannel);
        if show_buried || show_channel {
            let cav = &iface.draw_geometry.cavities;
            let offset = interface_complex_offset(&view, ds);
            for rec in &cav.cavities {
                if (rec.is_buried && !show_buried) || (!rec.is_buried && !show_channel) {
                    continue;
                }
                let mesh = if rec.is_buried { &cav.buried_mesh } else { &cav.channel_mesh };
                ray.test_mesh(
                    mesh,
                    rec.vertex_range,
                    rec.triangle_range,
                    |v| view.project(v, offset),
                    SlicePick::Cavity(rec.id),
                );
            }
        }
    }

    // 2. Visible chain molecular surface meshes.
    let surface = &state.garnish.surface;
    let draw_surfaces = cx.show_surface
        && surface.color.lens != ChainColorLens::Off
        && presentation_active(&surface.presentation, cx.surface_alpha.value, min_alpha);
    if draw_surfaces {
        let lens = surface.color.lens;
        for (chain_idx, ch) in ds.chains.iter().enumerate() {
            let side = ds.chain_side(&ch.chain_id);
            let alpha = view.chain_alpha(side, cx.surface_alpha.value, lens);
            if alpha <= min_alpha || ch.draw_surface_mesh.triangles.is_empty() {
                continue;
            }
            let offset = chain_total_offset(&view, side, ch.draw_explode_offset);
            let mesh = &ch.draw_surface_mesh;
            ray.test_mesh(
                mesh,
                (0, mesh.vertices.len()),
                (0, mesh.triangles.len()),
                |v| view.project(v, offset),
                SlicePick::Chain(ChainIdx(chain_idx as u32)),
            );
        }
    }

    ray.finish().unwrap_or(SlicePick::Background)
}
