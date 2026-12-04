//! Cartography ("Sandwich") tab scene: atoms morphing between true 3D and the flat 2D map, with
//! territories for residues and edges for contacts.
//!
//! Submodules:
//! - [`picking`] — screen-space node projection and hit-testing (atom → edge → territory)
//! - [`gpu`] — shared `wgpu` depth-tested scene assembly
//! - [`cpu`] — `DrawList` fallback painter for CPU/Glow
//! - [`overlays`] — selection/hover highlights and text labels painted above the scene

mod cpu;
mod gpu;
mod overlays;
mod picking;

pub use picking::{Pick, pick, project_nodes};

use super::grid;
use super::plane_space::PlaneFrame;
use super::scale_bar::{self, ScaleMark};
use crate::camera::CameraState;
use crate::dataset::{InterfaceViewData, ViewerDataset};
use crate::render::GpuSurfaceRenderer;
use crate::state::{
    AtomDrawParams, AtomSizeMode, CartographyViewSettings, ColorLens, EdgeColorLens, EdgeWidthLens,
    GridParams, HighlightParams, LensParams, NodeStrokeColorLens, RenderingSettings,
    SIDE_PAINT_ORDER, Selection, TerritoryColorLens, UiState,
};
use crate::style::{Palette, lenses, palette, sizing};
use egui::{Align2, Color32, FontId, Painter, Pos2, Rect};
use glam::{Vec2, Vec3};
use smorgasprot_core::mesh::SurfaceMesh;
use smorgasprot_core::structure::AtomIdx;
use smorgasprot_core::{AtomNode, InterfaceEdge, InterfaceSide, ResidueTerritory};
use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};

/// Sides at or below this opacity are not drawn.
pub(self) const MIN_DRAW_ALPHA: f32 = 0.02;
/// Sides at or below this opacity (faded out under Group visibility) are ghosted: no picking, springs, or arcs.
pub(self) const MIN_INTERACTIVE_ALPHA: f32 = 0.05;
/// Maximum pointer distance (px) for hovering an atom.
pub(self) const PICK_RADIUS_PX: f32 = 14.0;
/// Least pointer distance (px) that still hits a contact edge, however thin it is drawn.
pub(self) const EDGE_PICK_RADIUS_PX: f32 = 4.0;
/// View-ray tie-break offset (Å) separating coplanar Sandwich layers above `peel_z_eps` (0.03 Å).
pub(self) const COPLANAR_LAYER_STEP_A: f32 = 0.06;

// Hinge (open-book butterfly line)
/// Half-length (Å) of the drawn open-book hinge line.
const HINGE_HALF_LEN_A: f32 = 28.0;
const HINGE_WIDTH_PX: f32 = 1.5;

// Backbone trace (`for_each_backbone_chain`)
/// The faint backbone trace dims by this factor on top of the flatten-progress fade.
const BACKBONE_ALPHA_SCALE: f32 = 0.45;
/// Backbone opacity at `flatten.value == 1.0` (fades linearly from full opacity at `0.0`).
const BACKBONE_FADE_MIN: f32 = 0.15;
const BACKBONE_WIDTH_ZOOM_SCALE: f32 = 0.16;
const BACKBONE_MIN_WIDTH_PX: f32 = 2.0;

// Territory border (`for_each_territory`)
const TERRITORY_BORDER_ALPHA_SCALE: f32 = 0.75;

// Contact edges (`for_each_edge`)
const INTRA_EDGE_WIDTH_SCALE: f32 = 0.85;
const INTRA_EDGE_ALPHA_SCALE: f32 = 0.45;
const CROSS_ARC_ALPHA_SCALE: f32 = 0.86;

// Atom hover ring (`overlays::paint_highlights`)
pub(self) const OUTLINE_GAP_PX: f32 = 3.0;

// Labels (`overlays::paint_labels`)
pub(self) const TERRITORY_FONT_ZOOM_SCALE: f32 = 0.22;
pub(self) const TERRITORY_FONT_MIN_PX: f32 = 9.0;
pub(self) const TERRITORY_FONT_MAX_PX: f32 = 14.0;
pub(self) const TERRITORY_LABEL_ALPHA_SCALE: f32 = 0.90;
/// Opacity of a label's background pill, relative to the label's.
pub(self) const LABEL_PILL_ALPHA: f32 = 0.85;
pub(self) const ATOM_FONT_ZOOM_SCALE: f32 = 0.18;
pub(self) const ATOM_FONT_MIN_PX: f32 = 8.5;
pub(self) const ATOM_FONT_MAX_PX: f32 = 12.5;
pub(self) const ATOM_LABEL_ALPHA_SCALE: f32 = 0.95;
/// Gap (px) between an atom disc's edge and its label.
pub(self) const ATOM_LABEL_OFFSET_PX: f32 = 2.0;

/// Shared per-frame inputs for every layer.
pub(self) struct Ctx<'a> {
    pub painter: &'a Painter,
    pub rect: Rect,
    pub ds: &'a ViewerDataset,
    pub iface: &'a InterfaceViewData,
    pub camera: &'a CameraState,
    pub frame: PlaneFrame,
    pub s: &'a CartographyViewSettings,
    pub lenses: &'a LensParams,
    pub atom_draw: &'a AtomDrawParams,
    pub grid: &'a GridParams,
    pub grid_bounds: grid::GridBounds,
    pub grid_color: Color32,
    pub pal: &'a Palette,
    /// See [`crate::state::UiState::backdrop`].
    pub backdrop: Color32,
    pub highlight: &'a HighlightParams,
    pub highlight_color: Color32,
}

impl<'a> Ctx<'a> {
    pub(self) fn new(
        painter: &'a Painter,
        rect: Rect,
        ds: &'a ViewerDataset,
        iface: &'a InterfaceViewData,
        state: &'a UiState,
    ) -> Self {
        let s = &state.cartography;
        let frame = PlaneFrame::from(&iface.map);
        let grid = &state.view_params.grid;
        let grid_bounds = if grid.visible() {
            let pts = iface.map.nodes.iter().map(|n| {
                let uv = if s.use_relaxed_uv { n.pos_uv } else { n.pos_uv_raw };
                let p = frame.morph(n.pos_3d.to_array(), uv.to_array(), n.side, s.flatten.value, s.book.value);
                [p.x, p.y]
            });
            grid::GridBounds::from_uv_points(pts, grid.grid_margin_a, grid.step_a())
        } else {
            grid::GridBounds::symmetric(grid::FALLBACK_EXTENT_A)
        };
        Self {
            painter,
            rect,
            ds,
            iface,
            camera: &s.camera,
            frame,
            s,
            lenses: &state.palette.thresholds,
            atom_draw: &state.view_params.atom_draw,
            grid,
            grid_bounds,
            grid_color: state.view_params.grid_color,
            pal: &state.palette,
            backdrop: state.backdrop(),
            highlight: &state.view_params.highlight,
            highlight_color: state.view_params.highlight_color,
        }
    }

    /// On-screen radius (px) of `node`'s atom disc under the current size lens.
    pub(self) fn atom_radius(&self, node: &AtomNode) -> f32 {
        sizing::atom_radius_px(
            node,
            self.s.atoms.radius.lens,
            self.s.atoms.radius.fixed,
            self.s.bfactor_mode,
            self.camera.zoom,
            self.atom_draw,
            self.lenses,
        )
    }

    /// `terr`'s contour rings in plane-local space under the current morph and sheet blend.
    /// Contours exist only for relaxed (u, v), so they ignore the raw-UV toggle.
    pub(self) fn territory_loops(&self, terr: &ResidueTerritory) -> Vec<Vec<Vec3>> {
        let blend = self.s.contour_sheet_blend.clamp(0.0, 0.99);
        terr.contours
            .iter()
            .map(|ring| {
                ring.uv
                    .iter()
                    .enumerate()
                    .map(|(i, &uv)| {
                        let p_atom = Vec3::from(ring.atoms_3d[i]);
                        let p_sheet = ring.sheet_3d.get(i).map_or(p_atom, |&p| Vec3::from(p));
                        self.morph_local(p_atom.lerp(p_sheet, blend).to_array(), uv, terr.side)
                    })
                    .collect()
            })
            .collect()
    }

    /// `c` tinted toward the highlight colour: fully when selected, half-way when only hovered.
    fn emphasized(&self, c: Color32, selected: bool, hovered: bool) -> Color32 {
        super::scene_common::MeshHighlight::for_state(selected, hovered, self.highlight, self.highlight_color).tint(c)
    }

    /// Morphs a point into plane-local `(u, v, n)` under the current flatten/butterfly state.
    pub(self) fn morph_local(&self, world: [f32; 3], uv: Vec2, side: InterfaceSide) -> Vec3 {
        self.frame.morph(world, uv.to_array(), side, self.s.flatten.value, self.s.book.value)
    }

    /// Morphs a point and projects it to screen `(position, depth)` (larger depth is nearer).
    pub(self) fn morph(&self, world: [f32; 3], uv: Vec2, side: InterfaceSide) -> (Pos2, f32) {
        self.camera.project(self.morph_local(world, uv, side), self.rect)
    }
}

/// Paints the Cartography ("Sandwich") tab; `nodes` comes from [`project_nodes`] for this frame.
pub fn paint(
    painter: &Painter,
    rect: Rect,
    ds: &ViewerDataset,
    state: &UiState,
    rendering: &RenderingSettings,
    nodes: &[(Pos2, f32)],
    gpu_surfaces: Option<&mut GpuSurfaceRenderer>,
) {
    let Some(iface) = ds.active_interface() else {
        grid::paint(
            painter,
            rect,
            state.active_camera(),
            &state.view_params.grid,
            grid::GridBounds::symmetric(grid::FALLBACK_EXTENT_A),
            state.view_params.grid_color,
        );
        painter.text(
            rect.center(),
            Align2::CENTER_CENTER,
            "No active interface selected — select or create an interface in the Slice tab.",
            FontId::proportional(14.0),
            palette::with_alpha(state.palette.chrome.ink, 0.55),
        );
        return;
    };
    let cx = Ctx::new(painter, rect, ds, iface, state);

    let gpu_painted =
        gpu_surfaces.is_some_and(|gpu| gpu::paint_gpu_scene(&cx, &state.selection, rendering, gpu).is_some());
    if !gpu_painted {
        cpu::paint_cpu_scene(&cx, &state.selection, nodes);
    }
    // Outlines are UI affordances, not molecular content, so they go on top, under the labels.
    overlays::paint_highlights(&cx, &state.selection, nodes);
    overlays::paint_labels(&cx, nodes);
    if state.view_params.overlays.show_scale_bar {
        scale_bar::paint(cx.painter, cx.rect, cx.camera.zoom, ScaleMark::UnitArea, cx.pal.chrome.ink);
    }
}

/// Plane-local unit vector pointing toward the orthographic viewer (inverse of `CameraState::rotate`).
pub(self) fn camera_toward_vec(camera: &CameraState) -> Vec3 {
    camera.view_direction_local()
}

/// Computes a fast cache signature for a dynamically morphed Sandwich GPU mesh.
pub(self) fn hash_dynamic_mesh(mesh: &SurfaceMesh, colors: &[Color32], extra: u64) -> u64 {
    let mut h = DefaultHasher::new();
    extra.hash(&mut h);
    mesh.vertices.len().hash(&mut h);
    mesh.triangles.len().hash(&mut h);
    let step = (mesh.vertices.len() / 64).max(1);
    for i in (0..mesh.vertices.len()).step_by(step) {
        let v = mesh.vertices[i];
        v[0].to_bits().hash(&mut h);
        v[1].to_bits().hash(&mut h);
        v[2].to_bits().hash(&mut h);
        if let Some(&c) = colors.get(i) {
            c.to_array().hash(&mut h);
        }
    }
    h.finish()
}

/// Hinge line for the open-book butterfly, shown once the map is mostly flat and opened.
pub(self) fn hinge_segment(cx: &Ctx) -> Option<([Vec3; 2], Color32, f32)> {
    if cx.s.book.value <= 0.01 || cx.s.flatten.value <= 0.1 {
        return None;
    }
    let h = cx.frame.hinge_u;
    Some((
        [Vec3::new(h, -HINGE_HALF_LEN_A, 0.0), Vec3::new(h, HINGE_HALF_LEN_A, 0.0)],
        cx.pal.chrome.hinge(),
        HINGE_WIDTH_PX,
    ))
}

/// Faint Cα trace of both groups, fading out as the map flattens.
pub(self) fn for_each_backbone_chain(cx: &Ctx, mut emit: impl FnMut(&[Vec3], Color32, f32, f32)) {
    let t = cx.s.flatten.value;
    if t >= 0.98 {
        return;
    }
    let fade = 1.0 - t * (1.0 - BACKBONE_FADE_MIN);
    let width = (cx.camera.zoom * BACKBONE_WIDTH_ZOOM_SCALE).max(BACKBONE_MIN_WIDTH_PX);

    for ch in &cx.ds.chains {
        let side = cx.ds.chain_side(&ch.chain_id);
        let alpha = cx.s.side_alpha(side);
        if alpha <= MIN_DRAW_ALPHA {
            continue;
        }
        // Use each Cα's own tangent-plane (u, v) so the trace follows the butterfly hinge.
        let pts: Vec<Vec3> = ch
            .ca_positions
            .iter()
            .map(|&p| {
                let local = cx.frame.to_local(p);
                cx.morph_local(p, Vec2::new(local.x, local.y), side)
            })
            .collect();
        emit(&pts, cx.pal.sides.side_dark(side), fade * alpha * BACKBONE_ALPHA_SCALE, width);
    }
}

/// Residue territory polygons styled by fill/stroke lenses; iterates per `SIDE_PAINT_ORDER`.
pub(self) fn for_each_territory(
    cx: &Ctx,
    selection: &Selection,
    mut emit: impl FnMut(&ResidueTerritory, &[Vec<Vec3>], &[Vec3], Option<(Color32, f32)>, Option<(Color32, f32, f32)>, usize),
) {
    let color_lens = cx.s.territories.fill.lens;
    let stroke_lens = cx.s.territories.stroke_width.lens;
    let fixed_stroke_w = cx.s.territories.stroke_width.fixed;
    let blend = cx.s.contour_sheet_blend.clamp(0.0, 0.99);

    for (side_idx, side) in SIDE_PAINT_ORDER.into_iter().enumerate() {
        let alpha = cx.s.side_alpha(side);
        if alpha <= MIN_DRAW_ALPHA {
            continue;
        }
        for terr in cx.iface.map.territories.iter().filter(|t| t.side == side && !t.contours.is_empty()) {
            let border_loops = cx.territory_loops(terr);

            let mesh_pts: Vec<Vec3> = if !terr.contour_mesh_uv.is_empty()
                && terr.contour_mesh_3d_atoms.len() == terr.contour_mesh_uv.len()
            {
                terr.contour_mesh_uv
                    .iter()
                    .enumerate()
                    .map(|(i, &uv)| {
                        let p_atom = Vec3::from(terr.contour_mesh_3d_atoms[i]);
                        let p_sheet = terr.contour_mesh_3d_sheet.get(i).map_or(p_atom, |&p| Vec3::from(p));
                        cx.morph_local(p_atom.lerp(p_sheet, blend).to_array(), uv, side)
                    })
                    .collect()
            } else {
                border_loops.concat()
            };

            let selected = selection.selected_residue == Some(terr.global_residue);
            let hovered = selection.hovered_residue == Some(terr.global_residue);
            let base_color = lenses::territory_fill_color(
                terr,
                &cx.iface.map.nodes,
                &cx.iface.atom_meta,
                color_lens,
                cx.s.territories.fill.fixed,
                cx.s.bfactor_mode,
                cx.lenses,
                cx.pal,
            );
            let base_color = cx.emphasized(base_color, selected, hovered);
            let width = sizing::territory_stroke_width_px(
                terr,
                &cx.iface.map.nodes,
                stroke_lens,
                fixed_stroke_w,
                cx.s.bfactor_mode,
                selected,
                cx.lenses,
            );
            let fill = (color_lens != TerritoryColorLens::Off).then_some((base_color, alpha));
            let border_base = if color_lens == TerritoryColorLens::Off {
                let side_color = cx.pal.sides.side(terr.side);
                cx.emphasized(side_color, selected, hovered)
            } else {
                base_color
            };
            let border =
                (width > 0.0).then(|| (palette::edge_color(border_base), alpha * TERRITORY_BORDER_ALPHA_SCALE, width));
            emit(terr, &border_loops, &mesh_pts, fill, border, side_idx);
        }
    }
}

/// Contact edges — first-shell springs within a side, and cross-interface contacts.
pub(self) fn for_each_edge(cx: &Ctx, selection: &Selection, mut emit: impl FnMut(&InterfaceEdge, Color32, f32, f32)) {
    if !cx.s.edges.visible {
        return;
    }
    let color_lens = cx.s.edges.color.lens;
    let width_lens = cx.s.edges.width.lens;
    if color_lens == EdgeColorLens::Off || width_lens == EdgeWidthLens::Off {
        return;
    }
    if !cx.s.edges.show_intra && !cx.s.edges.show_cross {
        return;
    }
    let cross_alpha = cx.s.side_a_alpha.value.min(cx.s.side_b_alpha.value);

    for e in &cx.iface.map.edges {
        if e.is_cross_interface {
            if !cx.s.edges.show_cross {
                continue;
            }
        } else if !cx.s.edges.show_intra {
            continue;
        }
        let kind_allowed = match e.kind {
            smorgasprot_core::EdgeKind::Covalent(_) => cx.s.edges.show_covalent,
            smorgasprot_core::EdgeKind::HBond => cx.s.edges.show_hbond,
            smorgasprot_core::EdgeKind::SaltBridge => cx.s.edges.show_salt_bridge,
            smorgasprot_core::EdgeKind::Clash => cx.s.edges.show_clash,
            smorgasprot_core::EdgeKind::VanDerWaalsContact => cx.s.edges.show_vdw,
        };
        if !kind_allowed {
            continue;
        }
        if !cx.s.edges.show_flattening_vdw
            && e.kind == smorgasprot_core::EdgeKind::VanDerWaalsContact
            && let Some(complex) = &cx.ds.complex
            && let (Some(na), Some(nb)) = (cx.ds.node(e.a), cx.ds.node(e.b))
            && let (Some(aa), Some(ab)) = (
                complex.atoms.get(na.global_atom.0 as usize),
                complex.atoms.get(nb.global_atom.0 as usize),
            )
            && (aa.residue_idx == ab.residue_idx || e.dist_3d_a > aa.vdw_radius_a + ab.vdw_radius_a + 0.5)
        {
            continue;
        }
        let alpha = if e.is_cross_interface {
            cross_alpha
        } else {
            let side = cx.ds.node(e.a).map_or(InterfaceSide::None, |n| n.side);
            cx.s.side_alpha(side)
        };
        if alpha <= MIN_INTERACTIVE_ALPHA {
            continue;
        }
        let mut color = lenses::edge_stroke_color(
            e,
            &cx.iface.map.nodes,
            color_lens,
            cx.s.edges.color.fixed,
            cx.s.bfactor_mode,
            cx.lenses,
            cx.pal,
        );
        let width = sizing::edge_width_px(
            e,
            &cx.iface.map.nodes,
            width_lens,
            cx.s.edges.width.fixed,
            cx.s.bfactor_mode,
            cx.lenses,
        );
        if width <= 0.0 {
            continue;
        }
        let ends = cx.iface.map.nodes.get(e.a.0 as usize).zip(cx.iface.map.nodes.get(e.b.0 as usize));
        // An edge is emphasized when it, or an atom it touches, is selected or hovered.
        let (selected, hovered) = ends.map_or((false, false), |(na, nb)| {
            let touches = |atom: Option<AtomIdx>| atom.is_some_and(|g| na.global_atom == g || nb.global_atom == g);
            (
                selection.is_edge_selected(na.global_atom, nb.global_atom) || touches(selection.selected_atom),
                selection.is_edge_hovered(na.global_atom, nb.global_atom) || touches(selection.hovered_atom),
            )
        });
        let is_connected = selected || hovered;
        let (width_scale, alpha_scale) = if e.is_cross_interface {
            (1.0, CROSS_ARC_ALPHA_SCALE)
        } else {
            (INTRA_EDGE_WIDTH_SCALE, INTRA_EDGE_ALPHA_SCALE)
        };
        let (eff_alpha, eff_width) = if is_connected {
            color = cx.emphasized(color, selected, hovered);
            (alpha.max(0.95), width * width_scale * cx.s.edges.width_scale * 1.6)
        } else {
            (alpha * alpha_scale, width * width_scale * cx.s.edges.width_scale)
        };
        emit(e, color, eff_alpha, eff_width);
    }
}

/// Atom discs colored and sized by the active node fill, radius, stroke color, and stroke width lenses.
pub(self) fn for_each_atom(
    cx: &Ctx,
    selection: &Selection,
    mut emit: impl FnMut(usize, f32, Option<(Color32, f32)>, Option<(Color32, f32, f32)>),
) {
    if !cx.s.atoms.visible {
        return;
    }
    let fill_lens = cx.s.atoms.fill.lens;
    let size_mode = cx.s.atoms.radius.lens;
    let stroke_color_lens = cx.s.atoms.stroke_color.lens;
    let stroke_width_lens = cx.s.atoms.stroke_width.lens;
    let fixed_stroke_w = cx.s.atoms.stroke_width.fixed;

    for (idx, (node, meta)) in cx.iface.map.nodes.iter().zip(&cx.iface.atom_meta).enumerate() {
        let alpha = cx.s.side_alpha(node.side);
        if alpha <= MIN_DRAW_ALPHA {
            continue;
        }
        let radius = cx.atom_radius(node);
        if size_mode == AtomSizeMode::Off || radius <= 0.0 {
            continue;
        }
        let hovered = selection.hovered_atom == Some(node.global_atom);
        let selected =
            selection.selected_atom == Some(node.global_atom) || selection.is_edge_endpoint(node.global_atom);
        let pointed_at = hovered || selection.is_hovered_edge_endpoint(node.global_atom);
        let fill = (fill_lens != ColorLens::Off).then(|| {
            let color = lenses::atom_fill_color(
                node,
                meta,
                fill_lens,
                cx.s.atoms.fill.fixed,
                cx.s.bfactor_mode,
                cx.lenses,
                cx.pal,
            );
            (cx.emphasized(color, selected, pointed_at), alpha)
        });
        let stroke_width = sizing::atom_stroke_width_px(
            node,
            stroke_width_lens,
            fixed_stroke_w,
            cx.s.bfactor_mode,
            hovered,
            cx.lenses,
        );
        let outline = (stroke_color_lens != NodeStrokeColorLens::Off && stroke_width > 0.0).then(|| {
            (
                lenses::atom_stroke_color(
                    node,
                    meta,
                    stroke_color_lens,
                    cx.s.atoms.stroke_color.fixed,
                    cx.s.bfactor_mode,
                    hovered,
                    cx.lenses,
                    cx.pal,
                ),
                alpha,
                stroke_width,
            )
        });
        emit(idx, radius, fill, outline);
    }
}

#[cfg(test)]
mod tests {
    use super::overlays::stadium;
    use super::picking::{distance_to_segment, inside_rings};
    use super::*;

    #[test]
    fn edge_distance_clamps_to_the_segment() {
        let (a, b) = (Pos2::new(0.0, 0.0), Pos2::new(10.0, 0.0));
        assert_eq!(distance_to_segment(Pos2::new(5.0, 3.0), a, b), 3.0);
        assert_eq!(distance_to_segment(Pos2::new(14.0, 3.0), a, b), 5.0);
        assert_eq!(distance_to_segment(Pos2::new(1.0, 1.0), a, a), 2f32.sqrt());
    }

    #[test]
    fn holes_are_outside_a_territory() {
        let square = |lo: f32, hi: f32| vec![Pos2::new(lo, lo), Pos2::new(hi, lo), Pos2::new(hi, hi), Pos2::new(lo, hi)];
        let rings = [square(0.0, 10.0), square(4.0, 6.0)];
        assert!(inside_rings(Pos2::new(2.0, 2.0), &rings));
        assert!(!inside_rings(Pos2::new(5.0, 5.0), &rings), "inside the hole");
        assert!(!inside_rings(Pos2::new(12.0, 5.0), &rings));
    }

    #[test]
    fn edge_outlines_keep_their_distance_from_the_edge() {
        let (a, b) = (Pos2::new(3.0, -2.0), Pos2::new(20.0, 9.0));
        let outline = stadium(a, b, 4.0);
        assert!(outline.len() > 8);
        for p in outline {
            assert!((distance_to_segment(p, a, b) - 4.0).abs() < 1e-3, "{p:?}");
        }
    }

    #[test]
    fn an_edge_is_selected_from_either_end() {
        let (a, b) = (AtomIdx(7), AtomIdx(3));
        let selection = Selection { selected_edge: Some(Selection::edge_key(a, b)), ..Selection::default() };
        assert!(selection.is_edge_selected(b, a) && selection.is_edge_selected(a, b));
        assert!(selection.is_edge_endpoint(a) && !selection.is_edge_endpoint(AtomIdx(1)));
    }
}
