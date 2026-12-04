//! Complex & Garnish 3D scene renderer: molecular surfaces, Cα cartoons, atom spheres, and derived interface layers.
//! Renders through [`GpuSurfaceRenderer`] (`wgpu`) when available, with a CPU [`DrawList`] fallback for Glow.
//!
//! Submodules:
//! - [`gpu`] — `wgpu` GPU scene assembly
//! - [`cpu`] — `DrawList` CPU fallback painters
//! - [`picking`] — 3D orthographic mesh picking (probe cavities)

mod cpu;
mod gpu;
mod picking;

pub use picking::{SlicePick, pick};

use super::draw_list::DrawList;
use super::grid;
use super::plane_space::{PlaneFrame, explode_offset};
use super::scale_bar::{self, ScaleMark};
use crate::camera::CameraState;
use crate::dataset::ViewerDataset;
use crate::meshes::cartoon::{DsspResidueSample, build_dssp_cartoon_mesh};
use crate::meshes::spheres::build_geodesic_spheres_mesh;
use crate::render::GpuSurfaceRenderer;
use crate::state::{
    AtomDrawParams, AtomSizeMode, BFactorMode, BallStickRepStyle, BoundaryLayerStyle,
    CartoonRepStyle, ChainColorLens, ColorLens, ExplodeParams, GridParams, HighlightParams,
    InterfaceDisplayMode, LensParams, NodeStrokeColorLens, OpacityParams, PresentationStyle,
    RenderingSettings, RibbonRepStyle, Selection, SphereRepStyle, SurfaceRepStyle, UiState,
};
use crate::style::{Palette, lenses, palette, sizing};
use egui::{Color32, Painter, Pos2, Rect, Stroke};
use glam::Vec3;
use smorgasprot_core::InterfaceSide;
use smorgasprot_core::geometry::GeodesicPreset;
use smorgasprot_core::mesh::SurfaceMesh;
use smorgasprot_core::structure::SecStruct;

/// Fixed world-space light direction for CPU fallback Lambert shading.
const LIGHT_DIR: Vec3 = Vec3::new(0.3, 0.5, 0.8);

struct LayerAlpha {
    visible: bool,
    master: f32,
}

struct SceneInputs<'a> {
    camera: &'a CameraState,
    explode_val: f32,
    complex_explode_val: f32,
    bfactor_mode: BFactorMode,
    surfaces_gate: LayerAlpha,
    ribbon_gate: LayerAlpha,
    cartoon_gate: LayerAlpha,
    ball_stick_gate: LayerAlpha,
    /// Whether chains outside the active interface's groups are drawn.
    show_non_interface_chains: bool,
    complex_spheres_gate: LayerAlpha,
    surface: &'a SurfaceRepStyle,
    ribbon: &'a RibbonRepStyle,
    cartoon: &'a CartoonRepStyle,
    ball_stick: &'a BallStickRepStyle,
    complex_spheres: &'a SphereRepStyle,
    boundaries: Option<[(InterfaceDisplayMode, &'a BoundaryLayerStyle); 5]>,
    interface_spheres: Option<(LayerAlpha, &'a SphereRepStyle)>,
}

/// Paints the Slice ("1. Slice") workspace tab using Slice visibility/explode/interface + Garnish styles.
pub fn paint(
    painter: &Painter,
    rect: Rect,
    ds: &ViewerDataset,
    state: &UiState,
    rendering: &RenderingSettings,
    gpu_surfaces: Option<&mut GpuSurfaceRenderer>,
) {
    let cx = &state.slice;
    let g = &state.garnish;
    let inputs = SceneInputs {
        camera: &cx.camera,
        explode_val: cx.explode.value,
        complex_explode_val: cx.complex_explode.value,
        bfactor_mode: g.bfactor_mode,
        show_non_interface_chains: cx.show_non_interface_chains,
        surfaces_gate: LayerAlpha { visible: cx.show_surface, master: cx.surface_alpha.value },
        ribbon_gate: LayerAlpha { visible: cx.show_ribbon, master: cx.ribbon_alpha.value },
        cartoon_gate: LayerAlpha { visible: cx.show_cartoon, master: cx.cartoon_alpha.value },
        ball_stick_gate: LayerAlpha { visible: cx.show_ball_stick, master: cx.ball_stick_alpha.value },
        complex_spheres_gate: LayerAlpha { visible: cx.show_spheres, master: cx.spheres_alpha.value },
        surface: &g.surface,
        ribbon: &g.ribbon,
        cartoon: &g.cartoon,
        ball_stick: &g.ball_stick,
        complex_spheres: &g.spheres,
        boundaries: Some(cx.boundary_layers()),
        interface_spheres: Some((
            LayerAlpha { visible: cx.interface_spheres_visible, master: cx.interface_spheres_alpha.value },
            &cx.interface_spheres,
        )),
    };
    paint_scene(painter, rect, ds, state, &inputs, rendering, gpu_surfaces);
}

/// Paints the Garnish ("3. Garnish") presentation studio using Garnish visibility, camera, and calibrated styles.
pub fn paint_garnish(
    painter: &Painter,
    rect: Rect,
    ds: &ViewerDataset,
    state: &UiState,
    rendering: &RenderingSettings,
    gpu_surfaces: Option<&mut GpuSurfaceRenderer>,
) {
    let g = &state.garnish;
    let cx = &state.slice;
    let (
        camera,
        explode_val,
        complex_explode_val,
        surfaces_gate,
        ribbon_gate,
        cartoon_gate,
        ball_stick_gate,
        complex_spheres_gate,
    ) = if g.sync_with_slice {
        (
            &cx.camera,
            cx.explode.value,
            cx.complex_explode.value,
            LayerAlpha { visible: cx.show_surface, master: cx.surface_alpha.value },
            LayerAlpha { visible: cx.show_ribbon, master: cx.ribbon_alpha.value },
            LayerAlpha { visible: cx.show_cartoon, master: cx.cartoon_alpha.value },
            LayerAlpha { visible: cx.show_ball_stick, master: cx.ball_stick_alpha.value },
            LayerAlpha { visible: cx.show_spheres, master: cx.spheres_alpha.value },
        )
    } else {
        (
            &g.camera,
            0.0,
            0.0,
            LayerAlpha { visible: g.surface_visible, master: g.surface_alpha.value },
            LayerAlpha { visible: g.ribbon_visible, master: g.ribbon_alpha.value },
            LayerAlpha { visible: g.cartoon_visible, master: g.cartoon_alpha.value },
            LayerAlpha { visible: g.ball_stick_visible, master: g.ball_stick_alpha.value },
            LayerAlpha { visible: g.spheres_visible, master: g.spheres_alpha.value },
        )
    };
    let (boundaries, interface_spheres) = if g.show_interface {
        (
            Some(cx.boundary_layers()),
            Some((
                LayerAlpha { visible: cx.interface_spheres_visible, master: cx.interface_spheres_alpha.value },
                &cx.interface_spheres,
            )),
        )
    } else {
        (None, None)
    };
    let inputs = SceneInputs {
        camera,
        explode_val,
        complex_explode_val,
        bfactor_mode: g.bfactor_mode,
        surfaces_gate,
        ribbon_gate,
        cartoon_gate,
        ball_stick_gate,
        // Garnish follows Slice's chain filter only while synced to it.
        show_non_interface_chains: !g.sync_with_slice || cx.show_non_interface_chains,
        complex_spheres_gate,
        surface: &g.surface,
        ribbon: &g.ribbon,
        cartoon: &g.cartoon,
        ball_stick: &g.ball_stick,
        complex_spheres: &g.spheres,
        boundaries,
        interface_spheres,
    };
    paint_scene(painter, rect, ds, state, &inputs, rendering, gpu_surfaces);
}

fn presentation_active<Q>(pres: &PresentationStyle<Q>, master: f32, min_alpha: f32) -> bool {
    let has_fill = master * pres.alphas.fill > min_alpha;
    let has_wf = pres.wireframe.enabled && master * pres.alphas.wireframe > min_alpha;
    let has_border =
        pres.border.enabled && pres.border.width_a > 0.0 && pres.border.color.a() > 0 && master * pres.alphas.border > min_alpha;
    has_fill || has_wf || has_border
}

fn paint_scene(
    painter: &Painter,
    rect: Rect,
    ds: &ViewerDataset,
    state: &UiState,
    inputs: &SceneInputs<'_>,
    rendering: &RenderingSettings,
    gpu_surfaces: Option<&mut GpuSurfaceRenderer>,
) {
    let iface = ds.active_interface();
    let frame = iface.map_or_else(|| PlaneFrame::world_centered(ds.default_origin), |i| PlaneFrame::from(&i.map.plane));
    let opacity = &state.view_params.opacity;
    let mut view = View {
        frame,
        camera: inputs.camera,
        explode_val: inputs.explode_val,
        complex_explode_val: inputs.complex_explode_val,
        explode: &state.view_params.explode,
        grid: &state.view_params.grid,
        grid_bounds: grid::GridBounds::symmetric(grid::FALLBACK_EXTENT_A),
        grid_color: state.view_params.grid_color,
        opacity,
        atom_draw: &state.view_params.atom_draw,
        lenses: &state.palette.thresholds,
        bfactor_mode: inputs.bfactor_mode,
        pal: &state.palette,
        backdrop: state.backdrop(),
        rect,
        hide_unassigned: !inputs.show_non_interface_chains && iface.is_some(),
        selection: &state.selection,
        highlight: &state.view_params.highlight,
        highlight_color: state.view_params.highlight_color,
    };
    if view.grid.visible() {
        view.grid_bounds = compute_grid_bounds(&view, ds);
    }
    let min_alpha = opacity.min_draw_alpha;

    let draw_surfaces = inputs.surfaces_gate.visible
        && inputs.surface.color.lens != ChainColorLens::Off
        && presentation_active(&inputs.surface.presentation, inputs.surfaces_gate.master, min_alpha);
    let draw_boundary = iface.is_some()
        && inputs.boundaries.is_some_and(|layers| {
            layers
                .iter()
                .any(|(_, b)| b.visible && presentation_active(&b.presentation, b.alpha.value, min_alpha))
        });
    let draw_ribbon = inputs.ribbon_gate.visible
        && inputs.ribbon.color.lens != ChainColorLens::Off
        && inputs.ribbon.width.lens != AtomSizeMode::Off
        && presentation_active(&inputs.ribbon.presentation, inputs.ribbon_gate.master, min_alpha);
    let draw_cartoon = inputs.cartoon_gate.visible
        && inputs.cartoon.color.lens != ChainColorLens::Off
        && presentation_active(&inputs.cartoon.presentation, inputs.cartoon_gate.master, min_alpha);
    let draw_ball_stick = inputs.ball_stick_gate.visible
        && presentation_active(&inputs.ball_stick.presentation, inputs.ball_stick_gate.master, min_alpha);
    let draw_complex_spheres = inputs.complex_spheres_gate.visible
        && inputs.complex_spheres_gate.master > min_alpha
        && inputs.complex_spheres.fill.lens != ColorLens::Off
        && inputs.complex_spheres.radius.lens != AtomSizeMode::Off;
    let draw_iface_spheres = iface.is_some()
        && inputs.interface_spheres.as_ref().is_some_and(|(gate, rep)| {
            gate.visible
                && gate.master > min_alpha
                && rep.fill.lens != ColorLens::Off
                && rep.radius.lens != AtomSizeMode::Off
        });

    let gpu_drawn = gpu_surfaces
        .and_then(|gpu| {
            gpu::paint_gpu_scene(
                painter,
                &view,
                ds,
                inputs,
                rendering,
                draw_surfaces,
                draw_boundary,
                draw_ribbon,
                draw_cartoon,
                draw_ball_stick,
                draw_complex_spheres,
                draw_iface_spheres,
                gpu,
            )
        })
        .is_some();

    if !gpu_drawn {
        grid::paint(painter, rect, view.camera, view.grid, view.grid_bounds, view.grid_color);
        let mut list = DrawList::default();
        if draw_surfaces {
            cpu::add_chain_surfaces(&mut list, &view, ds, inputs);
        }
        if let Some(iface_idx) = ds.active_interface
            && let Some(iface) = ds.interfaces.get(iface_idx)
            && draw_boundary
            && let Some(layers) = inputs.boundaries
        {
            for (mode, boundary) in layers {
                if boundary.visible && presentation_active(&boundary.presentation, boundary.alpha.value, min_alpha) {
                    cpu::add_interface_geometry(&mut list, &view, ds, iface, mode, boundary);
                }
            }
        }
        if draw_ribbon {
            cpu::add_ribbon(&mut list, &view, ds, inputs);
        }
        if draw_cartoon {
            cpu::add_cartoon(&mut list, &view, ds, inputs);
        }
        if draw_complex_spheres {
            cpu::add_sphere_rep(&mut list, &view, ds, inputs.complex_spheres, inputs.complex_spheres_gate.master, false);
        }
        if draw_iface_spheres
            && let Some((gate, rep)) = &inputs.interface_spheres
        {
            cpu::add_sphere_rep(&mut list, &view, ds, rep, gate.master, true);
        }
        list.paint(painter);
    }

    if state.view_params.overlays.show_scale_bar {
        let mark = ScaleMark::Length(view.grid.step_a());
        scale_bar::paint(painter, rect, view.camera.zoom, mark, view.pal.chrome.ink);
    }
}

/// Computes asymmetric `(u, v)` reference grid bounds stretching `grid.grid_margin_a` beyond the
/// furthest visible atom along each axis on the active plane (or default plane when no interface
/// is active).
fn compute_grid_bounds(view: &View<'_>, ds: &ViewerDataset) -> grid::GridBounds {
    let mut uv_pts: Vec<[f32; 2]> = Vec::new();
    if let Some(complex) = &ds.complex {
        uv_pts.reserve(complex.atoms.len());
        for atom in &complex.atoms {
            let chain_idx = atom.chain_idx.0 as usize;
            let Some(ch) = ds.chains.get(chain_idx) else { continue };
            let side = ds.chain_side(&ch.chain_id);
            if !view.chain_shown(side) {
                continue;
            }
            let p = view.frame.to_local(atom.pos_3d.to_array())
                + chain_total_offset(view, side, ch.draw_explode_offset);
            uv_pts.push([p.x, p.y]);
        }
    } else {
        for ch in &ds.chains {
            let side = ds.chain_side(&ch.chain_id);
            if !view.chain_shown(side) {
                continue;
            }
            let off = chain_total_offset(view, side, ch.draw_explode_offset);
            for &pos in &ch.ca_positions {
                let p = view.frame.to_local(pos) + off;
                uv_pts.push([p.x, p.y]);
            }
        }
    }
    grid::GridBounds::from_uv_points(uv_pts, view.grid.grid_margin_a, view.grid.step_a())
}

/// Per-frame world → screen pipeline and parameterized styling context shared by every layer.
struct View<'a> {
    frame: PlaneFrame,
    camera: &'a CameraState,
    explode_val: f32,
    complex_explode_val: f32,
    explode: &'a ExplodeParams,
    grid: &'a GridParams,
    grid_bounds: grid::GridBounds,
    grid_color: Color32,
    opacity: &'a OpacityParams,
    atom_draw: &'a AtomDrawParams,
    lenses: &'a LensParams,
    bfactor_mode: BFactorMode,
    pal: &'a Palette,
    /// See [`crate::state::UiState::backdrop`].
    backdrop: Color32,
    rect: Rect,
    /// Chains in neither group of the active interface are skipped.
    hide_unassigned: bool,
    selection: &'a Selection,
    highlight: &'a HighlightParams,
    highlight_color: Color32,
}

/// Builds a per-vertex color buffer highlighting the hovered/selected cavity in `buried_mesh`
/// or `channel_mesh`, returning `None` when no cavity of that class is highlighted.
fn cavity_highlight_colors(
    cav: &smorgasprot_core::interface::CavityAnalysis,
    is_buried: bool,
    base_color: Color32,
    view: &View<'_>,
) -> Option<(Vec<Color32>, u64)> {
    let sel = view.selection.selected_cavity;
    let hov = view.selection.hovered_cavity;
    let any_in_class = cav
        .cavities
        .iter()
        .any(|c| c.is_buried == is_buried && (sel == Some(c.id) || hov == Some(c.id)));
    if !any_in_class {
        return None;
    }
    let mesh = if is_buried { &cav.buried_mesh } else { &cav.channel_mesh };
    let mut colors = vec![base_color; mesh.vertices.len()];
    let mut sig = 0x51a7_c0de_u64;
    let mut mix = |v: u64| {
        sig ^= v;
        sig = sig.wrapping_mul(0x0100_0000_01b3);
    };
    mix(u32::from_le_bytes(base_color.to_array()) as u64);
    mix(u32::from_le_bytes(view.highlight_color.to_array()) as u64);
    mix(view.highlight.selection_tint.to_bits() as u64);
    for c in cav.cavities.iter().filter(|c| c.is_buried == is_buried) {
        let hl = view.cavity_highlight(c.id);
        if !hl.is_active() {
            continue;
        }
        mix(if view.selection.selected_cavity == Some(c.id) { 0x10000 } else { 0x20000 } | c.id as u64);
        let tinted = hl.tint(base_color);
        let (v0, v1) = (c.vertex_range.0, c.vertex_range.1.min(colors.len()));
        if v0 < v1 {
            colors[v0..v1].fill(tinted);
        }
    }
    Some((colors, sig))
}

impl View<'_> {
    fn project(&self, world: [f32; 3], offset: Vec3) -> (Pos2, f32) {
        self.camera.project(self.frame.to_local(world) + offset, self.rect)
    }

    fn chain_alpha(&self, side: InterfaceSide, base_alpha: f32, _lens: ChainColorLens) -> f32 {
        if self.chain_shown(side) { base_alpha } else { 0.0 }
    }

    fn chain_shown(&self, side: InterfaceSide) -> bool {
        !(self.hide_unassigned && side == InterfaceSide::None)
    }

    /// Unified hover/selection highlight style for a chain surface mesh.
    fn chain_highlight(&self, chain_idx: usize) -> super::scene_common::MeshHighlight {
        let cid = smorgasprot_core::structure::ChainIdx(chain_idx as u32);
        super::scene_common::MeshHighlight::for_state(
            self.selection.selected_chain == Some(cid),
            self.selection.hovered_chain == Some(cid),
            self.highlight,
            self.highlight_color,
        )
    }

    /// Unified hover/selection highlight style for a probe-accessible cavity mesh.
    fn cavity_highlight(&self, cavity_id: usize) -> super::scene_common::MeshHighlight {
        super::scene_common::MeshHighlight::for_state(
            self.selection.selected_cavity == Some(cavity_id),
            self.selection.hovered_cavity == Some(cavity_id),
            self.highlight,
            self.highlight_color,
        )
    }
}

fn mesh_wireframe_stroke(wf_width: f32, base: Color32, alpha: f32) -> Stroke {
    if wf_width > 0.0 && alpha > 0.004 {
        Stroke::new(wf_width, palette::with_alpha(palette::edge_color(base), alpha))
    } else {
        Stroke::NONE
    }
}

fn chain_total_offset(view: &View, side: InterfaceSide, draw_explode_offset: [f32; 3]) -> Vec3 {
    let iface_off = explode_offset(side, view.explode_val, view.explode);
    let complex_off = view.frame.vector_to_local(draw_explode_offset)
        * (view.complex_explode_val * view.explode.complex_explode_scale);
    iface_off + complex_off
}

fn interface_complex_offset(view: &View, ds: &ViewerDataset) -> Vec3 {
    if view.complex_explode_val <= 0.0 {
        return Vec3::ZERO;
    }
    let scale = view.complex_explode_val * view.explode.complex_explode_scale;
    let (mut sum_a, mut count_a) = (Vec3::ZERO, 0usize);
    let (mut sum_b, mut count_b) = (Vec3::ZERO, 0usize);
    for ch in &ds.chains {
        match ds.chain_side(&ch.chain_id) {
            InterfaceSide::SideA => {
                sum_a += view.frame.vector_to_local(ch.draw_explode_offset) * scale;
                count_a += 1;
            }
            InterfaceSide::SideB => {
                sum_b += view.frame.vector_to_local(ch.draw_explode_offset) * scale;
                count_b += 1;
            }
            InterfaceSide::None => {}
        }
    }
    let avg_a = if count_a > 0 { sum_a / count_a as f32 } else { Vec3::ZERO };
    let avg_b = if count_b > 0 { sum_b / count_b as f32 } else { Vec3::ZERO };
    0.5 * (avg_a + avg_b)
}

fn sides_color_sig(pal: &Palette) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325_u64;
    let mut feed = |c: Color32| {
        for b in c.to_array() {
            h ^= b as u64;
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
    };
    for c in [
        pal.sides.side_a, pal.sides.side_b, pal.sides.unassigned,
        pal.sides.envelope_a, pal.sides.envelope_b,
        pal.contacts.clash, pal.contacts.salt_bridge, pal.contacts.hbond,
        pal.contacts.contact, pal.contacts.disulfide,
        pal.aa_chemistry.aliphatic, pal.aa_chemistry.aromatic, pal.aa_chemistry.positive,
        pal.aa_chemistry.negative, pal.aa_chemistry.gly_pro, pal.aa_chemistry.polar,
        pal.elements.h, pal.elements.c, pal.elements.n, pal.elements.o,
        pal.elements.s, pal.elements.p, pal.elements.se, pal.elements.na,
        pal.elements.k, pal.elements.mg, pal.elements.ca, pal.elements.fe,
        pal.elements.zn, pal.elements.other,
    ] {
        feed(c);
    }
    for &c in &pal.mobility.stops {
        feed(c);
    }
    for &c in &pal.charge.stops {
        feed(c);
    }
    for &c in &pal.categorical {
        feed(c);
    }
    h
}

/// Iterates visible spheres for either interface atoms (`interface_only = true`) or all complex atoms.
fn for_each_sphere(
    view: &View,
    ds: &ViewerDataset,
    rep: &SphereRepStyle,
    interface_only: bool,
    mut emit: impl FnMut(usize, [f32; 3], Vec3, f32, f32, Color32, Option<(Color32, f32)>),
) {
    let fill_lens = rep.fill.lens;
    let size_mode = rep.radius.lens;
    if size_mode == AtomSizeMode::Off {
        return;
    }
    let stroke_color_lens = rep.stroke_color.lens;
    let stroke_width_lens = rep.stroke_width.lens;
    let fixed_stroke_w = rep.stroke_width.fixed;
    let inv_zoom = 1.0 / view.camera.zoom.max(1e-4);

    let emit_iface_node = |node: &smorgasprot_core::AtomNode,
                           meta: &crate::dataset::AtomMeta,
                           emit: &mut dyn FnMut(usize, [f32; 3], Vec3, f32, f32, Color32, Option<(Color32, f32)>)| {
        let chain_idx = ds
            .complex
            .as_ref()
            .and_then(|c| c.atoms.get(node.global_atom.0 as usize))
            .map_or(0, |a| a.chain_idx.0 as usize);
        let chain_explode = ds.chains.get(chain_idx).map_or([0.0; 3], |ch| ch.draw_explode_offset);
        let offset = chain_total_offset(view, node.side, chain_explode);
        let radius_px = sizing::complex_sphere_radius_px(
            node,
            meta.vdw_radius_a,
            size_mode,
            rep.radius.fixed,
            view.bfactor_mode,
            view.camera.zoom,
            view.atom_draw,
            view.lenses,
        );
        if radius_px <= 0.0 {
            return;
        }
        let base_color = lenses::atom_fill_color(
            node,
            meta,
            fill_lens,
            rep.fill.fixed,
            view.bfactor_mode,
            view.lenses,
            view.pal,
        );
        let stroke_width = sizing::atom_stroke_width_px(
            node,
            stroke_width_lens,
            fixed_stroke_w,
            view.bfactor_mode,
            false,
            view.lenses,
        );
        let outline = (stroke_color_lens != NodeStrokeColorLens::Off && stroke_width > 0.0).then(|| {
            let stroke_color = lenses::atom_stroke_color(
                node,
                meta,
                stroke_color_lens,
                rep.stroke_color.fixed,
                view.bfactor_mode,
                false,
                view.lenses,
                view.pal,
            );
            (stroke_color, stroke_width)
        });
        emit(chain_idx, node.pos_3d.to_array(), offset, radius_px * inv_zoom, radius_px, base_color, outline);
    };

    if !interface_only
        && let Some(complex) = &ds.complex
    {
        let mut iface_lookup = vec![None; complex.atoms.len()];
        if let Some(iface) = ds.active_interface() {
            for (ni, node) in iface.map.nodes.iter().enumerate() {
                if let Some(slot) = iface_lookup.get_mut(node.global_atom.0 as usize) {
                    *slot = Some(ni);
                }
            }
        }
        let iface_opt = ds.active_interface();
        for atom in &complex.atoms {
            if let Some(ni) = iface_lookup[atom.idx.0 as usize]
                && let Some(iface) = iface_opt
            {
                emit_iface_node(&iface.map.nodes[ni], &iface.atom_meta[ni], &mut emit);
                continue;
            }
            let chain_idx = atom.chain_idx.0 as usize;
            let Some(ch) = ds.chains.get(chain_idx) else { continue };
            let side = ds.chain_side(&ch.chain_id);
            if !view.chain_shown(side) {
                continue;
            }
            let offset = chain_total_offset(view, side, ch.draw_explode_offset);
            let radius_scale = sizing::complex_atom_scale(size_mode, rep.radius.fixed, atom, None, view.bfactor_mode, view.lenses);
            let radius_px = (atom.vdw_radius_a * view.camera.zoom * view.atom_draw.complex_sphere_radius_per_zoom * radius_scale)
                .max(view.atom_draw.min_atom_radius_px);
            if radius_px <= 0.0 {
                continue;
            }
            let res_name = complex
                .residues
                .get(atom.residue_idx.0 as usize)
                .and_then(|r| std::str::from_utf8(&r.res_name).ok())
                .unwrap_or("UNK");
            let base_color = lenses::complex_atom_color(
                atom,
                res_name,
                chain_idx,
                side,
                None,
                fill_lens,
                rep.fill.fixed,
                view.bfactor_mode,
                view.lenses,
                view.pal,
            );
            let stroke_width = match stroke_width_lens {
                AtomSizeMode::Off => 0.0,
                AtomSizeMode::Fixed => fixed_stroke_w,
                _ => {
                    let mob_t = sizing::bfactor_mobility_t(atom.b_factor, view.bfactor_mode, view.lenses);
                    let t = if stroke_width_lens == AtomSizeMode::Rigidity { 1.0 - mob_t } else { mob_t };
                    0.8 + 1.8 * t
                }
            };
            let outline = (stroke_color_lens != NodeStrokeColorLens::Off && stroke_width > 0.0).then(|| {
                let stroke_color = match stroke_color_lens {
                    NodeStrokeColorLens::Fixed => rep.stroke_color.fixed,
                    NodeStrokeColorLens::ModernCpk => view.pal.elements.color(atom.element),
                    NodeStrokeColorLens::InterfaceSide => view.pal.sides.side(side),
                    _ => view.pal.chrome.ink,
                };
                (stroke_color, stroke_width)
            });
            emit(chain_idx, atom.pos_3d.to_array(), offset, radius_px * inv_zoom, radius_px, base_color, outline);
        }
    } else if let Some(iface) = ds.active_interface() {
        for (node, meta) in iface.map.nodes.iter().zip(&iface.atom_meta) {
            emit_iface_node(node, meta, &mut emit);
        }
    }
}

fn spheres_color_sig(view: &View, ds: &ViewerDataset, rep: &SphereRepStyle, interface_only: bool, preset: GeodesicPreset) -> u64 {
    let mut h = sides_color_sig(view.pal);
    let mix = |h: &mut u64, v: u64| {
        *h ^= v;
        *h = h.wrapping_mul(0x0100_0000_01b3);
    };
    mix(&mut h, interface_only as u64);
    mix(&mut h, ds.active_interface.map_or(u64::MAX, |i| i as u64));
    mix(&mut h, preset as u64);
    mix(&mut h, rep.fill.lens as u64);
    mix(&mut h, u32::from_le_bytes(rep.fill.fixed.to_array()) as u64);
    mix(&mut h, rep.radius.lens as u64);
    mix(&mut h, rep.radius.fixed.to_bits() as u64);
    mix(&mut h, view.bfactor_mode as u64);
    mix(&mut h, view.atom_draw.complex_sphere_radius_per_zoom.to_bits() as u64);
    mix(&mut h, view.hide_unassigned as u64);
    h
}

fn chain_color_sig(view: &View, ds: &ViewerDataset, lens: ChainColorLens, fixed: Color32, extra: u64) -> u64 {
    let mut h = sides_color_sig(view.pal);
    let mut mix = |v: u64| {
        h ^= v;
        h = h.wrapping_mul(0x0100_0000_01b3);
    };
    mix(lens as u64);
    mix(u32::from_le_bytes(fixed.to_array()) as u64);
    mix(view.bfactor_mode as u64);
    mix(ds.active_interface.map_or(u64::MAX, |i| i as u64));
    mix(view.lenses.aliphatic_threshold.to_bits() as u64);
    mix(view.lenses.clash_threshold_a.to_bits() as u64);
    mix(view.lenses.bfactor_rigid_max_a2.to_bits() as u64);
    mix(view.lenses.bfactor_flexible_max_a2.to_bits() as u64);
    mix(view.lenses.plddt_very_high_min.to_bits() as u64);
    mix(view.lenses.plddt_low_min.to_bits() as u64);
    mix(view.lenses.atom_buried_sasa_max_a2.to_bits() as u64);
    mix(view.lenses.clash_severity_max_a.to_bits() as u64);
    mix(extra);
    h
}

/// Evaluates per-atom colors for every atom in `ds.complex` under `lens`, indexed by `AtomIdx`.
fn build_complex_atom_colors(view: &View, ds: &ViewerDataset, lens: ChainColorLens, fixed: Color32) -> Vec<Color32> {
    let Some(complex) = &ds.complex else {
        return Vec::new();
    };
    let color_lens = lens.to_color_lens();
    let iface_opt = ds.active_interface();
    let mut iface_lookup = vec![None; complex.atoms.len()];
    if let Some(iface) = iface_opt {
        for (ni, node) in iface.map.nodes.iter().enumerate() {
            if let Some(slot) = iface_lookup.get_mut(node.global_atom.0 as usize) {
                *slot = Some(ni);
            }
        }
    }
    complex
        .atoms
        .iter()
        .map(|atom| {
            let chain_idx = atom.chain_idx.0 as usize;
            let side = ds
                .chains
                .get(chain_idx)
                .map_or(InterfaceSide::None, |ch| ds.chain_side(&ch.chain_id));
            let node = iface_lookup[atom.idx.0 as usize].and_then(|ni| iface_opt.map(|i| &i.map.nodes[ni]));
            let res_name = complex
                .residues
                .get(atom.residue_idx.0 as usize)
                .and_then(|r| std::str::from_utf8(&r.res_name).ok())
                .unwrap_or("UNK");
            lenses::complex_atom_color(
                atom,
                res_name,
                chain_idx,
                side,
                node,
                color_lens,
                fixed,
                view.bfactor_mode,
                view.lenses,
                view.pal,
            )
        })
        .collect()
}

/// Evaluates per-Cα `(pos_3d, diameter_a, color)` samples for a chain's backbone ribbon.
fn eval_ca_samples(
    view: &View,
    ds: &ViewerDataset,
    chain_idx: usize,
    ch: &crate::dataset::ChainVisualData,
    side: InterfaceSide,
    ribbon: &RibbonRepStyle,
    atom_colors: Option<&[Color32]>,
) -> Vec<([f32; 3], f32, Color32)> {
    let uniform_color = lenses::chain_cartoon_color(chain_idx, side, ribbon.color.lens, ribbon.color.fixed, view.pal);
    let complex_opt = ds.complex.as_ref();
    let iface_opt = ds.active_interface();
    let mut iface_by_atom = std::collections::HashMap::new();
    if ribbon.width.lens != AtomSizeMode::Fixed
        && let Some(iface) = iface_opt
    {
        for node in &iface.map.nodes {
            iface_by_atom.insert(node.global_atom, node);
        }
    }
    ch.ca_positions
        .iter()
        .enumerate()
        .map(|(i, &pos)| {
            let ga = ch.ca_atoms.get(i).copied();
            let col = atom_colors
                .and_then(|cols| ga.and_then(|g| cols.get(g.0 as usize).copied()))
                .unwrap_or(uniform_color);
            let diameter_a = if ribbon.width.lens == AtomSizeMode::Fixed {
                ribbon.width.fixed * ribbon.width_scale
            } else if let Some((complex, g)) = complex_opt.zip(ga)
                && let Some(atom) = complex.atoms.get(g.0 as usize)
            {
                let node = iface_by_atom.get(&g).copied();
                let scale = sizing::complex_atom_scale(
                    ribbon.width.lens,
                    1.0,
                    atom,
                    node,
                    view.bfactor_mode,
                    view.lenses,
                );
                view.atom_draw.complex_cartoon_width_per_zoom * scale * ribbon.width_scale
            } else {
                view.atom_draw.complex_cartoon_width_per_zoom * ribbon.width_scale
            };
            (pos, diameter_a, col)
        })
        .collect()
}

/// Builds DSSP Helix–Sheet–Loop cartoon meshes for every visible chain.
fn collect_dssp_cartoon_meshes(
    view: &View,
    ds: &ViewerDataset,
    cartoon: &CartoonRepStyle,
    master: f32,
    min_alpha: f32,
) -> Vec<(usize, SurfaceMesh, Vec<Color32>, Vec3, f32)> {
    let lens = cartoon.color.lens;
    let atom_colors = lens
        .is_per_atom()
        .then(|| build_complex_atom_colors(view, ds, lens, cartoon.color.fixed));
    let complex_opt = ds.complex.as_ref();
    let mut out = Vec::new();
    for (chain_idx, ch) in ds.chains.iter().enumerate() {
        let side = ds.chain_side(&ch.chain_id);
        let alpha = view.chain_alpha(side, master, lens);
        if alpha <= min_alpha || ch.ca_positions.len() < 2 {
            continue;
        }
        let uniform = lenses::chain_cartoon_color(chain_idx, side, lens, cartoon.color.fixed, view.pal);
        let samples: Vec<DsspResidueSample> = ch
            .ca_positions
            .iter()
            .enumerate()
            .map(|(i, &pos)| {
                let ga = ch.ca_atoms.get(i).copied();
                let col = atom_colors
                    .as_deref()
                    .and_then(|cols| ga.and_then(|g| cols.get(g.0 as usize).copied()))
                    .unwrap_or(uniform);
                let (sec, co) = if let Some((complex, g)) = complex_opt.zip(ga)
                    && let Some(atom) = complex.atoms.get(g.0 as usize)
                    && let Some(res) = complex.residues.get(atom.residue_idx.0 as usize)
                {
                    let mut c_pos = None;
                    let mut o_pos = None;
                    for a in &complex.atoms[res.atom_range.0 as usize..res.atom_range.1 as usize] {
                        if &a.atom_name == b"C   " {
                            c_pos = Some(Vec3::from(a.pos_3d));
                        } else if &a.atom_name == b"O   " {
                            o_pos = Some(Vec3::from(a.pos_3d));
                        }
                    }
                    let co_vec = c_pos.zip(o_pos).map_or(Vec3::ZERO, |(c, o)| (o - c).normalize_or_zero());
                    (res.sec_struct, co_vec)
                } else {
                    (SecStruct::Loop, Vec3::ZERO)
                };
                DsspResidueSample { ca: Vec3::from(pos), co, sec, color: col }
            })
            .collect();
        let (mesh, colors) = build_dssp_cartoon_mesh(&samples, cartoon.presentation.quality, &cartoon.params);
        if !mesh.triangles.is_empty() {
            let offset = chain_total_offset(view, side, ch.draw_explode_offset);
            out.push((chain_idx, mesh, colors, offset, alpha));
        }
    }
    out
}

fn collect_geodesic_sphere_meshes(
    view: &View,
    ds: &ViewerDataset,
    rep: &SphereRepStyle,
    interface_only: bool,
) -> Vec<(usize, SurfaceMesh, Vec<Color32>, Vec3)> {
    let Some(preset) = rep.presentation.quality.geodesic_preset() else {
        return Vec::new();
    };
    let chain_count = ds.chains.len().max(1);
    let mut by_chain: Vec<Vec<([f32; 3], f32, Color32)>> = vec![Vec::new(); chain_count];
    let mut chain_offsets: Vec<Vec3> = vec![Vec3::ZERO; chain_count];
    for_each_sphere(view, ds, rep, interface_only, |chain_idx, world_pos, offset, radius_a, _, color, _| {
        let ci = chain_idx.min(chain_count - 1);
        chain_offsets[ci] = offset;
        by_chain[ci].push((world_pos, radius_a, color));
    });
    by_chain
        .into_iter()
        .enumerate()
        .filter(|(_, atoms)| !atoms.is_empty())
        .map(|(chain_idx, atoms)| {
            let (mesh, colors) = build_geodesic_spheres_mesh(&atoms, preset);
            (chain_idx, mesh, colors, chain_offsets[chain_idx])
        })
        .collect()
}
