//! Cartography ("Sandwich") tab scene: atoms morphing between true 3D and the flat 2D map, with
//! territories for residues and edges for contacts. All spatial layers render via the shared `wgpu`
//! depth-tested pipeline (with the CPU `DrawList` kept as a fallback for Glow); hover rings and text
//! labels always draw on top via `egui::Painter`.

use super::ball_stick_mesh::push_cylinder_segment;
use super::complex_scene::build_geodesic_spheres_mesh;
use super::draw_list::DrawList;
use super::grid;
use super::plane_space::PlaneFrame;
use super::scale_bar::{self, ScaleMark};
use crate::camera::CameraState;
use crate::dataset::{InterfaceViewData, ViewerDataset};
use crate::render::{GpuDiscDraw, GpuLineDraw, GpuMeshDraw, GpuMeshKey, GpuSurfaceRenderer};
use crate::state::{
    AtomDrawParams, AtomSizeMode, CartographyViewSettings, ColorLens, EdgeColorLens, EdgeWidthLens, GridParams, HighlightParams,
    LensParams, NodeStrokeColorLens, PresentationStyle, RenderingSettings, RibbonStyle, SIDE_PAINT_ORDER, Selection,
    SphereQuality, TerritoryColorLens, UiState,
};
use crate::style::{LabelColorLens, LabelPosition, LabelStyle, Palette, ScalarMetric, lenses, palette, sizing};
use egui::{Align2, Color32, FontId, Painter, Pos2, Rect, Stroke, vec2};
use glam::{Vec2, Vec3};
use smorgasprot_core::interface::projection2d::morph_sheet_with_strain;
use smorgasprot_core::{AtomNode, AtomNodeIdx, InterfaceEdge, InterfaceSide, ResidueTerritory};
use smorgasprot_core::structure::{AtomIdx, ResidueIdx};
use smorgasprot_core::mesh::SurfaceMesh;
use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};

/// Sides at or below this opacity are not drawn.
const MIN_DRAW_ALPHA: f32 = 0.02;
/// Sides at or below this opacity (faded out under Group visibility) are ghosted: no picking, springs, or arcs.
const MIN_INTERACTIVE_ALPHA: f32 = 0.05;
/// Maximum pointer distance (px) for hovering an atom.
const PICK_RADIUS_PX: f32 = 14.0;
/// Least pointer distance (px) that still hits a contact edge, however thin it is drawn.
const EDGE_PICK_RADIUS_PX: f32 = 4.0;
/// View-ray tie-break offset (Å) separating coplanar Sandwich layers above `peel_z_eps` (0.03 Å).
const COPLANAR_LAYER_STEP_A: f32 = 0.06;

// Hinge (open-book butterfly line)
/// Half-length (Å) of the drawn open-book hinge line.
const HINGE_HALF_LEN_A: f32 = 28.0;
const HINGE_WIDTH_PX: f32 = 1.5;

// Backbone trace (`paint_backbone`)
/// The faint backbone trace dims by this factor on top of the flatten-progress fade.
const BACKBONE_ALPHA_SCALE: f32 = 0.45;
/// Backbone opacity at `flatten.value == 1.0` (fades linearly from full opacity at `0.0`).
const BACKBONE_FADE_MIN: f32 = 0.15;
const BACKBONE_WIDTH_ZOOM_SCALE: f32 = 0.16;
const BACKBONE_MIN_WIDTH_PX: f32 = 2.0;

// Territory border (`paint_territories`)
const TERRITORY_BORDER_ALPHA_SCALE: f32 = 0.75;

// Contact edges (`paint_edges`)
const INTRA_EDGE_WIDTH_SCALE: f32 = 0.85;
const INTRA_EDGE_ALPHA_SCALE: f32 = 0.45;
const CROSS_ARC_ALPHA_SCALE: f32 = 0.86;

// Atom hover ring (`paint_atoms`)
const OUTLINE_GAP_PX: f32 = 3.0;

// Labels (`paint_labels`)
const TERRITORY_FONT_ZOOM_SCALE: f32 = 0.22;
const TERRITORY_FONT_MIN_PX: f32 = 9.0;
const TERRITORY_FONT_MAX_PX: f32 = 14.0;
const TERRITORY_LABEL_ALPHA_SCALE: f32 = 0.90;
/// Opacity of a label's background pill, relative to the label's.
const LABEL_PILL_ALPHA: f32 = 0.85;
const ATOM_FONT_ZOOM_SCALE: f32 = 0.18;
const ATOM_FONT_MIN_PX: f32 = 8.5;
const ATOM_FONT_MAX_PX: f32 = 12.5;
const ATOM_LABEL_ALPHA_SCALE: f32 = 0.95;
/// Gap (px) between an atom disc's edge and its label.
const ATOM_LABEL_OFFSET_PX: f32 = 2.0;

/// Shared per-frame inputs for every layer.
struct Ctx<'a> {
    painter: &'a Painter,
    rect: Rect,
    ds: &'a ViewerDataset,
    iface: &'a InterfaceViewData,
    camera: &'a CameraState,
    frame: PlaneFrame,
    s: &'a CartographyViewSettings,
    lenses: &'a LensParams,
    atom_draw: &'a AtomDrawParams,
    grid: &'a GridParams,
    grid_color: Color32,
    pal: &'a Palette,
    /// See [`crate::state::UiState::backdrop`].
    backdrop: Color32,
    highlight: &'a HighlightParams,
    highlight_color: Color32,
}

impl<'a> Ctx<'a> {
    fn new(painter: &'a Painter, rect: Rect, ds: &'a ViewerDataset, iface: &'a InterfaceViewData, state: &'a UiState) -> Self {
        let s = &state.cartography;
        Self {
            painter,
            rect,
            ds,
            iface,
            camera: &s.camera,
            frame: PlaneFrame::from(&iface.map),
            s,
            lenses: &state.palette.thresholds,
            atom_draw: &state.view_params.atom_draw,
            grid: &state.view_params.grid,
            grid_color: state.view_params.grid_color,
            pal: &state.palette,
            backdrop: state.backdrop(),
            highlight: &state.view_params.highlight,
            highlight_color: state.view_params.highlight_color,
        }
    }

    /// On-screen radius (px) of `node`'s atom disc under the current size lens.
    fn atom_radius(&self, node: &AtomNode) -> f32 {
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
    fn territory_loops(&self, terr: &ResidueTerritory) -> Vec<Vec<Vec3>> {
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
        let share = if selected {
            1.0
        } else if hovered {
            0.5
        } else {
            return c;
        };
        palette::tint(c, self.highlight_color, self.highlight.selection_tint * share)
    }

    /// Morphs a point into plane-local `(u, v, n)` under the current flatten/butterfly state.
    fn morph_local(&self, world: [f32; 3], uv: Vec2, side: InterfaceSide) -> Vec3 {
        self.frame.morph(world, uv.to_array(), side, self.s.flatten.value, self.s.book.value)
    }

    /// Morphs a point and projects it to screen `(position, depth)` (larger depth is nearer).
    fn morph(&self, world: [f32; 3], uv: Vec2, side: InterfaceSide) -> (Pos2, f32) {
        self.camera.project(self.morph_local(world, uv, side), self.rect)
    }
}

/// Screen `(position, depth)` of every interface node under the current morph, indexed like `map.nodes`.
pub fn project_nodes(ds: &ViewerDataset, rect: Rect, s: &CartographyViewSettings) -> Vec<(Pos2, f32)> {
    let Some(iface) = ds.active_interface() else { return Vec::new() };
    let frame = PlaneFrame::from(&iface.map);
    iface
        .map
        .nodes
        .iter()
        .map(|n| {
            let uv = if s.use_relaxed_uv { n.pos_uv } else { n.pos_uv_raw };
            let local = frame.morph(n.pos_3d.to_array(), uv.to_array(), n.side, s.flatten.value, s.book.value);
            s.camera.project(local, rect)
        })
        .collect()
}

/// Nearest visible node within [`PICK_RADIUS_PX`] of `pointer`.
pub fn pick_atom(ds: &ViewerDataset, s: &CartographyViewSettings, nodes: &[(Pos2, f32)], pointer: Pos2) -> Option<AtomNodeIdx> {
    if !s.atoms.visible {
        return None;
    }
    let iface = ds.active_interface()?;
    nodes
        .iter()
        .zip(&iface.map.nodes)
        .filter(|(_, n)| s.side_alpha(n.side) > MIN_INTERACTIVE_ALPHA)
        .map(|(&(p, _), n)| (p.distance_sq(pointer), n.idx))
        .filter(|(d2, _)| *d2 < PICK_RADIUS_PX * PICK_RADIUS_PX)
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, idx)| idx)
}

/// What a click in Sandwich lands on.
pub enum Pick {
    Atom(AtomNodeIdx),
    /// A contact edge, by its endpoints' global atoms.
    Edge(AtomIdx, AtomIdx),
    /// A residue territory, by its residue.
    Territory(ResidueIdx),
    Background,
}

impl Pick {
    /// The atom, residue and contact this pick points at: an atom brings its residue along.
    pub fn targets(&self, ds: &ViewerDataset) -> (Option<AtomIdx>, Option<ResidueIdx>, Option<(AtomIdx, AtomIdx)>) {
        match *self {
            Pick::Atom(idx) => {
                let node = ds.node(idx);
                let residue = node.and_then(|n| ds.territory(n.territory)).map(|t| t.global_residue);
                (node.map(|n| n.global_atom), residue, None)
            }
            Pick::Edge(a, b) => (None, None, Some(Selection::edge_key(a, b))),
            Pick::Territory(residue) => (None, Some(residue), None),
            Pick::Background => (None, None, None),
        }
    }
}

/// What a click at `pointer` selects, by priority: atom, contact edge, territory, else background.
/// Only what is drawn can be picked.
pub fn pick(painter: &Painter, rect: Rect, ds: &ViewerDataset, state: &UiState, nodes: &[(Pos2, f32)], pointer: Pos2) -> Pick {
    if let Some(idx) = pick_atom(ds, &state.cartography, nodes, pointer) {
        return Pick::Atom(idx);
    }
    let Some(iface) = ds.active_interface() else { return Pick::Background };
    let cx = Ctx::new(painter, rect, ds, iface, state);
    // Unselected styling, so a highlighted (wider) edge is no easier to hit than any other.
    let unselected = Selection::default();

    let mut nearest_edge: Option<(f32, AtomNodeIdx, AtomNodeIdx)> = None;
    for_each_edge(&cx, &unselected, |e, _, _, width_pt| {
        let (Some(&(a, _)), Some(&(b, _))) = (nodes.get(e.a.0 as usize), nodes.get(e.b.0 as usize)) else { return };
        let d = distance_to_segment(pointer, a, b);
        if d <= (0.5 * width_pt).max(EDGE_PICK_RADIUS_PX) && nearest_edge.is_none_or(|(best, ..)| d < best) {
            nearest_edge = Some((d, e.a, e.b));
        }
    });
    if let Some((_, a, b)) = nearest_edge
        && let (Some(a), Some(b)) = (ds.node(a), ds.node(b))
    {
        return Pick::Edge(a.global_atom, b.global_atom);
    }

    if cx.s.territories.visible {
        let mut hit = None;
        // Later territories paint on top, so the last hit is the visible one.
        for_each_territory(&cx, &unselected, |terr, loops, _, fill, border, _| {
            if fill.is_none() && border.is_none() {
                return;
            }
            let screen: Vec<Vec<Pos2>> =
                loops.iter().map(|ring| ring.iter().map(|&p| cx.camera.project(p, rect).0).collect()).collect();
            if inside_rings(pointer, &screen) {
                hit = Some(terr.global_residue);
            }
        });
        if let Some(residue) = hit {
            return Pick::Territory(residue);
        }
    }
    Pick::Background
}

fn distance_to_segment(p: Pos2, a: Pos2, b: Pos2) -> f32 {
    let ab = b - a;
    let t = if ab.length_sq() > 0.0 { ((p - a).dot(ab) / ab.length_sq()).clamp(0.0, 1.0) } else { 0.0 };
    p.distance(a + ab * t)
}

/// Even-odd test against all `rings` together, so holes count as outside.
fn inside_rings(p: Pos2, rings: &[Vec<Pos2>]) -> bool {
    let mut inside = false;
    for ring in rings {
        for (i, &a) in ring.iter().enumerate() {
            let b = ring[(i + 1) % ring.len()];
            if (a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x) {
                inside = !inside;
            }
        }
    }
    inside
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
        grid::paint(painter, rect, state.active_camera(), &state.view_params.grid, state.view_params.grid_color);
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

    let gpu_painted = gpu_surfaces.is_some_and(|gpu| paint_gpu_scene(&cx, &state.selection, rendering, gpu).is_some());
    if !gpu_painted {
        paint_cpu_scene(&cx, &state.selection, nodes);
    }
    // Outlines are UI affordances, not molecular content, so they go on top, under the labels.
    paint_highlights(&cx, &state.selection, nodes);
    paint_labels(&cx, nodes);
    if state.view_params.overlays.show_scale_bar {
        scale_bar::paint(cx.painter, cx.rect, cx.camera.zoom, ScaleMark::UnitArea, cx.pal.chrome.ink);
    }
}

/// Plane-local unit vector pointing toward the orthographic viewer (inverse of `CameraState::rotate`).
fn camera_toward_vec(camera: &CameraState) -> Vec3 {
    let (sy, cy) = camera.yaw.sin_cos();
    let (sp, cp) = camera.pitch.sin_cos();
    Vec3::new(-sy * cp, sp, cy * cp)
}

#[allow(clippy::too_many_arguments)]
fn push_carto_mesh_draw<'a, Q>(
    mesh_draws: &mut Vec<GpuMeshDraw<'a>>,
    key: GpuMeshKey,
    mesh: &'a SurfaceMesh,
    vertex_colors: &'a [Color32],
    color_sig: u64,
    edge_color: Color32,
    base_alpha: f32,
    pres: &PresentationStyle<Q>,
    zoom: f32,
) {
    let face_alpha = base_alpha * pres.alphas.fill;
    let wf_alpha = base_alpha * pres.alphas.wireframe;
    let border_alpha = base_alpha * pres.alphas.border;
    let border_width_px = pres.border.effective_width_px(zoom);
    let has_border = border_width_px > 0.0 && pres.border.color.a() > 0 && border_alpha > MIN_DRAW_ALPHA;
    let show_faces = face_alpha > MIN_DRAW_ALPHA || has_border;
    let wf_width = if pres.wireframe.enabled && wf_alpha > MIN_DRAW_ALPHA {
        pres.wireframe.width_px.max(0.5)
    } else {
        0.0
    };
    if show_faces || wf_width > 0.0 {
        mesh_draws.push(GpuMeshDraw {
            key,
            mesh,
            vertex_colors: Some(vertex_colors),
            color_sig,
            offset: Vec3::ZERO,
            color: Color32::WHITE,
            edge_color,
            alpha: if face_alpha > MIN_DRAW_ALPHA { face_alpha } else { 0.0 },
            edge_alpha: wf_alpha,
            show_faces,
            wireframe_width_px: wf_width,
            culling: pres.culling,
            shading: pres.shading,
            border_width_px: if has_border { border_width_px } else { 0.0 },
            border_color: pres.border.color,
            border_alpha: if has_border { border_alpha } else { 0.0 },
        });
    }
}

/// Computes a fast cache signature for a dynamically morphed Sandwich GPU mesh.
fn hash_dynamic_mesh(mesh: &SurfaceMesh, colors: &[Color32], extra: u64) -> u64 {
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

fn paint_gpu_scene(
    cx: &Ctx,
    selection: &Selection,
    rendering: &RenderingSettings,
    gpu: &mut GpuSurfaceRenderer,
) -> Option<()> {
    let cam_step = camera_toward_vec(cx.camera) * COPLANAR_LAYER_STEP_A;
    let to_world = cx.frame.to_local_matrix().inverse();
    let iface_idx = cx.ds.active_interface.unwrap_or(0);
    let inv_zoom = 1.0 / cx.camera.zoom.max(1e-3);

    let mut line_draws = Vec::new();
    let mut disc_draws = Vec::new();

    if cx.grid.visible() {
        grid::for_each_segment(cx.grid, |a, b| {
            line_draws.push(GpuLineDraw {
                a,
                b,
                prev: None,
                next: None,
                color: cx.grid_color,
                alpha: cx.grid.alpha,
                width_pt: 1.0,
                dash: None,
                border_pt: 0.0,
                border_color: Color32::TRANSPARENT,
                border_alpha: 1.0,
            });
        });
    }

    if let Some(([a, b], color, width_pt)) = hinge_segment(cx) {
        let off = cam_step;
        line_draws.push(GpuLineDraw {
            a: a + off,
            b: b + off,
            prev: None,
            next: None,
            color,
            alpha: 1.0,
            width_pt,
            dash: None,
            border_pt: 0.0,
            border_color: Color32::TRANSPARENT,
            border_alpha: 1.0,
        });
    }

    // ── Residue territories (per-side 3D SurfaceMesh + perimeter lines) ────────
    let mut terr_meshes: [Option<(SurfaceMesh, Vec<Color32>, f32, u64)>; 2] = [None, None];
    if cx.s.territories.visible {
        let mut verts: [Vec<[f32; 3]>; 2] = [Vec::new(), Vec::new()];
        let mut norms: [Vec<Vec3>; 2] = [Vec::new(), Vec::new()];
        let mut tris: [Vec<[u32; 3]>; 2] = [Vec::new(), Vec::new()];
        let mut cols: [Vec<Color32>; 2] = [Vec::new(), Vec::new()];
        let mut alphas: [f32; 2] = [0.0, 0.0];

        for_each_territory(cx, selection, |terr, border_loops, mesh_pts, fill, border, side_idx| {
            let slot = if terr.side == InterfaceSide::SideA { 0 } else { 1 };
            if let Some((color, alpha)) = fill {
                alphas[slot] = alpha;
                let off = cam_step * (2.0 + side_idx as f32);
                let base = verts[slot].len() as u32;
                for &p in mesh_pts {
                    verts[slot].push(to_world.transform_point3(p + off).to_array());
                    norms[slot].push(Vec3::ZERO);
                    cols[slot].push(color);
                }
                for tri in &terr.contour_triangles {
                    let [i0, i1, i2] = tri.map(|i| i as usize);
                    if i0 < mesh_pts.len() && i1 < mesh_pts.len() && i2 < mesh_pts.len() {
                        let (a, b, c) = (base + i0 as u32, base + i1 as u32, base + i2 as u32);
                        let va = Vec3::from(verts[slot][a as usize]);
                        let vb = Vec3::from(verts[slot][b as usize]);
                        let vc = Vec3::from(verts[slot][c as usize]);
                        let fn_vec = (vb - va).cross(vc - va);
                        norms[slot][a as usize] += fn_vec;
                        norms[slot][b as usize] += fn_vec;
                        norms[slot][c as usize] += fn_vec;
                        tris[slot].push([a, b, c]);
                    }
                }
            }
            if let Some((color, alpha, width_pt)) = border {
                let off = cam_step * (4.0 + side_idx as f32);
                for border_pts in border_loops {
                    let n = border_pts.len();
                    for i in 0..n {
                        line_draws.push(GpuLineDraw {
                            a: border_pts[i] + off,
                            b: border_pts[(i + 1) % n] + off,
                            prev: (n >= 3).then(|| border_pts[(i + n - 1) % n] + off),
                            next: (n >= 3).then(|| border_pts[(i + 2) % n] + off),
                            color,
                            alpha,
                            width_pt,
                            dash: None,
                            border_pt: 0.0,
                            border_color: Color32::TRANSPARENT,
                            border_alpha: 1.0,
                        });
                    }
                }
            }
        });

        let fallback_n = Vec3::from(cx.iface.map.plane.normal).normalize_or_zero();
        for slot in 0..2 {
            if !tris[slot].is_empty() {
                let normal_arrs: Vec<[f32; 3]> = norms[slot]
                    .iter()
                    .map(|&n| {
                        let nn = n.normalize_or_zero();
                        (if nn.length_squared() > 0.5 { nn } else { fallback_n }).to_array()
                    })
                    .collect();
                let mesh = SurfaceMesh {
                    vertices: std::mem::take(&mut verts[slot]),
                    normals: normal_arrs,
                    triangles: std::mem::take(&mut tris[slot]),
                    nearest_atom: Vec::new(),
                };
                let c = std::mem::take(&mut cols[slot]);
                let sig = hash_dynamic_mesh(&mesh, &c, (slot as u64) << 32);
                terr_meshes[slot] = Some((mesh, c, alphas[slot], sig));
            }
        }
    }

    if cx.s.show_backbone {
        let off = cam_step * 6.0;
        for_each_backbone_chain(cx, |pts, color, alpha, width_pt| {
            for (i, w) in pts.windows(2).enumerate() {
                line_draws.push(GpuLineDraw {
                    a: w[0] + off,
                    b: w[1] + off,
                    prev: i.checked_sub(1).map(|k| pts[k] + off),
                    next: pts.get(i + 2).map(|&p| p + off),
                    color,
                    alpha,
                    width_pt,
                    dash: None,
                    border_pt: 0.0,
                    border_color: Color32::TRANSPARENT,
                    border_alpha: 1.0,
                });
            }
        });
    }

    let local_nodes: Vec<Vec3> = cx
        .iface
        .map
        .nodes
        .iter()
        .map(|n| {
            let uv = if cx.s.use_relaxed_uv { n.pos_uv } else { n.pos_uv_raw };
            cx.morph_local(n.pos_3d.to_array(), uv, n.side)
        })
        .collect();

    // ── Contact edges (2D Capsule lines or 3D Prism8 cylinders) ────────────────
    let edge_pres = &cx.s.edges.presentation;
    let mut edge_meshes: [Option<(SurfaceMesh, Vec<Color32>, f32, u64)>; 3] = [None, None, None];
    if edge_pres.quality == RibbonStyle::Prism8 {
        let mut verts: [Vec<[f32; 3]>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut norms: [Vec<[f32; 3]>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut tris: [Vec<[u32; 3]>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut cols: [Vec<Color32>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut alphas: [f32; 3] = [0.0, 0.0, 0.0];

        for_each_edge(cx, selection, |e, color, alpha, width_pt| {
            let bucket = if e.is_cross_interface {
                2
            } else if cx.ds.node(e.a).map_or(InterfaceSide::SideA, |n| n.side) == InterfaceSide::SideA {
                0
            } else {
                1
            };
            alphas[bucket] = alpha;
            let off = cam_step * if e.is_cross_interface { 8.0 } else { 7.0 };
            let pa = to_world.transform_point3(local_nodes[e.a.0 as usize] + off);
            let pb = to_world.transform_point3(local_nodes[e.b.0 as usize] + off);
            let radius_a = (0.5 * width_pt * inv_zoom).max(0.02);
            push_cylinder_segment(
                pa,
                pb,
                radius_a,
                color,
                color,
                8,
                &mut verts[bucket],
                &mut norms[bucket],
                &mut tris[bucket],
                &mut cols[bucket],
            );
        });
        for bucket in 0..3 {
            if !tris[bucket].is_empty() {
                let mesh = SurfaceMesh {
                    vertices: std::mem::take(&mut verts[bucket]),
                    normals: std::mem::take(&mut norms[bucket]),
                    triangles: std::mem::take(&mut tris[bucket]),
                    nearest_atom: Vec::new(),
                };
                let c = std::mem::take(&mut cols[bucket]);
                let sig = hash_dynamic_mesh(&mesh, &c, bucket as u64);
                edge_meshes[bucket] = Some((mesh, c, alphas[bucket], sig));
            }
        }
    } else {
        let edge_alpha_mul = edge_pres.alphas.fill;
        if edge_alpha_mul > MIN_DRAW_ALPHA {
            for_each_edge(cx, selection, |e, color, alpha, width_pt| {
                let off = cam_step * if e.is_cross_interface { 8.0 } else { 7.0 };
                line_draws.push(GpuLineDraw {
                    a: local_nodes[e.a.0 as usize] + off,
                    b: local_nodes[e.b.0 as usize] + off,
                    prev: None,
                    next: None,
                    color,
                    alpha: alpha * edge_alpha_mul,
                    width_pt,
                    dash: None,
                    border_pt: 0.0,
                    border_color: Color32::TRANSPARENT,
                    border_alpha: 1.0,
                });
            });
        }
    }

    // ── Atom nodes (2D Disc, 3D Billboard, or 3D Geodesic Sphere mesh) ─────────
    let atom_pres = &cx.s.atoms.presentation;
    let mut atom_meshes: [Option<(SurfaceMesh, Vec<Color32>, f32, u64)>; 2] = [None, None];
    if let Some(preset) = atom_pres.quality.geodesic_preset() {
        let mut by_side: [Vec<([f32; 3], f32, Color32)>; 2] = [Vec::new(), Vec::new()];
        let mut alphas: [f32; 2] = [0.0, 0.0];
        for_each_atom(cx, selection, |idx, radius_pt, fill, _outline| {
            let side = cx.iface.map.nodes[idx].side;
            let slot = if side == InterfaceSide::SideA { 0 } else { 1 };
            let layer_step = if side == InterfaceSide::SideA { 10.0 } else { 9.0 };
            if let Some((fill_color, fill_alpha)) = fill {
                alphas[slot] = fill_alpha;
                let world_pos = to_world.transform_point3(local_nodes[idx] + cam_step * layer_step);
                let radius_a = (radius_pt * inv_zoom).max(0.05);
                by_side[slot].push((world_pos.to_array(), radius_a, fill_color));
            }
        });
        for slot in 0..2 {
            if !by_side[slot].is_empty() {
                let (mesh, colors) = build_geodesic_spheres_mesh(&by_side[slot], preset);
                let sig = hash_dynamic_mesh(&mesh, &colors, (slot as u64) << 16 | preset as u64);
                atom_meshes[slot] = Some((mesh, colors, alphas[slot], sig));
            }
        }
    } else {
        let shaded_3d = atom_pres.quality == SphereQuality::Billboard3D;
        let alpha_mul = atom_pres.alphas.fill;
        for_each_atom(cx, selection, |idx, radius_pt, fill, outline| {
            if (fill.is_some() || outline.is_some()) && alpha_mul > MIN_DRAW_ALPHA {
                let side = cx.iface.map.nodes[idx].side;
                let layer_step = if side == InterfaceSide::SideA { 10.0 } else { 9.0 };
                let (fill_color, fill_alpha) = fill.unwrap_or((Color32::TRANSPARENT, 0.0));
                let (outline_color, outline_alpha, outline_pt) = outline.unwrap_or((Color32::TRANSPARENT, 0.0, 0.0));
                disc_draws.push(GpuDiscDraw {
                    center: local_nodes[idx] + cam_step * layer_step,
                    radius_pt,
                    outline_pt,
                    fill_color,
                    fill_alpha: fill_alpha * alpha_mul,
                    outline_color,
                    outline_alpha: outline_alpha * alpha_mul,
                    shaded_3d,
                });
            }
        });
    }

    // ── Morphed interface sheet ────────────────────────────────────────────────
    let sheet_alpha = cx.s.sheet.alpha.value;
    let morphed_sheet = if cx.s.sheet.visible
        && sheet_alpha > MIN_DRAW_ALPHA
        && !cx.iface.draw_geometry.sheet_mesh.vertices.is_empty()
    {
        let m = morph_sheet_with_strain(
            &cx.iface.draw_geometry.sheet_mesh,
            &cx.iface.sheet_flat_uv,
            &cx.iface.map.plane,
            cx.s.flatten.value,
            cx.iface.half_buried_sasa_a2,
        );
        let vcols: Vec<Color32> = m
            .vertex_strain
            .iter()
            .map(|&eps| cx.s.sheet_color.sample(cx.pal, eps, cx.s.sheet_fixed_color))
            .collect();
        let mut h = DefaultHasher::new();
        cx.s.flatten.value.to_bits().hash(&mut h);
        cx.s.sheet_color.hash(&mut h);
        cx.s.sheet_fixed_color.to_array().hash(&mut h);
        cx.pal.strain.sample(0.0).to_array().hash(&mut h);
        cx.pal.strain.sample(0.5).to_array().hash(&mut h);
        cx.pal.strain.sample(1.0).to_array().hash(&mut h);
        m.mesh.vertices.len().hash(&mut h);
        Some((m, vcols, h.finish()))
    } else {
        None
    };

    let mut mesh_draws = Vec::new();
    if let Some((ref morphed, ref vcols, color_sig)) = morphed_sheet {
        push_carto_mesh_draw(
            &mut mesh_draws,
            GpuMeshKey::CartographySheet(iface_idx),
            &morphed.mesh,
            vcols,
            color_sig,
            cx.pal.chrome.ink,
            sheet_alpha,
            &cx.s.sheet.presentation,
            cx.camera.zoom,
        );
    }
    for (slot, entry) in terr_meshes.iter().enumerate() {
        if let Some((mesh, vcols, alpha, sig)) = entry {
            push_carto_mesh_draw(
                &mut mesh_draws,
                GpuMeshKey::CartographyTerritories(iface_idx, slot as u8),
                mesh,
                vcols,
                *sig,
                cx.pal.chrome.ink,
                *alpha,
                &cx.s.territories.presentation,
                cx.camera.zoom,
            );
        }
    }
    for (bucket, entry) in edge_meshes.iter().enumerate() {
        if let Some((mesh, vcols, alpha, sig)) = entry {
            push_carto_mesh_draw(
                &mut mesh_draws,
                GpuMeshKey::CartographyEdges(iface_idx, bucket as u8),
                mesh,
                vcols,
                *sig,
                cx.pal.chrome.ink,
                *alpha,
                edge_pres,
                cx.camera.zoom,
            );
        }
    }
    for (slot, entry) in atom_meshes.iter().enumerate() {
        if let Some((mesh, vcols, alpha, sig)) = entry {
            push_carto_mesh_draw(
                &mut mesh_draws,
                GpuMeshKey::CartographyAtoms(iface_idx, slot as u8),
                mesh,
                vcols,
                *sig,
                cx.pal.chrome.ink,
                *alpha,
                atom_pres,
                cx.camera.zoom,
            );
        }
    }

    let (instance_id, draw_gen) = cx.ds.draw_cache_key();
    let texture_id = gpu.render(
        cx.rect,
        cx.painter.pixels_per_point(),
        cx.backdrop,
        cx.camera,
        cx.frame.to_local_matrix(),
        instance_id,
        draw_gen,
        rendering.transparency,
        rendering.depth_peel_layers,
        &mesh_draws,
        &[],
        &line_draws,
        &disc_draws,
    )?;
    let uv = Rect::from_min_max(Pos2::ZERO, Pos2::new(1.0, 1.0));
    cx.painter.image(texture_id, cx.rect, uv, Color32::WHITE);
    Some(())
}

fn paint_cpu_scene(cx: &Ctx, selection: &Selection, nodes: &[(Pos2, f32)]) {
    grid::paint(cx.painter, cx.rect, cx.camera, cx.grid, cx.grid_color);
    if let Some(([a, b], color, width)) = hinge_segment(cx) {
        let (pa, _) = cx.camera.project(a, cx.rect);
        let (pb, _) = cx.camera.project(b, cx.rect);
        cx.painter.line_segment([pa, pb], Stroke::new(width, color));
    }

    let mut list = DrawList::default();
    let sheet_alpha = cx.s.sheet.alpha.value;
    let pres = &cx.s.sheet.presentation;
    if cx.s.sheet.visible
        && sheet_alpha > MIN_DRAW_ALPHA
        && !cx.iface.draw_geometry.sheet_mesh.vertices.is_empty()
    {
        let morphed = morph_sheet_with_strain(
            &cx.iface.draw_geometry.sheet_mesh,
            &cx.iface.sheet_flat_uv,
            &cx.iface.map.plane,
            cx.s.flatten.value,
            cx.iface.half_buried_sasa_a2,
        );
        let to_local = cx.frame.to_local_matrix();
        let projected: Vec<(Pos2, f32)> = morphed
            .mesh
            .vertices
            .iter()
            .map(|&v| cx.camera.project(to_local.transform_point3(Vec3::from(v)), cx.rect))
            .collect();
        let face_alpha = sheet_alpha * pres.alphas.fill;
        let wf_alpha = sheet_alpha * pres.alphas.wireframe;
        let stroke = if pres.wireframe.enabled && wf_alpha > MIN_DRAW_ALPHA {
            Stroke::new(pres.wireframe.width_px.max(0.5), palette::with_alpha(cx.pal.chrome.ink, wf_alpha))
        } else {
            Stroke::NONE
        };
        for &[i0, i1, i2] in &morphed.mesh.triangles {
            let (u0, u1, u2) = (i0 as usize, i1 as usize, i2 as usize);
            let avg_strain =
                (morphed.vertex_strain[u0] + morphed.vertex_strain[u1] + morphed.vertex_strain[u2]) / 3.0;
            let fill = palette::with_alpha(
                cx.s.sheet_color.sample(cx.pal, avg_strain, cx.s.sheet_fixed_color),
                face_alpha,
            );
            let depth = (projected[u0].1 + projected[u1].1 + projected[u2].1) / 3.0;
            list.triangle([projected[u0].0, projected[u1].0, projected[u2].0], depth, fill, stroke);
        }
    }
    if cx.s.show_backbone {
        for_each_backbone_chain(cx, |pts, color, alpha, width| {
            let stroke = Stroke::new(width, palette::with_alpha(color, alpha));
            let projected: Vec<(Pos2, f32)> = pts.iter().map(|&p| cx.camera.project(p, cx.rect)).collect();
            for w in projected.windows(2) {
                list.segment(w[0].0, w[1].0, 0.5 * (w[0].1 + w[1].1), stroke);
            }
        });
    }
    if cx.s.territories.visible {
        let terr_fill_alpha = cx.s.territories.presentation.alphas.fill;
        for_each_territory(cx, selection, |terr, border_loops, mesh_pts, fill, border, _| {
            if let Some((color, alpha)) = fill {
                let eff_alpha = alpha * terr_fill_alpha;
                if eff_alpha > MIN_DRAW_ALPHA {
                    let projected_mesh: Vec<(Pos2, f32)> =
                        mesh_pts.iter().map(|&p| cx.camera.project(p, cx.rect)).collect();
                    let c = palette::with_alpha(color, eff_alpha);
                    for tri in &terr.contour_triangles {
                        let [i0, i1, i2] = tri.map(|i| i as usize);
                        if i0 < projected_mesh.len() && i1 < projected_mesh.len() && i2 < projected_mesh.len() {
                            let depth = (projected_mesh[i0].1 + projected_mesh[i1].1 + projected_mesh[i2].1) / 3.0;
                            list.triangle(
                                [projected_mesh[i0].0, projected_mesh[i1].0, projected_mesh[i2].0],
                                depth,
                                c,
                                Stroke::NONE,
                            );
                        }
                    }
                }
            }
            if let Some((color, alpha, width)) = border {
                let stroke = Stroke::new(width, palette::with_alpha(color, alpha));
                for border_pts in border_loops {
                    let projected: Vec<(Pos2, f32)> = border_pts.iter().map(|&p| cx.camera.project(p, cx.rect)).collect();
                    let n = projected.len();
                    for i in 0..n {
                        let (a, b) = (projected[i], projected[(i + 1) % n]);
                        list.segment(a.0, b.0, 0.5 * (a.1 + b.1), stroke);
                    }
                }
            }
        });
    }
    let edge_alpha_mul = cx.s.edges.presentation.alphas.fill;
    if edge_alpha_mul > MIN_DRAW_ALPHA {
        for_each_edge(cx, selection, |e, color, alpha, width| {
            let stroke = Stroke::new(width, palette::with_alpha(color, alpha * edge_alpha_mul));
            let (a, b) = (nodes[e.a.0 as usize], nodes[e.b.0 as usize]);
            list.segment(a.0, b.0, 0.5 * (a.1 + b.1), stroke);
        });
    }
    let atom_alpha_mul = cx.s.atoms.presentation.alphas.fill;
    for_each_atom(cx, selection, |idx, radius, fill, outline| {
        let (pos, depth) = nodes[idx];
        let fill_color = fill.map_or(Color32::TRANSPARENT, |(c, a)| palette::with_alpha(c, a * atom_alpha_mul));
        let stroke = outline.map_or(Stroke::NONE, |(c, a, w)| Stroke::new(w, palette::with_alpha(c, a * atom_alpha_mul)));
        if atom_alpha_mul > MIN_DRAW_ALPHA && (fill_color != Color32::TRANSPARENT || stroke != Stroke::NONE) {
            list.disc(pos, radius, depth, fill_color, stroke);
        }
    });
    list.paint(cx.painter);
}

/// Hinge line for the open-book butterfly, shown once the map is mostly flat and opened.
fn hinge_segment(cx: &Ctx) -> Option<([Vec3; 2], Color32, f32)> {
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
fn for_each_backbone_chain(cx: &Ctx, mut emit: impl FnMut(&[Vec3], Color32, f32, f32)) {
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
fn for_each_territory(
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
            let border = (width > 0.0).then(|| (palette::edge_color(border_base), alpha * TERRITORY_BORDER_ALPHA_SCALE, width));
            emit(terr, &border_loops, &mesh_pts, fill, border, side_idx);
        }
    }
}

/// Contact edges — first-shell springs within a side, and cross-interface contacts.
fn for_each_edge(cx: &Ctx, selection: &Selection, mut emit: impl FnMut(&InterfaceEdge, Color32, f32, f32)) {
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
        let (width_scale, alpha_scale) =
            if e.is_cross_interface { (1.0, CROSS_ARC_ALPHA_SCALE) } else { (INTRA_EDGE_WIDTH_SCALE, INTRA_EDGE_ALPHA_SCALE) };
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
fn for_each_atom(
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

/// Outlines in the highlight colour around the selected atom, contact edge (with its atoms) and
/// territory, thick; the same around whatever is under the pointer, thin. Only drawn items are
/// outlined.
fn paint_highlights(cx: &Ctx, selection: &Selection, nodes: &[(Pos2, f32)]) {
    let hover = Stroke::new(cx.highlight.hover_width_px, cx.highlight_color);
    let select = Stroke::new(cx.highlight.selection_width_px, cx.highlight_color);

    let territory = |residue: Option<ResidueIdx>, stroke: Stroke| {
        let Some(residue) = residue.filter(|_| cx.s.territories.visible) else { return };
        let Some(terr) = cx.iface.map.territories.iter().find(|t| t.global_residue == residue) else { return };
        if cx.s.side_alpha(terr.side) > MIN_DRAW_ALPHA {
            for ring in cx.territory_loops(terr) {
                let points = ring.into_iter().map(|p| cx.camera.project(p, cx.rect).0).collect();
                cx.painter.add(egui::Shape::closed_line(points, stroke));
            }
        }
    };
    territory(selection.selected_residue, select);
    territory(selection.hovered_residue, hover);

    if selection.selected_edge.is_some() || selection.hovered_edge.is_some() {
        for_each_edge(cx, selection, |e, _, _, width_pt| {
            let (Some(na), Some(nb)) = (cx.ds.node(e.a), cx.ds.node(e.b)) else { return };
            let (ga, gb) = (na.global_atom, nb.global_atom);
            let stroke = if selection.is_edge_selected(ga, gb) {
                select
            } else if selection.is_edge_hovered(ga, gb) {
                hover
            } else {
                return;
            };
            let (a, b) = (nodes[e.a.0 as usize].0, nodes[e.b.0 as usize].0);
            cx.painter.add(egui::Shape::closed_line(stadium(a, b, 0.5 * width_pt + OUTLINE_GAP_PX), stroke));
        });
    }

    let ring = |atom: AtomIdx, stroke: Stroke| {
        if !cx.s.atoms.visible {
            return;
        }
        let Some(node) = cx.ds.node_by_global_atom(atom) else { return };
        let radius = cx.atom_radius(node);
        if cx.s.side_alpha(node.side) > MIN_DRAW_ALPHA && radius > 0.0 {
            cx.painter.circle_stroke(nodes[node.idx.0 as usize].0, radius + OUTLINE_GAP_PX, stroke);
        }
    };
    let ends = |edge: Option<(AtomIdx, AtomIdx)>| edge.into_iter().flat_map(|(a, b)| [a, b]);
    for atom in selection.selected_atom.into_iter().chain(ends(selection.selected_edge)) {
        ring(atom, select);
    }
    for atom in selection.hovered_atom.into_iter().chain(ends(selection.hovered_edge)) {
        ring(atom, hover);
    }
}

/// The outline of a capsule of half-width `r` around segment `a`–`b`, as a closed polyline.
fn stadium(a: Pos2, b: Pos2, r: f32) -> Vec<Pos2> {
    const ARC_STEPS: usize = 10;
    let dir = (b - a).normalized();
    let dir = if dir.is_finite() && dir != egui::Vec2::ZERO { dir } else { egui::Vec2::X };
    let base = dir.angle();
    let arc = |center: Pos2, start: f32| {
        (0..=ARC_STEPS).map(move |i| {
            let t = start + std::f32::consts::PI * i as f32 / ARC_STEPS as f32;
            center + r * egui::Vec2::angled(t)
        })
    };
    // The end cap sweeps the far side of `b`, then the start cap the far side of `a`.
    let half_pi = std::f32::consts::FRAC_PI_2;
    arc(b, base - half_pi).chain(arc(a, base + half_pi)).collect()
}

/// A label's colour for the lens-independent cases: theme ink, fixed, or a metric's colormap at
/// `metric`'s normalized value.
fn label_color(cx: &Ctx, style: &LabelStyle, metric: Option<(ScalarMetric, f32)>) -> Color32 {
    match (style.color.lens, metric) {
        (_, Some((m, t))) => lenses::sample_metric_color(m, t, cx.pal),
        (LabelColorLens::Fixed, None) => style.color.fixed,
        _ => cx.pal.chrome.ink,
    }
}

/// Multiplier on a label's base font size: the `× scale`, times a data-driven factor in
/// `[0.75, 1.5]` when sized by a metric (normalized value `t`).
fn label_size_factor(style: &LabelStyle, t: Option<f32>) -> f32 {
    style.size_scale * t.map_or(1.0, |t| 0.75 + 0.75 * t)
}

/// Paints `text` anchored at `pos`, optionally over a rounded pill in the viewport colour.
#[allow(clippy::too_many_arguments)]
fn paint_label(cx: &Ctx, pos: Pos2, align: Align2, text: String, px: f32, color: Color32, pill: bool, alpha: f32) {
    let galley = cx.painter.layout_no_wrap(text, FontId::proportional(px), palette::with_alpha(color, alpha));
    let rect = align.anchor_size(pos, galley.size());
    if pill {
        let pad = vec2(0.4 * px, 0.1 * px);
        let bg = palette::with_alpha(cx.pal.chrome.viewport_bg, alpha * LABEL_PILL_ALPHA);
        cx.painter.rect_filled(rect.expand2(pad), 0.5 * rect.height() + pad.y, bg);
    }
    cx.painter.galley(rect.min, galley, Color32::PLACEHOLDER);
}

/// Topmost z-layer: territory and atom text labels painted above all polygons, edges, and atom discs.
fn paint_labels(cx: &Ctx, nodes: &[(Pos2, f32)]) {
    if cx.s.territories.labels.enabled {
        let terr_px = (cx.camera.zoom * TERRITORY_FONT_ZOOM_SCALE).clamp(TERRITORY_FONT_MIN_PX, TERRITORY_FONT_MAX_PX);
        let blend = cx.s.contour_sheet_blend.clamp(0.0, 0.99);
        for side in SIDE_PAINT_ORDER {
            let alpha = cx.s.side_alpha(side);
            if alpha <= MIN_DRAW_ALPHA {
                continue;
            }
            for terr in cx.iface.map.territories.iter().filter(|t| t.side == side && !t.contours.is_empty()) {
                if let Some(label_text) = lenses::format_territory_label(
                    terr,
                    &cx.iface.map.nodes,
                    &cx.iface.atom_meta,
                    &cx.s.territories.labels,
                ) {
                    let p_atom = Vec3::from(terr.label_center_3d);
                    let p_sheet = Vec3::from(terr.label_center_3d_sheet);
                    let label_3d = p_atom.lerp(p_sheet, blend).to_array();
                    let center_pos = cx.morph(label_3d, terr.label_center_uv, side).0;
                    let (label_pos, align) = match cx.s.territories.labels.position {
                        LabelPosition::Center => (center_pos, Align2::CENTER_CENTER),
                        LabelPosition::Top => {
                            let min_y = terr
                                .contours
                                .iter()
                                .flat_map(|ring| {
                                    ring.uv.iter().zip(&ring.atoms_3d).enumerate().map(|(i, (&uv, &pa))| {
                                        let pa = Vec3::from(pa);
                                        let ps = ring.sheet_3d.get(i).map_or(pa, |&p| Vec3::from(p));
                                        cx.morph(pa.lerp(ps, blend).to_array(), uv, side).0.y
                                    })
                                })
                                .fold(center_pos.y, f32::min);
                            (Pos2::new(center_pos.x, min_y - ATOM_LABEL_OFFSET_PX), Align2::CENTER_BOTTOM)
                        }
                    };
                    let style = &cx.s.territories.labels.style;
                    let nodes = &cx.iface.map.nodes;
                    let norm = |m: ScalarMetric| m.territory_norm(terr, nodes, cx.s.bfactor_mode, cx.lenses);
                    let color = match style.color.lens {
                        LabelColorLens::MatchFill if cx.s.territories.fill.lens != TerritoryColorLens::Off => {
                            lenses::territory_fill_color(
                                terr,
                                nodes,
                                &cx.iface.atom_meta,
                                cx.s.territories.fill.lens,
                                cx.s.territories.fill.fixed,
                                cx.s.bfactor_mode,
                                cx.lenses,
                                cx.pal,
                            )
                        }
                        LabelColorLens::MatchFill => cx.pal.sides.side(terr.side),
                        lens => label_color(cx, style, lens.scalar_metric().map(|m| (m, norm(m)))),
                    };
                    let px = terr_px * label_size_factor(style, style.size.scalar_metric().map(norm));
                    let alpha = alpha * TERRITORY_LABEL_ALPHA_SCALE;
                    paint_label(cx, label_pos, align, label_text, px, color, style.pill, alpha);
                }
            }
        }
    }

    if cx.s.atoms.labels.enabled {
        let atom_px = (cx.camera.zoom * ATOM_FONT_ZOOM_SCALE).clamp(ATOM_FONT_MIN_PX, ATOM_FONT_MAX_PX);
        let style = &cx.s.atoms.labels.style;
        for ((node, meta), &(pos, _)) in cx.iface.map.nodes.iter().zip(&cx.iface.atom_meta).zip(nodes) {
            let alpha = cx.s.side_alpha(node.side);
            if alpha <= MIN_DRAW_ALPHA {
                continue;
            }
            if let Some(label_text) = lenses::format_atom_label(node, meta, &cx.s.atoms.labels) {
                let (label_pos, align) = match cx.s.atoms.labels.position {
                    LabelPosition::Center => (pos, Align2::CENTER_CENTER),
                    LabelPosition::Top => {
                        let radius = cx.atom_radius(node);
                        (pos + vec2(0.0, -(radius + ATOM_LABEL_OFFSET_PX)), Align2::CENTER_BOTTOM)
                    }
                };
                let norm = |m: ScalarMetric| m.atom_norm(node, cx.s.bfactor_mode, cx.lenses);
                let color = match style.color.lens {
                    LabelColorLens::MatchFill if cx.s.atoms.fill.lens != ColorLens::Off => lenses::atom_fill_color(
                        node,
                        meta,
                        cx.s.atoms.fill.lens,
                        cx.s.atoms.fill.fixed,
                        cx.s.bfactor_mode,
                        cx.lenses,
                        cx.pal,
                    ),
                    LabelColorLens::MatchFill => cx.pal.sides.side(node.side),
                    lens => label_color(cx, style, lens.scalar_metric().map(|m| (m, norm(m)))),
                };
                let px = atom_px * label_size_factor(style, style.size.scalar_metric().map(norm));
                paint_label(cx, label_pos, align, label_text, px, color, style.pill, alpha * ATOM_LABEL_ALPHA_SCALE);
            }
        }
    }
}

#[cfg(test)]
mod tests {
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
