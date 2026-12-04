//! Shared GPU mesh draw submission and generalized hover/selection highlight styling
//! used across `slice_scene`, `cartography_scene`, and future 3D workspaces.

use crate::render::{GpuMeshDraw, GpuMeshKey};
use crate::state::{HighlightParams, MeshShading, PresentationStyle, SurfaceCulling};
use crate::style::palette;
use egui::Color32;
use glam::Vec3;
use smorgasprot_core::mesh::SurfaceMesh;

/// Unified hover/selection visual emphasis for any 2D or 3D scene element.
///
/// Selected elements receive full `selection_tint` and `selection_width_px` silhouette outline;
/// hovered elements receive half `selection_tint` and `hover_width_px` outline.
#[derive(Copy, Clone, Debug, Default)]
pub struct MeshHighlight {
    pub tint_share: f32,
    pub outline_px: f32,
    pub color: Color32,
}

impl MeshHighlight {
    pub fn for_state(selected: bool, hovered: bool, params: &HighlightParams, color: Color32) -> Self {
        if selected {
            Self {
                tint_share: params.selection_tint,
                outline_px: params.selection_width_px,
                color,
            }
        } else if hovered {
            Self {
                tint_share: 0.5 * params.selection_tint,
                outline_px: params.hover_width_px,
                color,
            }
        } else {
            Self::default()
        }
    }

    #[inline]
    pub fn is_active(&self) -> bool {
        self.tint_share > 0.0 || self.outline_px > 0.0
    }

    /// Blends `base` toward `self.color` by `self.tint_share`.
    #[inline]
    pub fn tint(&self, base: Color32) -> Color32 {
        if self.tint_share > 0.0 {
            palette::tint(base, self.color, self.tint_share)
        } else {
            base
        }
    }

    /// Applies the fixed-pixel highlight silhouette outline onto an existing [`GpuMeshDraw`]
    /// (re-using the `outline.wgsl` "Display border" pass).
    pub fn apply_outline(&self, draw: &mut GpuMeshDraw<'_>) {
        if self.outline_px > 0.0 && self.color.a() > 0 {
            draw.show_faces = true;
            draw.border_width_px = self.outline_px;
            draw.border_color = self.color;
            draw.border_alpha = 1.0;
        }
    }
}

/// Translates a layer's [`PresentationStyle`] into a [`GpuMeshDraw`] and pushes it onto `mesh_draws`
/// when at least faces, wireframe, or silhouette border are visible.
#[allow(clippy::too_many_arguments)]
pub fn push_mesh_draw<'a, Q>(
    mesh_draws: &mut Vec<GpuMeshDraw<'a>>,
    key: GpuMeshKey,
    mesh: &'a SurfaceMesh,
    vertex_colors: Option<&'a [Color32]>,
    color_sig: u64,
    offset: Vec3,
    color: Color32,
    edge_color: Color32,
    base_alpha: f32,
    edge_base_alpha: f32,
    culling: SurfaceCulling,
    pres: &PresentationStyle<Q>,
    min_alpha: f32,
    zoom: f32,
) {
    let face_alpha = base_alpha * pres.alphas.fill;
    let wf_alpha = edge_base_alpha * pres.alphas.wireframe;
    let border_alpha = base_alpha * pres.alphas.border;
    let border_width_px = pres.border.effective_width_px(zoom);
    let has_border = border_width_px > 0.0 && pres.border.color.a() > 0 && border_alpha > min_alpha;
    let show_faces = face_alpha > min_alpha || has_border;
    let wf_width = if pres.wireframe.enabled && wf_alpha > min_alpha {
        pres.wireframe.width_px.max(0.5)
    } else {
        0.0
    };
    if !show_faces && wf_width <= 0.0 {
        return;
    }
    mesh_draws.push(GpuMeshDraw {
        key,
        mesh,
        vertex_colors,
        color_sig,
        offset,
        color,
        edge_color,
        alpha: if face_alpha > min_alpha { face_alpha } else { 0.0 },
        edge_alpha: wf_alpha,
        show_faces,
        wireframe_width_px: wf_width,
        culling,
        shading: pres.shading,
        border_width_px: if has_border { border_width_px } else { 0.0 },
        border_color: pres.border.color,
        border_alpha: if has_border { border_alpha } else { 0.0 },
    });
}

/// Pushes an outline-only [`GpuMeshDraw`] (alpha = 0, no wireframe) that feeds only the `outline.wgsl`
/// silhouette pass — ideal for outlining a single hovered/selected sub-mesh (e.g. one cavity).
#[allow(clippy::too_many_arguments)]
pub fn push_highlight_outline_draw<'a>(
    mesh_draws: &mut Vec<GpuMeshDraw<'a>>,
    key: GpuMeshKey,
    mesh: &'a SurfaceMesh,
    color_sig: u64,
    offset: Vec3,
    culling: SurfaceCulling,
    hl: MeshHighlight,
) {
    if hl.outline_px <= 0.0 || hl.color.a() == 0 || mesh.triangles.is_empty() {
        return;
    }
    mesh_draws.push(GpuMeshDraw {
        key,
        mesh,
        vertex_colors: None,
        color_sig,
        offset,
        color: Color32::TRANSPARENT,
        edge_color: Color32::TRANSPARENT,
        alpha: 0.0,
        edge_alpha: 0.0,
        show_faces: true,
        wireframe_width_px: 0.0,
        culling,
        shading: MeshShading::Unlit,
        border_width_px: hl.outline_px,
        border_color: hl.color,
        border_alpha: 1.0,
    });
}

/// Extracts a standalone [`SurfaceMesh`] from a contiguous vertex/triangle slice of `mesh`,
/// rebasing triangle indices to `0`.
pub fn extract_mesh_slice(
    mesh: &SurfaceMesh,
    vertex_range: (usize, usize),
    triangle_range: (usize, usize),
) -> SurfaceMesh {
    let (v0, v1) = (vertex_range.0, vertex_range.1.min(mesh.vertices.len()));
    let (t0, t1) = (triangle_range.0, triangle_range.1.min(mesh.triangles.len()));
    if v0 >= v1 || t0 >= t1 {
        return SurfaceMesh::default();
    }
    let base = v0 as u32;
    let vertices = mesh.vertices[v0..v1].to_vec();
    let normals = if v1 <= mesh.normals.len() {
        mesh.normals[v0..v1].to_vec()
    } else {
        vec![[0.0, 0.0, 1.0]; vertices.len()]
    };
    let triangles = mesh.triangles[t0..t1]
        .iter()
        .filter_map(|&[a, b, c]| {
            if (a as usize) >= v0 && (b as usize) >= v0 && (c as usize) >= v0 {
                Some([a - base, b - base, c - base])
            } else {
                None
            }
        })
        .collect();
    SurfaceMesh { vertices, normals, nearest_atom: Vec::new(), triangles }
}
