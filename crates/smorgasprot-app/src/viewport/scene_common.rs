//! Shared GPU mesh draw submission helper used by both `slice_scene` and `cartography_scene`.

use crate::render::{GpuMeshDraw, GpuMeshKey};
use crate::state::{PresentationStyle, SurfaceCulling};
use egui::Color32;
use glam::Vec3;
use smorgasprot_core::mesh::SurfaceMesh;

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
