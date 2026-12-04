//! Public draw-command types, GPU vertex/instance POD layouts, and pure packing helpers.

use crate::state::{InterfaceDisplayMode, MeshShading, SurfaceCulling};
use egui::Color32;
use glam::Vec3;
use smorgasprot_core::mesh::SurfaceMesh;

/// Offscreen color format; must be `*Srgb` per `egui_wgpu::Renderer::register_native_texture`.
pub(super) const COLOR_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8UnormSrgb;
pub(super) const DEPTH_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Depth32Float;
pub(super) const WBOIT_ACCUM_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba16Float;
pub(super) const WBOIT_REVEAL_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::R8Unorm;
/// Depth textures read by shaders bind as unfilterable float (`texture_2d<f32>`), since naga's
/// GLSL backend (WebGL2) can't `textureLoad` a `texture_depth_2d`.
pub(super) const DEPTH_READ_SAMPLE_TYPE: wgpu::TextureSampleType =
    wgpu::TextureSampleType::Float { filterable: false };
/// Alpha at or above which a primitive is treated as opaque (depth-writing).
pub(super) const OPAQUE_ALPHA_THRESHOLD: f32 = 0.999;

/// Stable per-mesh cache identifier within a dataset.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum GpuMeshKey {
    Chain(usize),
    Boundary(usize, InterfaceDisplayMode),
    BoundaryEnvelopeSideB(usize),
    Ribbon(usize),
    Cartoon(usize),
    BallStickBonds(usize),
    BallStickSpheres(usize),
    Spheres(usize),
    InterfaceSpheres(usize),
    CartographySheet(usize),
    CartographyAtoms(usize, u8),
    CartographyEdges(usize, u8),
    CartographyTerritories(usize, u8),
    /// Outline-only sub-mesh overlay for hovered/selected sub-components (e.g. individual cavities).
    HighlightOverlay(u8),
}

/// One 3D mesh to draw this frame (chain surface, interface boundary, or 3D cartoon prism).
pub struct GpuMeshDraw<'a> {
    pub key: GpuMeshKey,
    pub mesh: &'a SurfaceMesh,
    /// Optional per-vertex base colors (`ContactEnvelope`); falls back to `Color32::WHITE` when `None`.
    pub vertex_colors: Option<&'a [Color32]>,
    /// Cache key for `vertex_colors` or procedural mesh parameters.
    pub color_sig: u64,
    pub offset: Vec3,
    pub color: Color32,
    pub edge_color: Color32,
    pub alpha: f32,
    pub edge_alpha: f32,
    pub show_faces: bool,
    pub wireframe_width_px: f32,
    pub culling: SurfaceCulling,
    pub shading: MeshShading,
    pub border_width_px: f32,
    pub border_color: Color32,
    pub border_alpha: f32,
}

/// One 3D screen-space-width capsule segment in plane-local coordinates.
#[derive(Clone, Copy, Debug)]
pub struct GpuLineDraw {
    pub a: Vec3,
    pub b: Vec3,
    pub prev: Option<Vec3>,
    pub next: Option<Vec3>,
    pub color: Color32,
    pub alpha: f32,
    pub width_pt: f32,
    /// Optional `[dash_on_pt, dash_off_pt]` pattern along screen-space length.
    pub dash: Option<[f32; 2]>,
    pub border_pt: f32,
    pub border_color: Color32,
    pub border_alpha: f32,
}

/// One 3D flat-filled unlit triangle in plane-local coordinates.
#[derive(Clone, Copy, Debug)]
pub struct GpuPolyTri {
    pub pts: [Vec3; 3],
    pub color: Color32,
    pub alpha: f32,
}

/// One 3D screen-space-radius outlined disc/sphere in plane-local coordinates.
#[derive(Clone, Copy, Debug)]
pub struct GpuDiscDraw {
    pub center: Vec3,
    pub radius_pt: f32,
    pub outline_pt: f32,
    pub fill_color: Color32,
    pub fill_alpha: f32,
    pub outline_color: Color32,
    pub outline_alpha: f32,
    pub shaded_3d: bool,
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
pub(super) struct GpuVertex {
    pub position: [f32; 3],
    pub face_normal: [f32; 3],
    pub vertex_normal: [f32; 3],
    pub color: [f32; 4],
    pub edge_color: [f32; 3],
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
pub(super) struct GpuLineInstance {
    pub a: [f32; 3],
    pub b: [f32; 3],
    pub prev: [f32; 3],
    pub next: [f32; 3],
    pub color: [f32; 4],
    // `width_pt`, `join_mask`, `dash_on_pt`, `dash_off_pt`.
    pub params: [f32; 4],
    pub border_color: [f32; 4],
    pub border_pt: f32,
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
pub(super) struct GpuDiscInstance {
    pub center: [f32; 3],
    pub radius_pt: f32,
    pub outline_pt: f32,
    pub fill_color: [f32; 4],
    pub outline_color: [f32; 4],
    pub shaded_3d: f32,
}

pub(super) fn culling_index(culling: SurfaceCulling) -> usize {
    match culling {
        SurfaceCulling::None => 0,
        SurfaceCulling::Backfaces => 1,
        SurfaceCulling::Frontfaces => 2,
    }
}

pub(super) fn cull_face(idx: usize) -> Option<wgpu::Face> {
    match idx {
        1 => Some(wgpu::Face::Back),
        2 => Some(wgpu::Face::Front),
        _ => None,
    }
}

pub(super) fn is_opaque_mesh(draw: &GpuMeshDraw<'_>) -> bool {
    draw.show_faces && draw.alpha >= OPAQUE_ALPHA_THRESHOLD
}

pub(super) fn shading_code(shading: MeshShading) -> f32 {
    match shading {
        MeshShading::Flat => 0.0,
        MeshShading::Smooth => 1.0,
        MeshShading::Unlit => 2.0,
    }
}

pub(super) fn unmultiplied_rgba(c: Color32, extra_alpha: f32) -> [f32; 4] {
    let [r, g, b, a] = c.to_srgba_unmultiplied();
    [
        r as f32 / 255.0,
        g as f32 / 255.0,
        b as f32 / 255.0,
        ((a as f32 / 255.0) * extra_alpha).clamp(0.0, 1.0),
    ]
}

fn srgb_u8_to_linear(u: u8) -> f64 {
    let x = u as f64 / 255.0;
    if x <= 0.04045 { x / 12.92 } else { ((x + 0.055) / 1.055).powf(2.4) }
}

/// Opaque, except a fully transparent `c` clears to nothing (transparent PNG capture).
pub(super) fn srgb_color_to_linear_wgpu(c: Color32) -> wgpu::Color {
    if c.a() == 0 {
        return wgpu::Color::TRANSPARENT;
    }
    let [r, g, b, _] = c.to_srgba_unmultiplied();
    wgpu::Color {
        r: srgb_u8_to_linear(r),
        g: srgb_u8_to_linear(g),
        b: srgb_u8_to_linear(b),
        a: 1.0,
    }
}

pub(super) fn pack_camera_uniform(
    vp: glam::Mat4,
    frame: glam::Mat4,
    depth_info: [f32; 4],
    viewport: [f32; 4],
    light_view: [f32; 4],
    view_world: [f32; 4],
) -> [f32; 48] {
    let mut out = [0.0_f32; 48];
    out[..16].copy_from_slice(&vp.to_cols_array());
    out[16..32].copy_from_slice(&frame.to_cols_array());
    out[32..36].copy_from_slice(&depth_info);
    out[36..40].copy_from_slice(&viewport);
    out[40..44].copy_from_slice(&light_view);
    out[44..48].copy_from_slice(&view_world);
    out
}
