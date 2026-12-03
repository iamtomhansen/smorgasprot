//! Offscreen render targets (base color/depth, WBOIT, depth-peeling, and silhouette outlines).

use super::types::{COLOR_FORMAT, DEPTH_FORMAT, WBOIT_ACCUM_FORMAT, WBOIT_REVEAL_FORMAT};

pub(super) struct WboitTargets {
    pub accum_view: wgpu::TextureView,
    pub reveal_view: wgpu::TextureView,
    pub composite_bind_group: wgpu::BindGroup,
}

pub(super) struct PeelTargets {
    pub depth_views: [wgpu::TextureView; 2],
    pub depth_bind_groups: [wgpu::BindGroup; 2],
    pub peel_color_view: wgpu::TextureView,
    pub peel_color_bg: wgpu::BindGroup,
    pub peel_accum_view: wgpu::TextureView,
    pub peel_accum_bg: wgpu::BindGroup,
}

pub(super) struct OutlineTargets {
    pub id_view: wgpu::TextureView,
    pub depth_view: wgpu::TextureView,
    pub composite_bg: wgpu::BindGroup,
}

/// Offscreen render target, resized to match the viewport rect.
pub(super) struct Target {
    pub color_view: wgpu::TextureView,
    pub opaque_depth_view: wgpu::TextureView,
    pub texture_id: egui::TextureId,
    pub size: (u32, u32),
    pub wboit: Option<WboitTargets>,
    pub peel: Option<PeelTargets>,
    pub outline: Option<OutlineTargets>,
}

fn make_2d_render_texture(
    device: &wgpu::Device,
    extent: wgpu::Extent3d,
    label: &str,
    format: wgpu::TextureFormat,
) -> wgpu::TextureView {
    device
        .create_texture(&wgpu::TextureDescriptor {
            label: Some(label),
            size: extent,
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::TEXTURE_BINDING,
            view_formats: &[],
        })
        .create_view(&wgpu::TextureViewDescriptor::default())
}

impl Target {
    /// (Re)creates the offscreen base color + opaque depth target if `size` changed.
    pub fn ensure(target: &mut Option<Self>, render_state: &egui_wgpu::RenderState, size: (u32, u32)) {
        if target.as_ref().is_some_and(|t| t.size == size) {
            return;
        }
        let device = &render_state.device;
        let extent = wgpu::Extent3d { width: size.0, height: size.1, depth_or_array_layers: 1 };
        let color_view = make_2d_render_texture(device, extent, "gpu_surface_color", COLOR_FORMAT);
        let opaque_depth_view = make_2d_render_texture(device, extent, "gpu_surface_opaque_depth", DEPTH_FORMAT);

        let mut renderer = render_state.renderer.write();
        let texture_id = match target {
            Some(prev) => {
                renderer.update_egui_texture_from_wgpu_texture(
                    device,
                    &color_view,
                    wgpu::FilterMode::Linear,
                    prev.texture_id,
                );
                prev.texture_id
            }
            None => renderer.register_native_texture(device, &color_view, wgpu::FilterMode::Linear),
        };
        drop(renderer);
        *target = Some(Self {
            color_view,
            opaque_depth_view,
            texture_id,
            size,
            wboit: None,
            peel: None,
            outline: None,
        });
    }

    pub fn ensure_outline(
        &mut self,
        device: &wgpu::Device,
        bgl: &wgpu::BindGroupLayout,
        outline_buf: &wgpu::Buffer,
    ) {
        if self.outline.is_some() {
            return;
        }
        let extent = wgpu::Extent3d { width: self.size.0, height: self.size.1, depth_or_array_layers: 1 };
        let id_view = make_2d_render_texture(device, extent, "gpu_outline_id", wgpu::TextureFormat::Rgba8Unorm);
        let depth_view = make_2d_render_texture(device, extent, "gpu_outline_depth", DEPTH_FORMAT);
        let composite_bg = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("gpu_outline_composite_bg"),
            layout: bgl,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::TextureView(&id_view) },
                wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::TextureView(&depth_view) },
                wgpu::BindGroupEntry { binding: 2, resource: outline_buf.as_entire_binding() },
                wgpu::BindGroupEntry {
                    binding: 3,
                    resource: wgpu::BindingResource::TextureView(&self.opaque_depth_view),
                },
            ],
        });
        self.outline = Some(OutlineTargets { id_view, depth_view, composite_bg });
    }

    pub fn ensure_wboit(&mut self, device: &wgpu::Device, bgl: &wgpu::BindGroupLayout) {
        if self.wboit.is_some() {
            return;
        }
        let extent = wgpu::Extent3d { width: self.size.0, height: self.size.1, depth_or_array_layers: 1 };
        let accum_view = make_2d_render_texture(device, extent, "gpu_wboit_accum", WBOIT_ACCUM_FORMAT);
        let reveal_view = make_2d_render_texture(device, extent, "gpu_wboit_reveal", WBOIT_REVEAL_FORMAT);
        let composite_bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("gpu_wboit_composite_bg"),
            layout: bgl,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::TextureView(&accum_view) },
                wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::TextureView(&reveal_view) },
            ],
        });
        self.wboit = Some(WboitTargets { accum_view, reveal_view, composite_bind_group });
    }

    pub fn ensure_peel(
        &mut self,
        device: &wgpu::Device,
        peel_depth_bgl: &wgpu::BindGroupLayout,
        copy_bgl: &wgpu::BindGroupLayout,
    ) {
        if self.peel.is_some() {
            return;
        }
        let extent = wgpu::Extent3d { width: self.size.0, height: self.size.1, depth_or_array_layers: 1 };
        let depth_views = [
            make_2d_render_texture(device, extent, "gpu_peel_depth_0", DEPTH_FORMAT),
            make_2d_render_texture(device, extent, "gpu_peel_depth_1", DEPTH_FORMAT),
        ];
        // Bind group for peel pass `k % 2` reads the opposite peel depth (`(k + 1) % 2`).
        let depth_bind_groups = std::array::from_fn(|p| {
            device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("gpu_peel_depth_bg"),
                layout: peel_depth_bgl,
                entries: &[
                    wgpu::BindGroupEntry {
                        binding: 0,
                        resource: wgpu::BindingResource::TextureView(&depth_views[(p + 1) % 2]),
                    },
                    wgpu::BindGroupEntry {
                        binding: 1,
                        resource: wgpu::BindingResource::TextureView(&self.opaque_depth_view),
                    },
                ],
            })
        });
        let peel_color_view = make_2d_render_texture(device, extent, "gpu_peel_color", COLOR_FORMAT);
        let peel_accum_view = make_2d_render_texture(device, extent, "gpu_peel_accum", COLOR_FORMAT);
        let make_copy_bg = |label: &str, view: &wgpu::TextureView| {
            device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some(label),
                layout: copy_bgl,
                entries: &[wgpu::BindGroupEntry {
                    binding: 0,
                    resource: wgpu::BindingResource::TextureView(view),
                }],
            })
        };
        let peel_color_bg = make_copy_bg("gpu_peel_color_bg", &peel_color_view);
        let peel_accum_bg = make_copy_bg("gpu_peel_accum_bg", &peel_accum_view);
        self.peel = Some(PeelTargets {
            depth_views,
            depth_bind_groups,
            peel_color_view,
            peel_color_bg,
            peel_accum_view,
            peel_accum_bg,
        });
    }
}
