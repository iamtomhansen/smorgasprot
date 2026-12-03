//! GPU-rendered 3D scene (`meshes`, `polys`, `lines`, `discs`) on a shared depth-tested `wgpu` pipeline.
//!
//! Renders opaque geometry first into `color + opaque_depth`, then resolves translucent geometry
//! across all primitive types using [`TransparencyMode`] (`Wboit`, `DepthPeeling`, or `CentroidSorted`),
//! and finally composites any screen-space silhouette outlines.

use super::buffers::{InstanceBuffer, MeshCache};
use super::pipelines::GpuPipelines;
use super::targets::Target;
use super::types::{
    GpuDiscInstance, GpuLineInstance, GpuVertex, OPAQUE_ALPHA_THRESHOLD, culling_index,
    is_opaque_mesh, pack_camera_uniform, shading_code, srgb_color_to_linear_wgpu, unmultiplied_rgba,
};
pub use super::types::{GpuDiscDraw, GpuLineDraw, GpuMeshDraw, GpuMeshKey, GpuPolyTri};
use crate::camera::CameraState;
use crate::state::{MeshShading, RenderBackend, TransparencyMode};
use egui::{Color32, Rect};
use glam::Vec3;
use wgpu::util::DeviceExt;

pub struct GpuSurfaceRenderer {
    render_state: egui_wgpu::RenderState,
    pipelines: GpuPipelines,
    camera_buf: wgpu::Buffer,
    camera_bind_group: wgpu::BindGroup,
    poly_style_bind_group: wgpu::BindGroup,
    outline_buf: wgpu::Buffer,
    poly_buf: InstanceBuffer,
    line_buf: InstanceBuffer,
    disc_buf: InstanceBuffer,
    target: Option<Target>,
    meshes: MeshCache,
}

impl Drop for GpuSurfaceRenderer {
    fn drop(&mut self) {
        if let Some(target) = self.target.take() {
            self.render_state.renderer.write().free_texture(&target.texture_id);
        }
    }
}

impl GpuSurfaceRenderer {
    /// Builds mesh, line, disc, and transparency compositing pipelines from `cc.wgpu_render_state`.
    pub fn new(render_state: &egui_wgpu::RenderState) -> Self {
        let device = &render_state.device;
        let pipelines = GpuPipelines::new(render_state);

        let outline_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("gpu_outline_buf"),
            contents: &vec![0u8; 256 * 32],
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        });
        let camera_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("gpu_surface_camera_buf"),
            contents: bytemuck::cast_slice(&pack_camera_uniform(
                glam::Mat4::IDENTITY,
                glam::Mat4::IDENTITY,
                [0.0, 1.0, 1.0, 1e-5],
                [1.0, 1.0, 1.0, 0.0],
                [0.3, 0.5, 0.8, 0.0],
                [0.0, 0.0, 1.0, 0.0],
            )),
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        });
        let camera_bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("gpu_surface_camera_bg"),
            layout: &pipelines.camera_bgl,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: camera_buf.as_entire_binding(),
            }],
        });

        let poly_style: [f32; 16] = [
            0.0, 0.0, 0.0, 0.0,
            1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 0.0,
            1.0, shading_code(MeshShading::Unlit), 0.0, 1.0,
        ];
        let poly_style_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("gpu_surface_poly_style"),
            contents: bytemuck::cast_slice(&poly_style),
            usage: wgpu::BufferUsages::UNIFORM,
        });
        let poly_style_bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("gpu_surface_poly_style_bg"),
            layout: &pipelines.mesh_bgl,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: poly_style_buf.as_entire_binding(),
            }],
        });

        Self {
            render_state: render_state.clone(),
            pipelines,
            camera_buf,
            camera_bind_group,
            poly_style_bind_group,
            outline_buf,
            poly_buf: InstanceBuffer::new(),
            line_buf: InstanceBuffer::new(),
            disc_buf: InstanceBuffer::new(),
            target: None,
            meshes: MeshCache::new(),
        }
    }

    /// True when the adapter supports WBOIT (blendable `Rgba16Float` and independent per-target blend).
    pub fn wboit_supported(&self) -> bool {
        self.pipelines.wboit_meshes.is_some()
    }

    /// Whether the viewport draws surfaces with this renderer (else the CPU `DrawList` path).
    pub fn enabled_for(&self, backend: RenderBackend) -> bool {
        match backend {
            // GPU surfaces currently render blank on WebGL2, so Auto avoids them on any GL adapter.
            RenderBackend::Auto => self.render_state.adapter.get_info().backend != wgpu::Backend::Gl,
            RenderBackend::Wgpu | RenderBackend::WgpuGl => true,
            RenderBackend::Cpu => false,
        }
    }

    /// Graphics API the adapter runs on, for display.
    pub fn api_name(&self) -> &'static str {
        match self.render_state.adapter.get_info().backend {
            wgpu::Backend::Vulkan => "Vulkan",
            wgpu::Backend::Metal => "Metal",
            wgpu::Backend::Dx12 => "DX12",
            wgpu::Backend::Gl if cfg!(target_arch = "wasm32") => "WebGL2",
            wgpu::Backend::Gl => "OpenGL",
            wgpu::Backend::BrowserWebGpu => "WebGPU",
            wgpu::Backend::Empty => "none",
        }
    }

    /// Renders `meshes`, `polys`, `lines`, and `discs` into one shared depth-tested offscreen target.
    #[allow(clippy::too_many_arguments)]
    pub fn render(
        &mut self,
        rect: Rect,
        pixels_per_point: f32,
        viewport_bg: Color32,
        camera: &CameraState,
        frame_to_local: glam::Mat4,
        dataset_instance_id: u64,
        draw_gen: u64,
        transparency: TransparencyMode,
        peel_layers: u8,
        mesh_draws: &[GpuMeshDraw<'_>],
        poly_draws: &[GpuPolyTri],
        line_draws: &[GpuLineDraw],
        disc_draws: &[GpuDiscDraw],
    ) -> Option<egui::TextureId> {
        if (mesh_draws.is_empty() && poly_draws.is_empty() && line_draws.is_empty() && disc_draws.is_empty())
            || !rect.is_finite()
            || rect.width() <= 0.0
            || rect.height() <= 0.0
            || !pixels_per_point.is_finite()
            || pixels_per_point <= 0.0
        {
            return None;
        }
        let max_dim = self.render_state.device.limits().max_texture_dimension_2d.max(1);
        let size = (
            ((rect.width() * pixels_per_point).round() as u32).clamp(1, max_dim),
            ((rect.height() * pixels_per_point).round() as u32).clamp(1, max_dim),
        );
        Target::ensure(&mut self.target, &self.render_state, size);
        self.meshes.retain_dataset(dataset_instance_id);

        let device = self.render_state.device.clone();
        let queue = self.render_state.queue.clone();
        let mut opaque_meshes = Vec::with_capacity(mesh_draws.len());
        let mut translucent_meshes: Vec<(f32, usize)> = Vec::new();
        let mut outlined_meshes: Vec<usize> = Vec::new();
        let mut outline_colors = [[0.0_f32; 4]; 256];
        let mut outline_widths = [[0.0_f32; 4]; 256];
        let mut max_outline_px = 0.0_f32;
        let mut next_outline_id = 1_usize;
        let mut view_z_min = f32::INFINITY;
        let mut view_z_max = f32::NEG_INFINITY;

        for (idx, draw) in mesh_draws.iter().enumerate() {
            let cache_key = (dataset_instance_id, draw.key);
            self.meshes.ensure(&device, &self.pipelines.mesh_bgl, cache_key, draw, draw_gen);
            let entry = self.meshes.get(&cache_key);
            if entry.vertex_count == 0 {
                continue;
            }
            let outline_id = if draw.show_faces
                && draw.border_width_px > 0.0
                && draw.border_color.a() > 0
                && draw.border_alpha > 0.004
                && next_outline_id < 256
            {
                let id = next_outline_id;
                next_outline_id += 1;
                let w_px = (draw.border_width_px * pixels_per_point).clamp(0.0, 48.0);
                let col = unmultiplied_rgba(draw.border_color, draw.border_alpha);
                if col[3] > 0.004 && w_px > 0.0 {
                    outline_colors[id] = col;
                    outline_widths[id][0] = w_px;
                    max_outline_px = max_outline_px.max(w_px);
                    outlined_meshes.push(idx);
                    id as f32
                } else {
                    0.0
                }
            } else {
                0.0
            };
            let [r, g, b, _] = draw.color.to_array();
            let [er, eg, eb, _] = draw.edge_color.to_array();
            let style = [
                draw.offset.x,
                draw.offset.y,
                draw.offset.z,
                outline_id,
                r as f32 / 255.0,
                g as f32 / 255.0,
                b as f32 / 255.0,
                draw.alpha.clamp(0.0, 1.0),
                er as f32 / 255.0,
                eg as f32 / 255.0,
                eb as f32 / 255.0,
                draw.wireframe_width_px.max(0.0),
                if draw.show_faces { 1.0 } else { 0.0 },
                shading_code(draw.shading),
                draw.edge_alpha.clamp(0.0, 1.0),
                0.0,
            ];
            queue.write_buffer(&entry.style_buf, 0, bytemuck::cast_slice(&style));

            let local_c = frame_to_local.transform_point3(entry.center) + draw.offset;
            let view_z = camera.rotate(local_c - camera.origin).z;
            view_z_min = view_z_min.min(view_z - entry.radius);
            view_z_max = view_z_max.max(view_z + entry.radius);

            if is_opaque_mesh(draw) {
                opaque_meshes.push(idx);
            } else {
                translucent_meshes.push((view_z, idx));
            }
        }

        // Partition filled triangles, lines, and discs into `[opaque..., translucent...]`.
        let (opaque_poly_vert_count, total_poly_vert_count) =
            self.upload_polys(&device, &queue, camera, poly_draws, &mut view_z_min, &mut view_z_max);
        let (opaque_line_count, total_line_count) =
            self.upload_lines(&device, &queue, camera, line_draws, &mut view_z_min, &mut view_z_max);
        let (opaque_disc_count, total_disc_count) =
            self.upload_discs(&device, &queue, camera, disc_draws, &mut view_z_min, &mut view_z_max);

        if opaque_meshes.is_empty()
            && translucent_meshes.is_empty()
            && total_poly_vert_count == 0
            && total_line_count == 0
            && total_disc_count == 0
        {
            return None;
        }

        if !view_z_min.is_finite() || !view_z_max.is_finite() {
            view_z_min = -32.0;
            view_z_max = 32.0;
        }
        let half_depth_a = view_z_min.abs().max(view_z_max.abs()).max(32.0) + 16.0;
        let vp = camera.view_projection_matrix(rect, half_depth_a);
        let clip_z_near = 0.5 - 0.5 * (view_z_max / half_depth_a);
        let clip_z_far = 0.5 - 0.5 * (view_z_min / half_depth_a);
        let inv_clip_z_span = 1.0 / (clip_z_far - clip_z_near).max(1e-5);
        let peel_z_eps = (0.03 / (2.0 * half_depth_a)).clamp(2e-6, 5e-4);
        let r_clip_z_per_pt = 0.5 / (camera.zoom.max(1e-4) * half_depth_a);
        let world_light = Vec3::new(0.3, 0.5, 0.8).normalize();
        let local_light = frame_to_local.transform_vector3(world_light);
        let view_light = camera.rotate(local_light).normalize_or(world_light);
        let frame_rot = glam::Mat3::from_mat4(frame_to_local);
        let view_world = (frame_rot.transpose() * camera.view_direction_local()).normalize_or(Vec3::Z);
        let camera_data = pack_camera_uniform(
            vp,
            frame_to_local,
            [clip_z_near, clip_z_far, inv_clip_z_span, peel_z_eps],
            [rect.width(), rect.height(), 1.0 / pixels_per_point, r_clip_z_per_pt],
            [view_light.x, view_light.y, view_light.z, 0.0],
            [view_world.x, view_world.y, view_world.z, 0.0],
        );
        queue.write_buffer(&self.camera_buf, 0, bytemuck::cast_slice(&camera_data));

        let mode = match transparency {
            TransparencyMode::Wboit if self.pipelines.wboit_meshes.is_some() => TransparencyMode::Wboit,
            TransparencyMode::Wboit => TransparencyMode::DepthPeeling,
            other => other,
        };

        let has_translucent = !translucent_meshes.is_empty()
            || total_poly_vert_count > opaque_poly_vert_count
            || total_line_count > opaque_line_count
            || total_disc_count > opaque_disc_count;
        if has_translucent {
            let target = self.target.as_mut().expect("Target::ensure sets target");
            match mode {
                TransparencyMode::Wboit => target.ensure_wboit(&device, &self.pipelines.wboit_composite_bgl),
                TransparencyMode::DepthPeeling => {
                    target.ensure_peel(&device, &self.pipelines.peel_depth_bgl, &self.pipelines.copy_bgl);
                }
                TransparencyMode::CentroidSorted => {}
            }
        }
        if !outlined_meshes.is_empty() {
            outline_widths[0][1] = max_outline_px;
            queue.write_buffer(&self.outline_buf, 0, bytemuck::cast_slice(&outline_colors));
            queue.write_buffer(&self.outline_buf, (256 * 16) as u64, bytemuck::cast_slice(&outline_widths));
            let target = self.target.as_mut().expect("Target::ensure sets target");
            target.ensure_outline(&device, &self.pipelines.outline_bgl, &self.outline_buf);
        }

        let target = self.target.as_ref().expect("Target::ensure always sets it");
        let clear_bg = srgb_color_to_linear_wgpu(viewport_bg);
        let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
            label: Some("gpu_surface_encoder"),
        });

        let draw_meshes = |pass: &mut wgpu::RenderPass<'_>, pipelines: &[wgpu::RenderPipeline; 3], indices: &[usize]| {
            for &idx in indices {
                let draw = &mesh_draws[idx];
                let entry = self.meshes.get(&(dataset_instance_id, draw.key));
                if let Some(vb) = &entry.vertex_buf {
                    pass.set_pipeline(&pipelines[culling_index(draw.culling)]);
                    pass.set_bind_group(1, &entry.style_bind_group, &[]);
                    pass.set_vertex_buffer(0, vb.slice(..));
                    pass.draw(0..entry.vertex_count, 0..1);
                }
            }
        };
        let draw_polys = |pass: &mut wgpu::RenderPass<'_>, pipeline: &wgpu::RenderPipeline, start: u32, end: u32| {
            if end > start
                && let Some(vb) = &self.poly_buf.buf
            {
                pass.set_pipeline(pipeline);
                pass.set_bind_group(1, &self.poly_style_bind_group, &[]);
                pass.set_vertex_buffer(0, vb.slice(..));
                pass.draw(start..end, 0..1);
            }
        };
        let draw_instanced = |pass: &mut wgpu::RenderPass<'_>,
                              pipeline: &wgpu::RenderPipeline,
                              buf: &Option<wgpu::Buffer>,
                              start: u32,
                              end: u32| {
            if end > start
                && let Some(vb) = buf
            {
                pass.set_pipeline(pipeline);
                pass.set_vertex_buffer(0, vb.slice(..));
                pass.draw(0..6, start..end);
            }
        };

        // Pass 1: Clear offscreen color to viewport_bg + opaque depth, and render opaque geometry.
        {
            let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("gpu_opaque_pass"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &target.color_view,
                    resolve_target: None,
                    ops: wgpu::Operations { load: wgpu::LoadOp::Clear(clear_bg), store: wgpu::StoreOp::Store },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &target.opaque_depth_view,
                    depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Clear(1.0), store: wgpu::StoreOp::Store }),
                    stencil_ops: None,
                }),
                timestamp_writes: None,
                occlusion_query_set: None,
            });
            pass.set_bind_group(0, &self.camera_bind_group, &[]);
            draw_meshes(&mut pass, &self.pipelines.opaque_meshes, &opaque_meshes);
            draw_polys(&mut pass, &self.pipelines.opaque_meshes[0], 0, opaque_poly_vert_count);
            draw_instanced(&mut pass, &self.pipelines.lines.opaque, &self.line_buf.buf, 0, opaque_line_count);
            draw_instanced(&mut pass, &self.pipelines.discs.opaque, &self.disc_buf.buf, 0, opaque_disc_count);
        }

        // Pass 2: Translucent geometry resolved via the selected transparency mode.
        if has_translucent {
            let trans_idx: Vec<usize> = match mode {
                TransparencyMode::CentroidSorted => {
                    translucent_meshes.sort_by(|a, b| a.0.total_cmp(&b.0));
                    translucent_meshes.iter().map(|&(_, idx)| idx).collect()
                }
                TransparencyMode::Wboit | TransparencyMode::DepthPeeling => {
                    translucent_meshes.iter().map(|&(_, idx)| idx).collect()
                }
            };

            match mode {
                TransparencyMode::CentroidSorted => {
                    let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                        label: Some("gpu_sorted_translucent_pass"),
                        color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                            view: &target.color_view,
                            resolve_target: None,
                            ops: wgpu::Operations { load: wgpu::LoadOp::Load, store: wgpu::StoreOp::Store },
                        })],
                        depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                            view: &target.opaque_depth_view,
                            depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Load, store: wgpu::StoreOp::Store }),
                            stencil_ops: None,
                        }),
                        timestamp_writes: None,
                        occlusion_query_set: None,
                    });
                    pass.set_bind_group(0, &self.camera_bind_group, &[]);
                    draw_meshes(&mut pass, &self.pipelines.sorted_meshes, &trans_idx);
                    draw_polys(&mut pass, &self.pipelines.sorted_meshes[0], opaque_poly_vert_count, total_poly_vert_count);
                    draw_instanced(&mut pass, &self.pipelines.lines.sorted, &self.line_buf.buf, opaque_line_count, total_line_count);
                    draw_instanced(&mut pass, &self.pipelines.discs.sorted, &self.disc_buf.buf, opaque_disc_count, total_disc_count);
                }
                TransparencyMode::Wboit => {
                    let wboit = target.wboit.as_ref().expect("wboit targets ensured");
                    let wboit_pipelines = self.pipelines.wboit_meshes.as_ref().expect("wboit pipelines checked");
                    {
                        let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                            label: Some("gpu_wboit_accum_pass"),
                            color_attachments: &[
                                Some(wgpu::RenderPassColorAttachment {
                                    view: &wboit.accum_view,
                                    resolve_target: None,
                                    ops: wgpu::Operations { load: wgpu::LoadOp::Clear(wgpu::Color::TRANSPARENT), store: wgpu::StoreOp::Store },
                                }),
                                Some(wgpu::RenderPassColorAttachment {
                                    view: &wboit.reveal_view,
                                    resolve_target: None,
                                    ops: wgpu::Operations { load: wgpu::LoadOp::Clear(wgpu::Color::WHITE), store: wgpu::StoreOp::Store },
                                }),
                            ],
                            depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                                view: &target.opaque_depth_view,
                                depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Load, store: wgpu::StoreOp::Store }),
                                stencil_ops: None,
                            }),
                            timestamp_writes: None,
                            occlusion_query_set: None,
                        });
                        pass.set_bind_group(0, &self.camera_bind_group, &[]);
                        draw_meshes(&mut pass, wboit_pipelines, &trans_idx);
                        draw_polys(&mut pass, &wboit_pipelines[0], opaque_poly_vert_count, total_poly_vert_count);
                        if let Some(lp) = &self.pipelines.lines.wboit {
                            draw_instanced(&mut pass, lp, &self.line_buf.buf, opaque_line_count, total_line_count);
                        }
                        if let Some(dp) = &self.pipelines.discs.wboit {
                            draw_instanced(&mut pass, dp, &self.disc_buf.buf, opaque_disc_count, total_disc_count);
                        }
                    }
                    {
                        let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                            label: Some("gpu_wboit_composite_pass"),
                            color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                                view: &target.color_view,
                                resolve_target: None,
                                ops: wgpu::Operations { load: wgpu::LoadOp::Load, store: wgpu::StoreOp::Store },
                            })],
                            depth_stencil_attachment: None,
                            timestamp_writes: None,
                            occlusion_query_set: None,
                        });
                        pass.set_pipeline(&self.pipelines.wboit_composite);
                        pass.set_bind_group(0, &wboit.composite_bind_group, &[]);
                        pass.draw(0..3, 0..1);
                    }
                }
                TransparencyMode::DepthPeeling => {
                    let peel = target.peel.as_ref().expect("peel targets ensured");
                    // Clear previous peel depth to `0.0` so layer 0 keeps all front-most translucent fragments.
                    {
                        let _clear_prev = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                            label: Some("gpu_peel_clear_init_depth"),
                            color_attachments: &[],
                            depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                                view: &peel.depth_views[1],
                                depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Clear(0.0), store: wgpu::StoreOp::Store }),
                                stencil_ops: None,
                            }),
                            timestamp_writes: None,
                            occlusion_query_set: None,
                        });
                    }
                    let layers = peel_layers.clamp(1, 12) as usize;
                    for layer in 0..layers {
                        let slot = layer % 2;
                        {
                            let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                                label: Some("gpu_peel_layer_pass"),
                                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                                    view: &peel.peel_color_view,
                                    resolve_target: None,
                                    ops: wgpu::Operations { load: wgpu::LoadOp::Clear(wgpu::Color::TRANSPARENT), store: wgpu::StoreOp::Store },
                                })],
                                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                                    view: &peel.depth_views[slot],
                                    depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Clear(1.0), store: wgpu::StoreOp::Store }),
                                    stencil_ops: None,
                                }),
                                timestamp_writes: None,
                                occlusion_query_set: None,
                            });
                            pass.set_bind_group(0, &self.camera_bind_group, &[]);
                            pass.set_bind_group(2, &peel.depth_bind_groups[slot], &[]);
                            draw_meshes(&mut pass, &self.pipelines.peel_meshes, &trans_idx);
                            draw_polys(&mut pass, &self.pipelines.peel_meshes[0], opaque_poly_vert_count, total_poly_vert_count);
                            pass.set_bind_group(1, &peel.depth_bind_groups[slot], &[]);
                            draw_instanced(&mut pass, &self.pipelines.lines.peel, &self.line_buf.buf, opaque_line_count, total_line_count);
                            draw_instanced(&mut pass, &self.pipelines.discs.peel, &self.disc_buf.buf, opaque_disc_count, total_disc_count);
                        }
                        {
                            let accum_load = if layer == 0 {
                                wgpu::LoadOp::Clear(wgpu::Color::TRANSPARENT)
                            } else {
                                wgpu::LoadOp::Load
                            };
                            let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                                label: Some("gpu_peel_under_composite"),
                                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                                    view: &peel.peel_accum_view,
                                    resolve_target: None,
                                    ops: wgpu::Operations { load: accum_load, store: wgpu::StoreOp::Store },
                                })],
                                depth_stencil_attachment: None,
                                timestamp_writes: None,
                                occlusion_query_set: None,
                            });
                            pass.set_pipeline(&self.pipelines.peel_under);
                            pass.set_bind_group(0, &peel.peel_color_bg, &[]);
                            pass.draw(0..3, 0..1);
                        }
                    }
                    {
                        let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                            label: Some("gpu_peel_over_composite"),
                            color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                                view: &target.color_view,
                                resolve_target: None,
                                ops: wgpu::Operations { load: wgpu::LoadOp::Load, store: wgpu::StoreOp::Store },
                            })],
                            depth_stencil_attachment: None,
                            timestamp_writes: None,
                            occlusion_query_set: None,
                        });
                        pass.set_pipeline(&self.pipelines.peel_over);
                        pass.set_bind_group(0, &peel.peel_accum_bg, &[]);
                        pass.draw(0..3, 0..1);
                    }
                }
            }
        }

        // Pass 3: Silhouette outlines composited over the resolved scene.
        if !outlined_meshes.is_empty() {
            let outline = target.outline.as_ref().expect("outline targets ensured");
            {
                let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                    label: Some("gpu_outline_id_pass"),
                    color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                        view: &outline.id_view,
                        resolve_target: None,
                        ops: wgpu::Operations { load: wgpu::LoadOp::Clear(wgpu::Color::TRANSPARENT), store: wgpu::StoreOp::Store },
                    })],
                    depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                        view: &outline.depth_view,
                        depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Clear(1.0), store: wgpu::StoreOp::Store }),
                        stencil_ops: None,
                    }),
                    timestamp_writes: None,
                    occlusion_query_set: None,
                });
                pass.set_bind_group(0, &self.camera_bind_group, &[]);
                draw_meshes(&mut pass, &self.pipelines.outline_id_meshes, &outlined_meshes);
            }
            {
                let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                    label: Some("gpu_outline_composite_pass"),
                    color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                        view: &target.color_view,
                        resolve_target: None,
                        ops: wgpu::Operations { load: wgpu::LoadOp::Load, store: wgpu::StoreOp::Store },
                    })],
                    depth_stencil_attachment: None,
                    timestamp_writes: None,
                    occlusion_query_set: None,
                });
                pass.set_pipeline(&self.pipelines.outline_composite);
                pass.set_bind_group(0, &outline.composite_bg, &[]);
                pass.draw(0..3, 0..1);
            }
        }

        queue.submit(Some(encoder.finish()));
        Some(target.texture_id)
    }

    fn upload_polys(
        &mut self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        camera: &CameraState,
        poly_draws: &[GpuPolyTri],
        view_z_min: &mut f32,
        view_z_max: &mut f32,
    ) -> (u32, u32) {
        let mut opaque = Vec::new();
        let mut translucent = Vec::new();
        for p in poly_draws {
            let color = unmultiplied_rgba(p.color, p.alpha);
            if color[3] <= 0.004 {
                continue;
            }
            for &pt in &p.pts {
                let zp = camera.rotate(pt - camera.origin).z;
                *view_z_min = view_z_min.min(zp);
                *view_z_max = view_z_max.max(zp);
            }
            let dest = if color[3] >= OPAQUE_ALPHA_THRESHOLD { &mut opaque } else { &mut translucent };
            for &pt in &p.pts {
                dest.push(GpuVertex {
                    position: pt.into(),
                    face_normal: [0.0, 0.0, 1.0],
                    vertex_normal: [0.0, 0.0, 1.0],
                    color,
                    edge_color: [1.0, 1.0, 1.0],
                });
            }
        }
        let opaque_count = opaque.len() as u32;
        opaque.extend(translucent);
        let total_count = self.poly_buf.upload(device, queue, "gpu_poly_vertices", &opaque);
        (opaque_count, total_count)
    }

    fn upload_lines(
        &mut self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        camera: &CameraState,
        line_draws: &[GpuLineDraw],
        view_z_min: &mut f32,
        view_z_max: &mut f32,
    ) -> (u32, u32) {
        let mut opaque = Vec::new();
        let mut translucent = Vec::new();
        for l in line_draws {
            if l.width_pt <= 0.0 {
                continue;
            }
            let color = unmultiplied_rgba(l.color, l.alpha);
            let border_color = unmultiplied_rgba(l.border_color, l.border_alpha);
            if color[3] <= 0.004 && (l.border_pt <= 0.0 || border_color[3] <= 0.004) {
                continue;
            }
            let za = camera.rotate(l.a - camera.origin).z;
            let zb = camera.rotate(l.b - camera.origin).z;
            *view_z_min = view_z_min.min(za.min(zb));
            *view_z_max = view_z_max.max(za.max(zb));
            let join_mask = (u8::from(l.prev.is_some()) | (u8::from(l.next.is_some()) << 1)) as f32;
            let [dash_on, dash_off] = l.dash.unwrap_or([0.0, 0.0]);
            let inst = GpuLineInstance {
                a: l.a.into(),
                b: l.b.into(),
                prev: l.prev.unwrap_or(l.a).into(),
                next: l.next.unwrap_or(l.b).into(),
                color,
                params: [l.width_pt, join_mask, dash_on.max(0.0), dash_off.max(0.0)],
                border_color,
                border_pt: l.border_pt.max(0.0),
            };
            if color[3] >= OPAQUE_ALPHA_THRESHOLD {
                opaque.push(inst);
            } else {
                translucent.push(inst);
            }
        }
        let opaque_count = opaque.len() as u32;
        opaque.extend(translucent);
        let total_count = self.line_buf.upload(device, queue, "gpu_line_instances", &opaque);
        (opaque_count, total_count)
    }

    fn upload_discs(
        &mut self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        camera: &CameraState,
        disc_draws: &[GpuDiscDraw],
        view_z_min: &mut f32,
        view_z_max: &mut f32,
    ) -> (u32, u32) {
        let mut opaque = Vec::new();
        let mut translucent = Vec::new();
        for d in disc_draws {
            if d.radius_pt <= 0.0 {
                continue;
            }
            let fill_color = unmultiplied_rgba(d.fill_color, d.fill_alpha);
            let outline_color = unmultiplied_rgba(d.outline_color, d.outline_alpha);
            if fill_color[3] <= 0.004 && (d.outline_pt <= 0.0 || outline_color[3] <= 0.004) {
                continue;
            }
            let zc = camera.rotate(d.center - camera.origin).z;
            let r_world = if d.shaded_3d { d.radius_pt / camera.zoom.max(1e-4) } else { 0.0 };
            *view_z_min = view_z_min.min(zc - r_world);
            *view_z_max = view_z_max.max(zc + r_world);
            let inst = GpuDiscInstance {
                center: d.center.into(),
                radius_pt: d.radius_pt,
                outline_pt: d.outline_pt.max(0.0),
                fill_color,
                outline_color,
                shaded_3d: if d.shaded_3d { 1.0 } else { 0.0 },
            };
            if fill_color[3] >= OPAQUE_ALPHA_THRESHOLD {
                opaque.push(inst);
            } else {
                translucent.push(inst);
            }
        }
        let opaque_count = opaque.len() as u32;
        opaque.extend(translucent);
        let total_count = self.disc_buf.upload(device, queue, "gpu_disc_instances", &opaque);
        (opaque_count, total_count)
    }
}
