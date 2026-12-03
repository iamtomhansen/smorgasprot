//! Dynamic per-frame instance buffers and cached GPU mesh vertex/style buffers.

use super::types::{GpuMeshDraw, GpuMeshKey, GpuVertex};
use crate::style::palette;
use egui::Color32;
use glam::Vec3;
use std::collections::HashMap;
use wgpu::util::DeviceExt;

pub(super) struct InstanceBuffer {
    pub buf: Option<wgpu::Buffer>,
    cap_bytes: usize,
}

impl InstanceBuffer {
    pub fn new() -> Self {
        Self { buf: None, cap_bytes: 0 }
    }

    pub fn upload<T: bytemuck::Pod>(
        &mut self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        label: &str,
        data: &[T],
    ) -> u32 {
        let bytes = bytemuck::cast_slice(data);
        if bytes.is_empty() {
            return 0;
        }
        if self.buf.is_none() || self.cap_bytes < bytes.len() {
            let cap_bytes = bytes.len().next_power_of_two().max(4096);
            let buf = device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(label),
                size: cap_bytes as u64,
                usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            });
            self.buf = Some(buf);
            self.cap_bytes = cap_bytes;
        }
        if let Some(buf) = &self.buf {
            queue.write_buffer(buf, 0, bytes);
        }
        data.len() as u32
    }
}

pub(super) struct MeshEntry {
    pub vertex_buf: Option<wgpu::Buffer>,
    pub vertex_count: u32,
    pub center: Vec3,
    pub radius: f32,
    pub style_buf: wgpu::Buffer,
    pub style_bind_group: wgpu::BindGroup,
    draw_gen: u64,
    color_sig: u64,
}

pub(super) struct MeshCache {
    entries: HashMap<(u64, GpuMeshKey), MeshEntry>,
}

impl MeshCache {
    pub fn new() -> Self {
        Self { entries: HashMap::new() }
    }

    pub fn retain_dataset(&mut self, dataset_instance_id: u64) {
        self.entries.retain(|&(id, _), _| id == dataset_instance_id);
    }

    pub fn get(&self, key: &(u64, GpuMeshKey)) -> &MeshEntry {
        &self.entries[key]
    }

    /// Rebuilds a mesh's GPU vertex buffer when missing or when `draw_gen`/`color_sig` advances.
    pub fn ensure(
        &mut self,
        device: &wgpu::Device,
        mesh_bgl: &wgpu::BindGroupLayout,
        cache_key: (u64, GpuMeshKey),
        draw: &GpuMeshDraw<'_>,
        draw_gen: u64,
    ) {
        if self
            .entries
            .get(&cache_key)
            .is_some_and(|e| e.draw_gen == draw_gen && e.color_sig == draw.color_sig)
        {
            return;
        }
        let mesh = draw.mesh;
        let vert_limit = mesh.vertices.len().min(mesh.normals.len());
        let mut vertices = Vec::with_capacity(mesh.triangles.len() * 3);
        let mut min_p = Vec3::splat(f32::INFINITY);
        let mut max_p = Vec3::splat(f32::NEG_INFINITY);

        for &[i0, i1, i2] in &mesh.triangles {
            let (v0, v1, v2) = (i0 as usize, i1 as usize, i2 as usize);
            if v0 >= vert_limit || v1 >= vert_limit || v2 >= vert_limit {
                continue;
            }
            let fn_raw =
                (Vec3::from(mesh.normals[v0]) + Vec3::from(mesh.normals[v1]) + Vec3::from(mesh.normals[v2])) / 3.0;
            let face_normal: [f32; 3] = fn_raw.into();
            for v in [v0, v1, v2] {
                let p = mesh.vertices[v];
                let pv = Vec3::from(p);
                min_p = min_p.min(pv);
                max_p = max_p.max(pv);
                let (vc, ec) = match draw.vertex_colors {
                    Some(cols) => {
                        let base = cols.get(v).copied().unwrap_or(Color32::WHITE);
                        let edge = palette::edge_color(base);
                        (
                            [base.r() as f32 / 255.0, base.g() as f32 / 255.0, base.b() as f32 / 255.0, 1.0],
                            [edge.r() as f32 / 255.0, edge.g() as f32 / 255.0, edge.b() as f32 / 255.0],
                        )
                    }
                    None => ([1.0, 1.0, 1.0, 1.0], [1.0, 1.0, 1.0]),
                };
                vertices.push(GpuVertex {
                    position: p,
                    face_normal,
                    vertex_normal: mesh.normals[v],
                    color: vc,
                    edge_color: ec,
                });
            }
        }
        let vertex_count = vertices.len() as u32;
        let (center, radius) = if vertex_count > 0 {
            (0.5 * (min_p + max_p), 0.5 * (max_p - min_p).length())
        } else {
            (Vec3::ZERO, 0.0)
        };

        let vertex_buf = (!vertices.is_empty()).then(|| {
            device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("gpu_surface_mesh_vertices"),
                contents: bytemuck::cast_slice(&vertices),
                usage: wgpu::BufferUsages::VERTEX,
            })
        });
        let style_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("gpu_surface_mesh_style"),
            contents: bytemuck::cast_slice(&[0.0_f32; 16]),
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        });
        let style_bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("gpu_surface_mesh_style_bg"),
            layout: mesh_bgl,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: style_buf.as_entire_binding(),
            }],
        });
        self.entries.insert(
            cache_key,
            MeshEntry {
                vertex_buf,
                vertex_count,
                center,
                radius,
                style_buf,
                style_bind_group,
                draw_gen,
                color_sig: draw.color_sig,
            },
        );
    }
}
