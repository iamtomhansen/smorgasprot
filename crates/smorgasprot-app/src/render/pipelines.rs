//! `wgpu` shader modules, bind group layouts, blend states, and render pipeline construction.

use super::types::{
    COLOR_FORMAT, DEPTH_FORMAT, DEPTH_READ_SAMPLE_TYPE, GpuDiscInstance, GpuLineInstance, GpuVertex,
    WBOIT_ACCUM_FORMAT, WBOIT_REVEAL_FORMAT, cull_face,
};

const SURFACE_SHADER_SRC: &str = include_str!("shaders/surface.wgsl");
const LINE_SHADER_SRC: &str = include_str!("shaders/line.wgsl");
const DISC_SHADER_SRC: &str = include_str!("shaders/disc.wgsl");
const COMPOSITE_SHADER_SRC: &str = include_str!("shaders/composite.wgsl");
const OUTLINE_SHADER_SRC: &str = include_str!("shaders/outline.wgsl");

pub(super) struct InstancedPipelines {
    pub opaque: wgpu::RenderPipeline,
    pub sorted: wgpu::RenderPipeline,
    pub wboit: Option<wgpu::RenderPipeline>,
    pub peel: wgpu::RenderPipeline,
}

pub(super) struct GpuPipelines {
    // Indexed by `culling_index(culling)`: None, Back, Front.
    pub opaque_meshes: [wgpu::RenderPipeline; 3],
    pub sorted_meshes: [wgpu::RenderPipeline; 3],
    pub wboit_meshes: Option<[wgpu::RenderPipeline; 3]>,
    pub peel_meshes: [wgpu::RenderPipeline; 3],
    pub outline_id_meshes: [wgpu::RenderPipeline; 3],
    pub lines: InstancedPipelines,
    pub discs: InstancedPipelines,
    pub wboit_composite: wgpu::RenderPipeline,
    pub peel_under: wgpu::RenderPipeline,
    pub peel_over: wgpu::RenderPipeline,
    pub outline_composite: wgpu::RenderPipeline,
    pub camera_bgl: wgpu::BindGroupLayout,
    pub mesh_bgl: wgpu::BindGroupLayout,
    pub peel_depth_bgl: wgpu::BindGroupLayout,
    pub wboit_composite_bgl: wgpu::BindGroupLayout,
    pub copy_bgl: wgpu::BindGroupLayout,
    pub outline_bgl: wgpu::BindGroupLayout,
}

fn premul_over_blend() -> wgpu::BlendState {
    wgpu::BlendState {
        color: wgpu::BlendComponent {
            src_factor: wgpu::BlendFactor::One,
            dst_factor: wgpu::BlendFactor::OneMinusSrcAlpha,
            operation: wgpu::BlendOperation::Add,
        },
        alpha: wgpu::BlendComponent {
            src_factor: wgpu::BlendFactor::One,
            dst_factor: wgpu::BlendFactor::OneMinusSrcAlpha,
            operation: wgpu::BlendOperation::Add,
        },
    }
}

fn under_blend() -> wgpu::BlendState {
    wgpu::BlendState {
        color: wgpu::BlendComponent {
            src_factor: wgpu::BlendFactor::OneMinusDstAlpha,
            dst_factor: wgpu::BlendFactor::One,
            operation: wgpu::BlendOperation::Add,
        },
        alpha: wgpu::BlendComponent {
            src_factor: wgpu::BlendFactor::OneMinusDstAlpha,
            dst_factor: wgpu::BlendFactor::One,
            operation: wgpu::BlendOperation::Add,
        },
    }
}

fn wboit_color_targets() -> [Option<wgpu::ColorTargetState>; 2] {
    [
        Some(wgpu::ColorTargetState {
            format: WBOIT_ACCUM_FORMAT,
            blend: Some(wgpu::BlendState {
                color: wgpu::BlendComponent {
                    src_factor: wgpu::BlendFactor::One,
                    dst_factor: wgpu::BlendFactor::One,
                    operation: wgpu::BlendOperation::Add,
                },
                alpha: wgpu::BlendComponent {
                    src_factor: wgpu::BlendFactor::One,
                    dst_factor: wgpu::BlendFactor::One,
                    operation: wgpu::BlendOperation::Add,
                },
            }),
            write_mask: wgpu::ColorWrites::ALL,
        }),
        Some(wgpu::ColorTargetState {
            format: WBOIT_REVEAL_FORMAT,
            blend: Some(wgpu::BlendState {
                color: wgpu::BlendComponent {
                    src_factor: wgpu::BlendFactor::Zero,
                    dst_factor: wgpu::BlendFactor::OneMinusSrcAlpha,
                    operation: wgpu::BlendOperation::Add,
                },
                alpha: wgpu::BlendComponent::OVER,
            }),
            write_mask: wgpu::ColorWrites::ALL,
        }),
    ]
}

fn uniform_bgl_entry(binding: u32, visibility: wgpu::ShaderStages) -> wgpu::BindGroupLayoutEntry {
    wgpu::BindGroupLayoutEntry {
        binding,
        visibility,
        ty: wgpu::BindingType::Buffer {
            ty: wgpu::BufferBindingType::Uniform,
            has_dynamic_offset: false,
            min_binding_size: None,
        },
        count: None,
    }
}

fn texture_bgl_entry(binding: u32, sample_type: wgpu::TextureSampleType) -> wgpu::BindGroupLayoutEntry {
    wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::FRAGMENT,
        ty: wgpu::BindingType::Texture {
            sample_type,
            view_dimension: wgpu::TextureViewDimension::D2,
            multisampled: false,
        },
        count: None,
    }
}

fn make_instanced_pipelines(
    device: &wgpu::Device,
    shader: &wgpu::ShaderModule,
    instance_layout: &wgpu::VertexBufferLayout<'_>,
    base_layout: &wgpu::PipelineLayout,
    peel_layout: &wgpu::PipelineLayout,
    wboit_supported: bool,
    label: &str,
) -> InstancedPipelines {
    let color_target_premul = [Some(wgpu::ColorTargetState {
        format: COLOR_FORMAT,
        blend: Some(premul_over_blend()),
        write_mask: wgpu::ColorWrites::ALL,
    })];
    let color_target_replace = [Some(wgpu::ColorTargetState {
        format: COLOR_FORMAT,
        blend: None,
        write_mask: wgpu::ColorWrites::ALL,
    })];
    let wboit_targets = wboit_color_targets();

    let build = |layout: &wgpu::PipelineLayout,
                 depth_write_enabled: bool,
                 fs_entry: &str,
                 targets: &[Option<wgpu::ColorTargetState>]| {
        device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some(label),
            layout: Some(layout),
            vertex: wgpu::VertexState {
                module: shader,
                entry_point: Some("vs_main"),
                buffers: std::slice::from_ref(instance_layout),
                compilation_options: wgpu::PipelineCompilationOptions::default(),
            },
            primitive: wgpu::PrimitiveState {
                topology: wgpu::PrimitiveTopology::TriangleList,
                front_face: wgpu::FrontFace::Ccw,
                cull_mode: None,
                ..Default::default()
            },
            depth_stencil: Some(wgpu::DepthStencilState {
                format: DEPTH_FORMAT,
                depth_write_enabled,
                depth_compare: wgpu::CompareFunction::Less,
                stencil: wgpu::StencilState::default(),
                bias: wgpu::DepthBiasState::default(),
            }),
            multisample: wgpu::MultisampleState::default(),
            fragment: Some(wgpu::FragmentState {
                module: shader,
                entry_point: Some(fs_entry),
                targets,
                compilation_options: wgpu::PipelineCompilationOptions::default(),
            }),
            multiview: None,
            cache: None,
        })
    };

    InstancedPipelines {
        opaque: build(base_layout, true, "fs_opaque", &color_target_premul),
        sorted: build(base_layout, false, "fs_main", &color_target_premul),
        wboit: wboit_supported.then(|| build(base_layout, false, "fs_wboit", &wboit_targets)),
        peel: build(peel_layout, true, "fs_peel", &color_target_replace),
    }
}

impl GpuPipelines {
    /// Compiles all WGSL shaders and constructs mesh, line, disc, and compositing pipelines.
    pub fn new(render_state: &egui_wgpu::RenderState) -> Self {
        let device = &render_state.device;
        let surface_shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("gpu_surface"),
            source: wgpu::ShaderSource::Wgsl(SURFACE_SHADER_SRC.into()),
        });
        let line_shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("gpu_line"),
            source: wgpu::ShaderSource::Wgsl(LINE_SHADER_SRC.into()),
        });
        let disc_shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("gpu_disc"),
            source: wgpu::ShaderSource::Wgsl(DISC_SHADER_SRC.into()),
        });
        let composite_shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("gpu_composite"),
            source: wgpu::ShaderSource::Wgsl(COMPOSITE_SHADER_SRC.into()),
        });
        let outline_shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("gpu_outline_shader"),
            source: wgpu::ShaderSource::Wgsl(OUTLINE_SHADER_SRC.into()),
        });

        let camera_bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("gpu_surface_camera_bgl"),
            entries: &[uniform_bgl_entry(0, wgpu::ShaderStages::VERTEX_FRAGMENT)],
        });
        let mesh_bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("gpu_surface_mesh_bgl"),
            entries: &[uniform_bgl_entry(0, wgpu::ShaderStages::VERTEX_FRAGMENT)],
        });
        let peel_depth_bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("gpu_surface_peel_depth_bgl"),
            entries: &[
                texture_bgl_entry(0, DEPTH_READ_SAMPLE_TYPE),
                texture_bgl_entry(1, DEPTH_READ_SAMPLE_TYPE),
            ],
        });
        let wboit_composite_bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("gpu_wboit_composite_bgl"),
            entries: &[
                texture_bgl_entry(0, wgpu::TextureSampleType::Float { filterable: false }),
                texture_bgl_entry(1, wgpu::TextureSampleType::Float { filterable: false }),
            ],
        });
        let copy_bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("gpu_copy_bgl"),
            entries: &[texture_bgl_entry(0, wgpu::TextureSampleType::Float { filterable: false })],
        });
        let outline_bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("gpu_outline_bgl"),
            entries: &[
                texture_bgl_entry(0, wgpu::TextureSampleType::Float { filterable: false }),
                texture_bgl_entry(1, DEPTH_READ_SAMPLE_TYPE),
                uniform_bgl_entry(2, wgpu::ShaderStages::FRAGMENT),
                texture_bgl_entry(3, DEPTH_READ_SAMPLE_TYPE),
            ],
        });

        let mesh_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("gpu_surface_mesh_layout"),
            bind_group_layouts: &[&camera_bgl, &mesh_bgl],
            push_constant_ranges: &[],
        });
        let mesh_peel_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("gpu_surface_peel_layout"),
            bind_group_layouts: &[&camera_bgl, &mesh_bgl, &peel_depth_bgl],
            push_constant_ranges: &[],
        });
        let overlay_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("gpu_overlay_layout"),
            bind_group_layouts: &[&camera_bgl],
            push_constant_ranges: &[],
        });
        let overlay_peel_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("gpu_overlay_peel_layout"),
            bind_group_layouts: &[&camera_bgl, &peel_depth_bgl],
            push_constant_ranges: &[],
        });

        let vertex_layout = wgpu::VertexBufferLayout {
            array_stride: std::mem::size_of::<GpuVertex>() as wgpu::BufferAddress,
            step_mode: wgpu::VertexStepMode::Vertex,
            attributes: &wgpu::vertex_attr_array![
                0 => Float32x3,
                1 => Float32x3,
                2 => Float32x3,
                3 => Float32x4,
                4 => Float32x3,
            ],
        };

        let make_mesh_pipeline = |layout: &wgpu::PipelineLayout,
                                  cull_idx: usize,
                                  depth_write_enabled: bool,
                                  fs_entry: &str,
                                  targets: &[Option<wgpu::ColorTargetState>],
                                  label: &str| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(layout),
                vertex: wgpu::VertexState {
                    module: &surface_shader,
                    entry_point: Some("vs_main"),
                    buffers: &[vertex_layout.clone()],
                    compilation_options: wgpu::PipelineCompilationOptions::default(),
                },
                primitive: wgpu::PrimitiveState {
                    topology: wgpu::PrimitiveTopology::TriangleList,
                    front_face: wgpu::FrontFace::Ccw,
                    cull_mode: cull_face(cull_idx),
                    ..Default::default()
                },
                depth_stencil: Some(wgpu::DepthStencilState {
                    format: DEPTH_FORMAT,
                    depth_write_enabled,
                    depth_compare: wgpu::CompareFunction::Less,
                    stencil: wgpu::StencilState::default(),
                    bias: wgpu::DepthBiasState::default(),
                }),
                multisample: wgpu::MultisampleState::default(),
                fragment: Some(wgpu::FragmentState {
                    module: &surface_shader,
                    entry_point: Some(fs_entry),
                    targets,
                    compilation_options: wgpu::PipelineCompilationOptions::default(),
                }),
                multiview: None,
                cache: None,
            })
        };

        let color_target_premul = [Some(wgpu::ColorTargetState {
            format: COLOR_FORMAT,
            blend: Some(premul_over_blend()),
            write_mask: wgpu::ColorWrites::ALL,
        })];
        let color_target_replace = [Some(wgpu::ColorTargetState {
            format: COLOR_FORMAT,
            blend: None,
            write_mask: wgpu::ColorWrites::ALL,
        })];

        let opaque_meshes = std::array::from_fn(|c| {
            make_mesh_pipeline(&mesh_layout, c, true, "fs_main", &color_target_premul, "gpu_surface_opaque")
        });
        let sorted_meshes = std::array::from_fn(|c| {
            make_mesh_pipeline(&mesh_layout, c, false, "fs_main", &color_target_premul, "gpu_surface_sorted")
        });
        let peel_meshes = std::array::from_fn(|c| {
            make_mesh_pipeline(&mesh_peel_layout, c, true, "fs_peel", &color_target_replace, "gpu_surface_peel")
        });

        // WBOIT's accum/reveal targets blend differently, which WebGL2 can't do (no independent blend).
        let wboit_features = render_state.adapter.get_texture_format_features(WBOIT_ACCUM_FORMAT);
        let wboit_supported = wboit_features.allowed_usages.contains(wgpu::TextureUsages::RENDER_ATTACHMENT)
            && wboit_features.flags.contains(wgpu::TextureFormatFeatureFlags::BLENDABLE)
            && render_state.adapter.get_downlevel_capabilities().flags.contains(wgpu::DownlevelFlags::INDEPENDENT_BLEND);
        let wboit_targets = wboit_color_targets();
        let wboit_meshes = wboit_supported.then(|| {
            std::array::from_fn(|c| {
                make_mesh_pipeline(&mesh_layout, c, false, "fs_wboit", &wboit_targets, "gpu_surface_wboit")
            })
        });

        let outline_id_target = [Some(wgpu::ColorTargetState {
            format: wgpu::TextureFormat::Rgba8Unorm,
            blend: None,
            write_mask: wgpu::ColorWrites::ALL,
        })];
        let outline_id_meshes = std::array::from_fn(|c| {
            make_mesh_pipeline(&mesh_layout, c, true, "fs_outline_id", &outline_id_target, "gpu_surface_outline_id")
        });

        let line_instance_layout = wgpu::VertexBufferLayout {
            array_stride: std::mem::size_of::<GpuLineInstance>() as wgpu::BufferAddress,
            step_mode: wgpu::VertexStepMode::Instance,
            attributes: &wgpu::vertex_attr_array![
                0 => Float32x3,
                1 => Float32x3,
                2 => Float32x3,
                3 => Float32x3,
                4 => Float32x4,
                5 => Float32x4,
                6 => Float32x4,
                7 => Float32,
            ],
        };
        let disc_instance_layout = wgpu::VertexBufferLayout {
            array_stride: std::mem::size_of::<GpuDiscInstance>() as wgpu::BufferAddress,
            step_mode: wgpu::VertexStepMode::Instance,
            attributes: &wgpu::vertex_attr_array![
                0 => Float32x3,
                1 => Float32,
                2 => Float32,
                3 => Float32x4,
                4 => Float32x4,
                5 => Float32,
            ],
        };
        let lines = make_instanced_pipelines(
            device,
            &line_shader,
            &line_instance_layout,
            &overlay_layout,
            &overlay_peel_layout,
            wboit_supported,
            "gpu_line",
        );
        let discs = make_instanced_pipelines(
            device,
            &disc_shader,
            &disc_instance_layout,
            &overlay_layout,
            &overlay_peel_layout,
            wboit_supported,
            "gpu_disc",
        );

        let make_fullscreen_pipeline =
            |bgl: &wgpu::BindGroupLayout,
             module: &wgpu::ShaderModule,
             vs_entry: &str,
             fs_entry: &str,
             blend: wgpu::BlendState,
             label: &str| {
                let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
                    label: Some(label),
                    bind_group_layouts: &[bgl],
                    push_constant_ranges: &[],
                });
                device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                    label: Some(label),
                    layout: Some(&layout),
                    vertex: wgpu::VertexState {
                        module,
                        entry_point: Some(vs_entry),
                        buffers: &[],
                        compilation_options: wgpu::PipelineCompilationOptions::default(),
                    },
                    primitive: wgpu::PrimitiveState::default(),
                    depth_stencil: None,
                    multisample: wgpu::MultisampleState::default(),
                    fragment: Some(wgpu::FragmentState {
                        module,
                        entry_point: Some(fs_entry),
                        targets: &[Some(wgpu::ColorTargetState {
                            format: COLOR_FORMAT,
                            blend: Some(blend),
                            write_mask: wgpu::ColorWrites::ALL,
                        })],
                        compilation_options: wgpu::PipelineCompilationOptions::default(),
                    }),
                    multiview: None,
                    cache: None,
                })
            };

        let wboit_composite = make_fullscreen_pipeline(
            &wboit_composite_bgl,
            &composite_shader,
            "vs_fullscreen",
            "fs_wboit",
            premul_over_blend(),
            "gpu_wboit_composite",
        );
        let peel_under = make_fullscreen_pipeline(
            &copy_bgl,
            &composite_shader,
            "vs_fullscreen",
            "fs_copy",
            under_blend(),
            "gpu_peel_under",
        );
        let peel_over = make_fullscreen_pipeline(
            &copy_bgl,
            &composite_shader,
            "vs_fullscreen",
            "fs_copy",
            premul_over_blend(),
            "gpu_peel_over",
        );
        let outline_composite = make_fullscreen_pipeline(
            &outline_bgl,
            &outline_shader,
            "vs_main",
            "fs_outline",
            premul_over_blend(),
            "gpu_outline_composite",
        );

        Self {
            opaque_meshes,
            sorted_meshes,
            wboit_meshes,
            peel_meshes,
            outline_id_meshes,
            lines,
            discs,
            wboit_composite,
            peel_under,
            peel_over,
            outline_composite,
            camera_bgl,
            mesh_bgl,
            peel_depth_bgl,
            wboit_composite_bgl,
            copy_bgl,
            outline_bgl,
        }
    }
}
