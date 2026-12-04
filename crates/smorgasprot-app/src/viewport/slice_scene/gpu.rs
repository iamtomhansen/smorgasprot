//! `wgpu` GPU scene assembly for the Complex / Garnish 3D viewport.

use super::{
    SceneInputs, View, build_complex_atom_colors, chain_color_sig, chain_total_offset,
    collect_dssp_cartoon_meshes, collect_geodesic_sphere_meshes, eval_ca_samples, for_each_sphere,
    interface_complex_offset, presentation_active, sides_color_sig, spheres_color_sig,
};
use crate::dataset::ViewerDataset;
use crate::meshes::ball_stick::build_ball_stick_scene;
use crate::meshes::cartoon::build_cartoon_prism_mesh;
use crate::render::{GpuDiscDraw, GpuLineDraw, GpuMeshDraw, GpuMeshKey, GpuSurfaceRenderer};
use crate::state::{
    InterfaceDisplayMode, RenderingSettings, RibbonStyle, SphereQuality, SphereRepStyle,
};
use crate::style::{lenses, palette};
use crate::viewport::grid;
use crate::viewport::scene_common::push_mesh_draw;
use egui::{Color32, Painter, Pos2, Rect};
use glam::Vec3;
use smorgasprot_core::InterfaceSide;
use smorgasprot_core::mesh::SurfaceMesh;

#[allow(clippy::too_many_arguments)]
pub(super) fn paint_gpu_scene(
    painter: &Painter,
    view: &View,
    ds: &ViewerDataset,
    inputs: &SceneInputs<'_>,
    rendering: &RenderingSettings,
    draw_surfaces: bool,
    draw_boundary: bool,
    draw_ribbon: bool,
    draw_cartoon: bool,
    draw_ball_stick: bool,
    draw_complex_spheres: bool,
    draw_iface_spheres: bool,
    gpu: &mut GpuSurfaceRenderer,
) -> Option<()> {
    let min_alpha = view.opacity.min_draw_alpha;
    let mut mesh_draws = Vec::with_capacity(ds.chains.len() + 1);
    let mut line_draws = Vec::new();
    let mut disc_draws = Vec::new();

    if view.grid.visible() {
        grid::for_each_segment(view.grid, view.grid_bounds, |a, b| {
            line_draws.push(GpuLineDraw {
                a,
                b,
                prev: None,
                next: None,
                color: view.grid_color,
                alpha: view.grid.alpha,
                width_pt: 1.0,
                dash: None,
                border_pt: 0.0,
                border_color: Color32::TRANSPARENT,
                border_alpha: 1.0,
            });
        });
    }

    let mut prism_meshes: Vec<(usize, SurfaceMesh, Vec<Color32>, Vec3, f32)> = Vec::new();
    let ribbon_atom_colors = (draw_ribbon && inputs.ribbon.color.lens.is_per_atom())
        .then(|| build_complex_atom_colors(view, ds, inputs.ribbon.color.lens, inputs.ribbon.color.fixed));
    if draw_ribbon && inputs.ribbon.presentation.quality == RibbonStyle::Prism8 {
        let lens = inputs.ribbon.color.lens;
        for (chain_idx, ch) in ds.chains.iter().enumerate() {
            let side = ds.chain_side(&ch.chain_id);
            let alpha = view.chain_alpha(side, inputs.ribbon_gate.master, lens);
            if alpha <= min_alpha || ch.ca_positions.len() < 2 {
                continue;
            }
            let offset = chain_total_offset(view, side, ch.draw_explode_offset);
            let mut samples = eval_ca_samples(
                view,
                ds,
                chain_idx,
                ch,
                side,
                inputs.ribbon,
                ribbon_atom_colors.as_deref(),
            );
            for s in &mut samples {
                s.1 *= 0.5;
            }
            let (mesh, colors) = build_cartoon_prism_mesh(&samples, 8);
            prism_meshes.push((chain_idx, mesh, colors, offset, alpha));
        }
    }

    let dssp_cartoon_meshes = if draw_cartoon {
        collect_dssp_cartoon_meshes(view, ds, inputs.cartoon, inputs.cartoon_gate.master, min_alpha)
    } else {
        Vec::new()
    };

    let ball_stick_meshes = if draw_ball_stick {
        build_ball_stick_scene(
            ds,
            inputs.ball_stick,
            inputs.ball_stick_gate.master,
            view.camera.zoom,
            view.bfactor_mode,
            view.atom_draw,
            view.lenses,
            view.pal,
            |ci| view.chain_shown(ds.chains.get(ci).map_or(InterfaceSide::None, |ch| ds.chain_side(&ch.chain_id))),
            |ci, world_pos| {
                let (side, exp) = ds
                    .chains
                    .get(ci)
                    .map_or((InterfaceSide::None, [0.0; 3]), |ch| (ds.chain_side(&ch.chain_id), ch.draw_explode_offset));
                view.frame.to_local(world_pos) + chain_total_offset(view, side, exp)
            },
            &mut line_draws,
            &mut disc_draws,
        )
    } else {
        Vec::new()
    };

    let complex_sphere_meshes = if draw_complex_spheres {
        collect_geodesic_sphere_meshes(view, ds, inputs.complex_spheres, false)
    } else {
        Vec::new()
    };
    let iface_sphere_meshes = if draw_iface_spheres
        && let Some((_, rep)) = &inputs.interface_spheres
    {
        collect_geodesic_sphere_meshes(view, ds, rep, true)
    } else {
        Vec::new()
    };

    let mut surface_vert_colors: Vec<Vec<Color32>> = Vec::new();
    if draw_surfaces {
        let lens = inputs.surface.color.lens;
        let pres = &inputs.surface.presentation;
        let per_atom = lens.is_per_atom();
        let atom_colors = per_atom
            .then(|| build_complex_atom_colors(view, ds, lens, inputs.surface.color.fixed));
        if let Some(ref cols) = atom_colors {
            surface_vert_colors = ds
                .chains
                .iter()
                .map(|ch| {
                    ch.draw_surface_mesh
                        .nearest_atom
                        .iter()
                        .map(|g| cols.get(g.0 as usize).copied().unwrap_or(Color32::WHITE))
                        .collect()
                })
                .collect();
        }
        let surface_sig = if per_atom {
            chain_color_sig(view, ds, lens, inputs.surface.color.fixed, 0)
        } else {
            0
        };
        for (chain_idx, ch) in ds.chains.iter().enumerate() {
            let side = ds.chain_side(&ch.chain_id);
            let alpha = view.chain_alpha(side, inputs.surfaces_gate.master, lens);
            if alpha <= min_alpha || ch.draw_surface_mesh.triangles.is_empty() {
                continue;
            }
            let hl = view.chain_highlight(chain_idx);
            let (vc, color, edge_color) = if per_atom {
                let tint = hl.tint(Color32::WHITE);
                (surface_vert_colors.get(chain_idx).map(Vec::as_slice), tint, tint)
            } else {
                let c = hl.tint(lenses::chain_surface_color(chain_idx, side, lens, inputs.surface.color.fixed, view.pal));
                (None, c, palette::edge_color(c))
            };
            let before = mesh_draws.len();
            push_mesh_draw(
                &mut mesh_draws,
                GpuMeshKey::Chain(chain_idx),
                &ch.draw_surface_mesh,
                vc,
                surface_sig,
                chain_total_offset(view, side, ch.draw_explode_offset),
                color,
                edge_color,
                alpha,
                0.72 * alpha,
                ds.culling,
                pres,
                min_alpha,
                view.camera.zoom,
            );
            if hl.is_active() && mesh_draws.len() > before {
                hl.apply_outline(mesh_draws.last_mut().expect("just pushed"));
            }
        }
    }

    let mut buried_cav_hl: Option<(Vec<Color32>, u64)> = None;
    let mut channel_cav_hl: Option<(Vec<Color32>, u64)> = None;
    // Outline-only sub-meshes for individually hovered/selected cavities: `(slot, mesh, sig, culling, hl)`.
    let mut cavity_outline_meshes: Vec<(u8, SurfaceMesh, u64, crate::state::SurfaceCulling, crate::viewport::scene_common::MeshHighlight)> =
        Vec::new();
    if draw_boundary
        && let Some(layers) = inputs.boundaries
        && let Some(iface_idx) = ds.active_interface
        && let Some(iface) = ds.interfaces.get(iface_idx)
    {
        let cav = &iface.draw_geometry.cavities;
        buried_cav_hl = super::cavity_highlight_colors(cav, true, view.pal.sides.cavity_buried, view);
        channel_cav_hl = super::cavity_highlight_colors(cav, false, view.pal.sides.cavity_channel, view);

        let layer_culling = |target: InterfaceDisplayMode| {
            layers.iter().find_map(|&(mode, b)| {
                (mode == target && b.visible && presentation_active(&b.presentation, b.alpha.value, min_alpha))
                    .then_some(b.presentation.culling)
            })
        };
        let buried_cull = layer_culling(InterfaceDisplayMode::CavitiesBuried);
        let channel_cull = layer_culling(InterfaceDisplayMode::CavitiesChannel);

        let mut push_cav_outline = |slot: u8, id: usize| {
            if let Some(rec) = cav.cavities.get(id) {
                let cull = if rec.is_buried { buried_cull } else { channel_cull };
                if let Some(culling) = cull {
                    let hl = view.cavity_highlight(id);
                    if hl.outline_px > 0.0 {
                        let src = if rec.is_buried { &cav.buried_mesh } else { &cav.channel_mesh };
                        let sub = crate::viewport::scene_common::extract_mesh_slice(
                            src,
                            rec.vertex_range,
                            rec.triangle_range,
                        );
                        let sig = ((iface_idx as u64) << 32) ^ ((id as u64) << 8) ^ (sub.vertices.len() as u64);
                        cavity_outline_meshes.push((slot, sub, sig, culling, hl));
                    }
                }
            }
        };
        if let Some(id) = view.selection.selected_cavity {
            push_cav_outline(0, id);
        }
        if let Some(id) = view.selection.hovered_cavity
            && view.selection.selected_cavity != Some(id)
        {
            push_cav_outline(1, id);
        }
    }

    if draw_boundary
        && let Some(layers) = inputs.boundaries
        && let Some(iface_idx) = ds.active_interface
        && let Some(iface) = ds.interfaces.get(iface_idx)
    {
        let geo = &iface.draw_geometry;
        let sides = &view.pal.sides;
        let offset = interface_complex_offset(view, ds);
        for (mode, boundary) in layers {
            if !boundary.visible || !presentation_active(&boundary.presentation, boundary.alpha.value, min_alpha) {
                continue;
            }
            let a = boundary.alpha.value;
            let pres = &boundary.presentation;
            match mode {
                InterfaceDisplayMode::SmoothedSdf => {
                    push_mesh_draw(
                        &mut mesh_draws,
                        GpuMeshKey::Boundary(iface_idx, InterfaceDisplayMode::SmoothedSdf),
                        &geo.sheet_mesh,
                        None,
                        0,
                        offset,
                        sides.sheet,
                        palette::edge_color(sides.sheet),
                        a * 0.78,
                        0.86 * a,
                        pres.culling,
                        pres,
                        min_alpha,
                        view.camera.zoom,
                    );
                }
                InterfaceDisplayMode::ContactEnvelope => {
                    let col_a = sides.envelope(InterfaceSide::SideA);
                    push_mesh_draw(
                        &mut mesh_draws,
                        GpuMeshKey::Boundary(iface_idx, InterfaceDisplayMode::ContactEnvelope),
                        &geo.envelope_mesh_a,
                        None,
                        0,
                        offset,
                        col_a,
                        palette::edge_color(col_a),
                        a,
                        0.63 * a,
                        pres.culling,
                        pres,
                        min_alpha,
                        view.camera.zoom,
                    );
                    let col_b = sides.envelope(InterfaceSide::SideB);
                    push_mesh_draw(
                        &mut mesh_draws,
                        GpuMeshKey::BoundaryEnvelopeSideB(iface_idx),
                        &geo.envelope_mesh_b,
                        None,
                        0,
                        offset,
                        col_b,
                        palette::edge_color(col_b),
                        a,
                        0.63 * a,
                        pres.culling,
                        pres,
                        min_alpha,
                        view.camera.zoom,
                    );
                }
                InterfaceDisplayMode::NegativeSpace => {
                    push_mesh_draw(
                        &mut mesh_draws,
                        GpuMeshKey::Boundary(iface_idx, InterfaceDisplayMode::NegativeSpace),
                        &geo.negative_mesh,
                        None,
                        0,
                        offset,
                        sides.void,
                        palette::edge_color(sides.void),
                        a,
                        0.78 * a,
                        pres.culling,
                        pres,
                        min_alpha,
                        view.camera.zoom,
                    );
                }
                InterfaceDisplayMode::CavitiesBuried => {
                    let (vc, color, edge_color, sig) = match &buried_cav_hl {
                        Some((cols, sig)) => (Some(cols.as_slice()), Color32::WHITE, Color32::WHITE, *sig),
                        None => (None, sides.cavity_buried, palette::edge_color(sides.cavity_buried), 0),
                    };
                    push_mesh_draw(
                        &mut mesh_draws,
                        GpuMeshKey::Boundary(iface_idx, InterfaceDisplayMode::CavitiesBuried),
                        &geo.cavities.buried_mesh,
                        vc,
                        sig,
                        offset,
                        color,
                        edge_color,
                        a,
                        0.78 * a,
                        pres.culling,
                        pres,
                        min_alpha,
                        view.camera.zoom,
                    );
                }
                InterfaceDisplayMode::CavitiesChannel => {
                    let (vc, color, edge_color, sig) = match &channel_cav_hl {
                        Some((cols, sig)) => (Some(cols.as_slice()), Color32::WHITE, Color32::WHITE, *sig),
                        None => (None, sides.cavity_channel, palette::edge_color(sides.cavity_channel), 0),
                    };
                    push_mesh_draw(
                        &mut mesh_draws,
                        GpuMeshKey::Boundary(iface_idx, InterfaceDisplayMode::CavitiesChannel),
                        &geo.cavities.channel_mesh,
                        vc,
                        sig,
                        offset,
                        color,
                        edge_color,
                        a,
                        0.78 * a,
                        pres.culling,
                        pres,
                        min_alpha,
                        view.camera.zoom,
                    );
                }
            }
        }
        for (slot, sub_mesh, sig, culling, hl) in &cavity_outline_meshes {
            crate::viewport::scene_common::push_highlight_outline_draw(
                &mut mesh_draws,
                GpuMeshKey::HighlightOverlay(*slot),
                sub_mesh,
                *sig,
                offset,
                *culling,
                *hl,
            );
        }
    }

    if draw_ribbon {
        let pres = &inputs.ribbon.presentation;
        let lens = inputs.ribbon.color.lens;
        if pres.quality == RibbonStyle::Capsule2D {
            for (chain_idx, ch) in ds.chains.iter().enumerate() {
                let side = ds.chain_side(&ch.chain_id);
                let alpha = view.chain_alpha(side, inputs.ribbon_gate.master, lens);
                if alpha <= min_alpha || ch.ca_positions.len() < 2 {
                    continue;
                }
                let offset = chain_total_offset(view, side, ch.draw_explode_offset);
                let samples = eval_ca_samples(
                    view,
                    ds,
                    chain_idx,
                    ch,
                    side,
                    inputs.ribbon,
                    ribbon_atom_colors.as_deref(),
                );
                let pts: Vec<Vec3> = samples.iter().map(|&(p, _, _)| view.frame.to_local(p) + offset).collect();
                for (i, w) in pts.windows(2).enumerate() {
                    let avg_diameter_a = 0.5 * (samples[i].1 + samples[i + 1].1);
                    let width_pt =
                        (view.camera.zoom * avg_diameter_a).max(view.atom_draw.min_complex_cartoon_width_px);
                    line_draws.push(GpuLineDraw {
                        a: w[0],
                        b: w[1],
                        prev: i.checked_sub(1).map(|k| pts[k]),
                        next: pts.get(i + 2).copied(),
                        color: samples[i].2,
                        alpha: alpha * pres.alphas.fill,
                        width_pt,
                        dash: None,
                        border_pt: pres.border.effective_width_px(view.camera.zoom),
                        border_color: pres.border.color,
                        border_alpha: alpha * pres.alphas.border,
                    });
                }
            }
        } else {
            let extra = (inputs.ribbon.width.lens as u64)
                ^ ((inputs.ribbon.width.fixed.to_bits() as u64) << 8)
                ^ ((inputs.ribbon.width_scale.to_bits() as u64) << 24)
                ^ ((view.atom_draw.complex_cartoon_width_per_zoom.to_bits() as u64) << 40);
            let sig = chain_color_sig(view, ds, lens, inputs.ribbon.color.fixed, extra);
            for (chain_idx, mesh, colors, offset, alpha) in &prism_meshes {
                push_mesh_draw(
                    &mut mesh_draws,
                    GpuMeshKey::Ribbon(*chain_idx),
                    mesh,
                    Some(colors),
                    sig,
                    *offset,
                    Color32::WHITE,
                    Color32::WHITE,
                    *alpha,
                    0.72 * *alpha,
                    pres.culling,
                    pres,
                    min_alpha,
                    view.camera.zoom,
                );
            }
        }
    }

    if draw_cartoon {
        let pres = &inputs.cartoon.presentation;
        let p = &inputs.cartoon.params;
        let mut extra = (pres.quality as u64)
            ^ ((p.helix_smoothing.to_bits() as u64) << 4)
            ^ ((p.helix_radius_a.to_bits() as u64) << 16)
            ^ ((p.helix_arrow as u64) << 28)
            ^ ((p.sheet_width_a.to_bits() as u64) << 32);
        extra ^= (p.sheet_thickness_a.to_bits() as u64)
            ^ ((p.sheet_zigzag as u64) << 8)
            ^ ((p.arrow_flare.to_bits() as u64) << 12)
            ^ ((p.loop_radius_a.to_bits() as u64) << 24)
            ^ ((p.spline_subdiv as u64) << 48);
        let sig = chain_color_sig(view, ds, inputs.cartoon.color.lens, inputs.cartoon.color.fixed, extra);
        for (chain_idx, mesh, colors, offset, alpha) in &dssp_cartoon_meshes {
            push_mesh_draw(
                &mut mesh_draws,
                GpuMeshKey::Cartoon(*chain_idx),
                mesh,
                Some(colors),
                sig,
                *offset,
                Color32::WHITE,
                Color32::WHITE,
                *alpha,
                0.72 * *alpha,
                pres.culling,
                pres,
                min_alpha,
                view.camera.zoom,
            );
        }
    }

    if draw_ball_stick && !ball_stick_meshes.is_empty() {
        let rep = inputs.ball_stick;
        let pres = &rep.presentation;
        let p = &rep.params;
        let mut h = sides_color_sig(view.pal);
        let mut mix = |v: u64| {
            h ^= v;
            h = h.wrapping_mul(0x0100_0000_01b3);
        };
        mix(pres.quality as u64);
        mix(p.scope as u64);
        mix(p.bond_radius_a.to_bits() as u64);
        mix(p.bond_color_mode as u64);
        mix(u32::from_le_bytes(p.bond_color.to_array()) as u64);
        mix((p.show_double_bonds as u64) | ((p.show_aromatic_rings as u64) << 1));
        mix(rep.atom_color.lens as u64);
        mix(u32::from_le_bytes(rep.atom_color.fixed.to_array()) as u64);
        mix(rep.atom_scale.lens as u64);
        mix(rep.atom_scale.fixed.to_bits() as u64);
        mix(view.bfactor_mode as u64);
        mix(ds.active_interface.map_or(u64::MAX, |i| i as u64));

        for entry in &ball_stick_meshes {
            let (side, exp) = ds
                .chains
                .get(entry.chain_idx)
                .map_or((InterfaceSide::None, [0.0; 3]), |ch| (ds.chain_side(&ch.chain_id), ch.draw_explode_offset));
            let offset = chain_total_offset(view, side, exp);
            let alpha = inputs.ball_stick_gate.master;
            if !entry.bond_mesh.triangles.is_empty() {
                push_mesh_draw(
                    &mut mesh_draws,
                    GpuMeshKey::BallStickBonds(entry.chain_idx),
                    &entry.bond_mesh,
                    Some(&entry.bond_colors),
                    h,
                    offset,
                    Color32::WHITE,
                    Color32::WHITE,
                    alpha,
                    0.72 * alpha,
                    pres.culling,
                    pres,
                    min_alpha,
                    view.camera.zoom,
                );
            }
            if let Some((ref sp_mesh, ref sp_cols)) = entry.sphere_mesh {
                push_mesh_draw(
                    &mut mesh_draws,
                    GpuMeshKey::BallStickSpheres(entry.chain_idx),
                    sp_mesh,
                    Some(sp_cols),
                    h,
                    offset,
                    Color32::WHITE,
                    Color32::WHITE,
                    alpha,
                    0.72 * alpha,
                    pres.culling,
                    pres,
                    min_alpha,
                    view.camera.zoom,
                );
            }
        }
    }

    if draw_complex_spheres {
        push_sphere_draws(
            view,
            ds,
            inputs.complex_spheres,
            inputs.complex_spheres_gate.master,
            false,
            &complex_sphere_meshes,
            &mut mesh_draws,
            &mut disc_draws,
            min_alpha,
        );
    }
    if draw_iface_spheres
        && let Some((gate, rep)) = &inputs.interface_spheres
    {
        push_sphere_draws(
            view,
            ds,
            rep,
            gate.master,
            true,
            &iface_sphere_meshes,
            &mut mesh_draws,
            &mut disc_draws,
            min_alpha,
        );
    }

    let (instance_id, draw_gen) = ds.draw_cache_key();
    let texture_id = gpu.render(
        view.rect,
        painter.pixels_per_point(),
        view.backdrop,
        view.camera,
        view.frame.to_local_matrix(),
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
    painter.image(texture_id, view.rect, uv, Color32::WHITE);
    Some(())
}

#[allow(clippy::too_many_arguments)]
fn push_sphere_draws<'a>(
    view: &View,
    ds: &ViewerDataset,
    rep: &SphereRepStyle,
    master: f32,
    interface_only: bool,
    sphere_meshes: &'a [(usize, SurfaceMesh, Vec<Color32>, Vec3)],
    mesh_draws: &mut Vec<GpuMeshDraw<'a>>,
    disc_draws: &mut Vec<GpuDiscDraw>,
    min_alpha: f32,
) {
    let pres = &rep.presentation;
    if let Some(preset) = pres.quality.geodesic_preset() {
        let sig = spheres_color_sig(view, ds, rep, interface_only, preset);
        for (chain_idx, mesh, colors, offset) in sphere_meshes {
            let key = if interface_only {
                GpuMeshKey::InterfaceSpheres(*chain_idx)
            } else {
                GpuMeshKey::Spheres(*chain_idx)
            };
            push_mesh_draw(
                mesh_draws,
                key,
                mesh,
                Some(colors),
                sig,
                *offset,
                Color32::WHITE,
                Color32::WHITE,
                master,
                0.72 * master,
                pres.culling,
                pres,
                min_alpha,
                view.camera.zoom,
            );
        }
    } else {
        let fill_alpha = master * pres.alphas.fill;
        let outline_alpha = master * pres.alphas.border;
        let shaded_3d = pres.quality == SphereQuality::Billboard3D;
        for_each_sphere(view, ds, rep, interface_only, |_, world_pos, offset, _, radius_pt, fill_color, outline| {
            let (outline_color, outline_pt) = outline.unwrap_or((Color32::TRANSPARENT, 0.0));
            disc_draws.push(GpuDiscDraw {
                center: view.frame.to_local(world_pos) + offset,
                radius_pt,
                outline_pt,
                fill_color,
                fill_alpha,
                outline_color,
                outline_alpha,
                shaded_3d,
            });
        });
    }
}
