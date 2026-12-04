//! `wgpu` GPU scene assembly for the Cartography ("Sandwich") tab.

use super::{
    COPLANAR_LAYER_STEP_A, Ctx, MIN_DRAW_ALPHA, camera_toward_vec, for_each_atom,
    for_each_backbone_chain, for_each_edge, for_each_territory, hash_dynamic_mesh, hinge_segment,
};
use crate::meshes::ball_stick::push_cylinder_segment;
use crate::meshes::spheres::build_geodesic_spheres_mesh;
use crate::render::{GpuDiscDraw, GpuLineDraw, GpuMeshKey, GpuSurfaceRenderer};
use crate::state::{RenderingSettings, RibbonStyle, Selection, SphereQuality};
use crate::viewport::grid;
use crate::viewport::scene_common::push_mesh_draw;
use egui::{Color32, Pos2, Rect};
use glam::Vec3;
use smorgasprot_core::InterfaceSide;
use smorgasprot_core::interface::projection2d::morph_sheet_with_strain;
use smorgasprot_core::mesh::SurfaceMesh;
use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};

pub(super) fn paint_gpu_scene(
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
        grid::for_each_segment(cx.grid, cx.grid_bounds, |a, b| {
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
                let (outline_color, outline_alpha, outline_pt) =
                    outline.unwrap_or((Color32::TRANSPARENT, 0.0, 0.0));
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
        push_mesh_draw(
            &mut mesh_draws,
            GpuMeshKey::CartographySheet(iface_idx),
            &morphed.mesh,
            Some(vcols),
            color_sig,
            Vec3::ZERO,
            Color32::WHITE,
            cx.pal.chrome.ink,
            sheet_alpha,
            sheet_alpha,
            cx.s.sheet.presentation.culling,
            &cx.s.sheet.presentation,
            MIN_DRAW_ALPHA,
            cx.camera.zoom,
        );
    }
    for (slot, entry) in terr_meshes.iter().enumerate() {
        if let Some((mesh, vcols, alpha, sig)) = entry {
            push_mesh_draw(
                &mut mesh_draws,
                GpuMeshKey::CartographyTerritories(iface_idx, slot as u8),
                mesh,
                Some(vcols),
                *sig,
                Vec3::ZERO,
                Color32::WHITE,
                cx.pal.chrome.ink,
                *alpha,
                *alpha,
                cx.s.territories.presentation.culling,
                &cx.s.territories.presentation,
                MIN_DRAW_ALPHA,
                cx.camera.zoom,
            );
        }
    }
    for (bucket, entry) in edge_meshes.iter().enumerate() {
        if let Some((mesh, vcols, alpha, sig)) = entry {
            push_mesh_draw(
                &mut mesh_draws,
                GpuMeshKey::CartographyEdges(iface_idx, bucket as u8),
                mesh,
                Some(vcols),
                *sig,
                Vec3::ZERO,
                Color32::WHITE,
                cx.pal.chrome.ink,
                *alpha,
                *alpha,
                edge_pres.culling,
                edge_pres,
                MIN_DRAW_ALPHA,
                cx.camera.zoom,
            );
        }
    }
    for (slot, entry) in atom_meshes.iter().enumerate() {
        if let Some((mesh, vcols, alpha, sig)) = entry {
            push_mesh_draw(
                &mut mesh_draws,
                GpuMeshKey::CartographyAtoms(iface_idx, slot as u8),
                mesh,
                Some(vcols),
                *sig,
                Vec3::ZERO,
                Color32::WHITE,
                cx.pal.chrome.ink,
                *alpha,
                *alpha,
                atom_pres.culling,
                atom_pres,
                MIN_DRAW_ALPHA,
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
