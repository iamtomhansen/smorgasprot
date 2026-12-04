//! CPU `DrawList` fallback painters for the Complex / Garnish 3D viewport.

use super::{
    LIGHT_DIR, SceneInputs, View, chain_total_offset, collect_dssp_cartoon_meshes,
    collect_geodesic_sphere_meshes, eval_ca_samples, for_each_sphere, interface_complex_offset,
    mesh_wireframe_stroke,
};
use crate::dataset::{InterfaceViewData, ViewerDataset};
use crate::meshes::cartoon::build_cartoon_prism_mesh;
use crate::state::{
    BoundaryLayerStyle, InterfaceDisplayMode, MeshShading, RibbonStyle, SphereRepStyle,
    SurfaceCulling,
};
use crate::style::{lenses, palette};
use crate::viewport::draw_list::DrawList;
use egui::{Color32, Pos2, Stroke};
use glam::Vec3;
use smorgasprot_core::InterfaceSide;
use smorgasprot_core::mesh::SurfaceMesh;

/// CPU fallback: molecular surface per chain.
pub(super) fn add_chain_surfaces(list: &mut DrawList, view: &View, ds: &ViewerDataset, inputs: &SceneInputs<'_>) {
    let lens = inputs.surface.color.lens;
    let pres = &inputs.surface.presentation;
    let show_faces = pres.alphas.fill > view.opacity.min_draw_alpha;
    let wf_width = if pres.wireframe.enabled { pres.wireframe.width_px } else { 0.0 };
    for (chain_idx, ch) in ds.chains.iter().enumerate() {
        let side = ds.chain_side(&ch.chain_id);
        let offset = chain_total_offset(view, side, ch.draw_explode_offset);
        let alpha = view.chain_alpha(side, inputs.surfaces_gate.master, lens);
        let base = view
            .chain_highlight(chain_idx)
            .tint(lenses::chain_surface_color(chain_idx, side, lens, inputs.surface.color.fixed, view.pal));
        let edge = mesh_wireframe_stroke(wf_width, base, 0.72 * alpha * pres.alphas.wireframe);
        add_mesh(list, view, &ch.draw_surface_mesh, offset, ds.culling, pres.shading, |_, shade| {
            let fill = if show_faces {
                palette::shaded(base, shade, alpha * pres.alphas.fill)
            } else {
                Color32::TRANSPARENT
            };
            (fill, edge)
        });
    }
}

/// CPU fallback: derived interface boundary mesh.
pub(super) fn add_interface_geometry(
    list: &mut DrawList,
    view: &View,
    ds: &ViewerDataset,
    iface: &InterfaceViewData,
    mode: InterfaceDisplayMode,
    boundary: &BoundaryLayerStyle,
) {
    let a = boundary.alpha.value;
    let geo = &iface.draw_geometry;
    let sides = &view.pal.sides;
    let offset = interface_complex_offset(view, ds);
    let pres = &boundary.presentation;
    let show_faces = pres.alphas.fill > view.opacity.min_draw_alpha;
    let wf_width = if pres.wireframe.enabled { pres.wireframe.width_px } else { 0.0 };
    match mode {
        InterfaceDisplayMode::SmoothedSdf => {
            let edge = mesh_wireframe_stroke(wf_width, sides.sheet, 0.86 * a * pres.alphas.wireframe);
            add_mesh(list, view, &geo.sheet_mesh, offset, pres.culling, pres.shading, |_, shade| {
                let fill = if show_faces {
                    palette::shaded(sides.sheet, shade, a * 0.78 * pres.alphas.fill)
                } else {
                    Color32::TRANSPARENT
                };
                (fill, edge)
            });
        }
        InterfaceDisplayMode::ContactEnvelope => {
            for (mesh, side) in [
                (&geo.envelope_mesh_a, InterfaceSide::SideA),
                (&geo.envelope_mesh_b, InterfaceSide::SideB),
            ] {
                let base = sides.envelope(side);
                let edge = mesh_wireframe_stroke(wf_width, base, 0.63 * a * pres.alphas.wireframe);
                add_mesh(list, view, mesh, offset, pres.culling, pres.shading, |_, shade| {
                    let fill = if show_faces {
                        palette::shaded(base, shade, a * pres.alphas.fill)
                    } else {
                        Color32::TRANSPARENT
                    };
                    (fill, edge)
                });
            }
        }
        InterfaceDisplayMode::NegativeSpace => {
            let edge = mesh_wireframe_stroke(wf_width, sides.void, 0.78 * a * pres.alphas.wireframe);
            add_mesh(list, view, &geo.negative_mesh, offset, pres.culling, pres.shading, |_, shade| {
                let fill = if show_faces {
                    palette::shaded(sides.void, shade, a * pres.alphas.fill)
                } else {
                    Color32::TRANSPARENT
                };
                (fill, edge)
            });
        }
        InterfaceDisplayMode::CavitiesBuried => {
            let edge = mesh_wireframe_stroke(wf_width, sides.cavity_buried, 0.78 * a * pres.alphas.wireframe);
            let hl = super::cavity_highlight_colors(&geo.cavities, true, sides.cavity_buried, view);
            add_mesh(list, view, &geo.cavities.buried_mesh, offset, pres.culling, pres.shading, |v, shade| {
                let base = hl.as_ref().and_then(|(c, _)| c.get(v).copied()).unwrap_or(sides.cavity_buried);
                let fill = if show_faces {
                    palette::shaded(base, shade, a * pres.alphas.fill)
                } else {
                    Color32::TRANSPARENT
                };
                (fill, edge)
            });
        }
        InterfaceDisplayMode::CavitiesChannel => {
            let edge = mesh_wireframe_stroke(wf_width, sides.cavity_channel, 0.78 * a * pres.alphas.wireframe);
            let hl = super::cavity_highlight_colors(&geo.cavities, false, sides.cavity_channel, view);
            add_mesh(list, view, &geo.cavities.channel_mesh, offset, pres.culling, pres.shading, |v, shade| {
                let base = hl.as_ref().and_then(|(c, _)| c.get(v).copied()).unwrap_or(sides.cavity_channel);
                let fill = if show_faces {
                    palette::shaded(base, shade, a * pres.alphas.fill)
                } else {
                    Color32::TRANSPARENT
                };
                (fill, edge)
            });
        }
    }
}

/// CPU fallback: Cα trace per chain as thick segments or 3D 8-sided prism meshes.
pub(super) fn add_ribbon(list: &mut DrawList, view: &View, ds: &ViewerDataset, inputs: &SceneInputs<'_>) {
    let width = (view.camera.zoom * inputs.ribbon.width.fixed * inputs.ribbon.width_scale)
        .max(view.atom_draw.min_complex_cartoon_width_px);
    let lens = inputs.ribbon.color.lens;
    let pres = &inputs.ribbon.presentation;
    for (chain_idx, ch) in ds.chains.iter().enumerate() {
        let side = ds.chain_side(&ch.chain_id);
        let offset = chain_total_offset(view, side, ch.draw_explode_offset);
        let alpha = view.chain_alpha(side, inputs.ribbon_gate.master, lens);
        let color = lenses::chain_cartoon_color(chain_idx, side, lens, inputs.ribbon.color.fixed, view.pal);
        if pres.quality == RibbonStyle::Capsule2D {
            let stroke = Stroke::new(width, palette::with_alpha(color, alpha * pres.alphas.fill));
            let pts: Vec<(Pos2, f32)> = ch.ca_positions.iter().map(|&p| view.project(p, offset)).collect();
            for w in pts.windows(2) {
                list.segment(w[0].0, w[1].0, 0.5 * (w[0].1 + w[1].1), stroke);
            }
        } else {
            let mut samples = eval_ca_samples(view, ds, chain_idx, ch, side, inputs.ribbon, None);
            for s in &mut samples {
                s.1 *= 0.5;
            }
            let (mesh, colors) = build_cartoon_prism_mesh(&samples, 8);
            add_mesh(list, view, &mesh, offset, pres.culling, pres.shading, |v, shade| {
                let c = colors.get(v).copied().unwrap_or(color);
                (palette::shaded(c, shade, alpha * pres.alphas.fill), Stroke::NONE)
            });
        }
    }
}

/// CPU fallback: DSSP Helix–Sheet–Loop cartoon meshes.
pub(super) fn add_cartoon(list: &mut DrawList, view: &View, ds: &ViewerDataset, inputs: &SceneInputs<'_>) {
    let pres = &inputs.cartoon.presentation;
    let min_alpha = view.opacity.min_draw_alpha;
    for (_, mesh, colors, offset, alpha) in
        collect_dssp_cartoon_meshes(view, ds, inputs.cartoon, inputs.cartoon_gate.master, min_alpha)
    {
        add_mesh(list, view, &mesh, offset, pres.culling, pres.shading, |v, shade| {
            let c = colors.get(v).copied().unwrap_or(Color32::WHITE);
            (palette::shaded(c, shade, alpha * pres.alphas.fill), Stroke::NONE)
        });
    }
}

/// CPU fallback: complex or interface heavy-atom spheres.
pub(super) fn add_sphere_rep(
    list: &mut DrawList,
    view: &View,
    ds: &ViewerDataset,
    rep: &SphereRepStyle,
    master: f32,
    interface_only: bool,
) {
    let pres = &rep.presentation;
    if pres.quality.geodesic_preset().is_some() {
        let fill_alpha = master * pres.alphas.fill;
        for (chain_idx, mesh, colors, offset) in collect_geodesic_sphere_meshes(view, ds, rep, interface_only) {
            let _ = chain_idx;
            add_mesh(list, view, &mesh, offset, pres.culling, pres.shading, |v, shade| {
                (palette::shaded(colors[v], shade, fill_alpha), Stroke::NONE)
            });
        }
    } else {
        let fill_alpha = master * pres.alphas.fill;
        let border_alpha = master * pres.alphas.border;
        for_each_sphere(view, ds, rep, interface_only, |_, world_pos, offset, _, radius_pt, base_color, outline| {
            let local_center = view.frame.to_local(world_pos) + offset;
            let (center, depth) = view.camera.project(local_center, view.rect);
            let fill = palette::with_alpha(base_color, fill_alpha);
            let stroke = outline.map_or(Stroke::NONE, |(c, w)| Stroke::new(w, palette::with_alpha(c, border_alpha)));
            list.disc(center, radius_pt, depth, fill, stroke);
        });
    }
}

fn add_mesh(
    list: &mut DrawList,
    view: &View,
    mesh: &SurfaceMesh,
    offset: Vec3,
    culling: SurfaceCulling,
    shading: MeshShading,
    mut style: impl FnMut(usize, f32) -> (Color32, Stroke),
) {
    if mesh.triangles.is_empty() {
        return;
    }
    let projected: Vec<(Pos2, f32)> = mesh.vertices.iter().map(|&v| view.project(v, offset)).collect();

    for &[i0, i1, i2] in &mesh.triangles {
        let (v0, v1, v2) = (i0 as usize, i1 as usize, i2 as usize);
        let (p0, p1, p2) = (projected[v0], projected[v1], projected[v2]);

        let cross_z = (p1.0.x - p0.0.x) * (p2.0.y - p0.0.y) - (p1.0.y - p0.0.y) * (p2.0.x - p0.0.x);
        match culling {
            SurfaceCulling::None => {}
            SurfaceCulling::Backfaces if cross_z > 0.0 => continue,
            SurfaceCulling::Frontfaces if cross_z < 0.0 => continue,
            _ => {}
        }
        let shade = match shading {
            MeshShading::Unlit => 1.0,
            MeshShading::Flat | MeshShading::Smooth => {
                let n =
                    (Vec3::from(mesh.normals[v0]) + Vec3::from(mesh.normals[v1]) + Vec3::from(mesh.normals[v2])) / 3.0;
                0.55 + 0.45 * n.dot(LIGHT_DIR).abs()
            }
        };
        let (fill, edge) = style(v0, shade);
        let depth = (p0.1 + p1.1 + p2.1) / 3.0;
        list.triangle([p0.0, p1.0, p2.0], depth, fill, edge);
    }
}
