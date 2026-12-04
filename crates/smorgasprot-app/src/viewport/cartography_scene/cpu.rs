//! CPU `DrawList` fallback painter for the Cartography ("Sandwich") tab.

use super::{
    Ctx, MIN_DRAW_ALPHA, for_each_atom, for_each_backbone_chain, for_each_edge, for_each_territory,
    hinge_segment,
};
use crate::state::Selection;
use crate::style::palette;
use crate::viewport::draw_list::DrawList;
use crate::viewport::grid;
use egui::{Color32, Pos2, Stroke};
use glam::Vec3;
use smorgasprot_core::interface::projection2d::morph_sheet_with_strain;

pub(super) fn paint_cpu_scene(cx: &Ctx, selection: &Selection, nodes: &[(Pos2, f32)]) {
    grid::paint(cx.painter, cx.rect, cx.camera, cx.grid, cx.grid_bounds, cx.grid_color);
    if let Some(([a, b], color, width)) = hinge_segment(cx) {
        let (pa, _) = cx.camera.project(a, cx.rect);
        let (pb, _) = cx.camera.project(b, cx.rect);
        cx.painter.line_segment([pa, pb], Stroke::new(width, color));
    }

    let mut list = DrawList::default();
    let sheet_alpha = cx.s.sheet.alpha.value;
    let pres = &cx.s.sheet.presentation;
    if cx.s.sheet.visible
        && sheet_alpha > MIN_DRAW_ALPHA
        && !cx.iface.draw_geometry.sheet_mesh.vertices.is_empty()
    {
        let morphed = morph_sheet_with_strain(
            &cx.iface.draw_geometry.sheet_mesh,
            &cx.iface.sheet_flat_uv,
            &cx.iface.map.plane,
            cx.s.flatten.value,
            cx.iface.half_buried_sasa_a2,
        );
        let to_local = cx.frame.to_local_matrix();
        let projected: Vec<(Pos2, f32)> = morphed
            .mesh
            .vertices
            .iter()
            .map(|&v| cx.camera.project(to_local.transform_point3(Vec3::from(v)), cx.rect))
            .collect();
        let face_alpha = sheet_alpha * pres.alphas.fill;
        let wf_alpha = sheet_alpha * pres.alphas.wireframe;
        let stroke = if pres.wireframe.enabled && wf_alpha > MIN_DRAW_ALPHA {
            Stroke::new(pres.wireframe.width_px.max(0.5), palette::with_alpha(cx.pal.chrome.ink, wf_alpha))
        } else {
            Stroke::NONE
        };
        for &[i0, i1, i2] in &morphed.mesh.triangles {
            let (u0, u1, u2) = (i0 as usize, i1 as usize, i2 as usize);
            let avg_strain =
                (morphed.vertex_strain[u0] + morphed.vertex_strain[u1] + morphed.vertex_strain[u2]) / 3.0;
            let fill = palette::with_alpha(
                cx.s.sheet_color.sample(cx.pal, avg_strain, cx.s.sheet_fixed_color),
                face_alpha,
            );
            let depth = (projected[u0].1 + projected[u1].1 + projected[u2].1) / 3.0;
            list.triangle([projected[u0].0, projected[u1].0, projected[u2].0], depth, fill, stroke);
        }
    }
    if cx.s.show_backbone {
        for_each_backbone_chain(cx, |pts, color, alpha, width| {
            let stroke = Stroke::new(width, palette::with_alpha(color, alpha));
            let projected: Vec<(Pos2, f32)> = pts.iter().map(|&p| cx.camera.project(p, cx.rect)).collect();
            for w in projected.windows(2) {
                list.segment(w[0].0, w[1].0, 0.5 * (w[0].1 + w[1].1), stroke);
            }
        });
    }
    if cx.s.territories.visible {
        let terr_fill_alpha = cx.s.territories.presentation.alphas.fill;
        for_each_territory(cx, selection, |terr, border_loops, mesh_pts, fill, border, _| {
            if let Some((color, alpha)) = fill {
                let eff_alpha = alpha * terr_fill_alpha;
                if eff_alpha > MIN_DRAW_ALPHA {
                    let projected_mesh: Vec<(Pos2, f32)> =
                        mesh_pts.iter().map(|&p| cx.camera.project(p, cx.rect)).collect();
                    let c = palette::with_alpha(color, eff_alpha);
                    for tri in &terr.contour_triangles {
                        let [i0, i1, i2] = tri.map(|i| i as usize);
                        if i0 < projected_mesh.len() && i1 < projected_mesh.len() && i2 < projected_mesh.len() {
                            let depth = (projected_mesh[i0].1 + projected_mesh[i1].1 + projected_mesh[i2].1) / 3.0;
                            list.triangle(
                                [projected_mesh[i0].0, projected_mesh[i1].0, projected_mesh[i2].0],
                                depth,
                                c,
                                Stroke::NONE,
                            );
                        }
                    }
                }
            }
            if let Some((color, alpha, width)) = border {
                let stroke = Stroke::new(width, palette::with_alpha(color, alpha));
                for border_pts in border_loops {
                    let projected: Vec<(Pos2, f32)> = border_pts.iter().map(|&p| cx.camera.project(p, cx.rect)).collect();
                    let n = projected.len();
                    for i in 0..n {
                        let (a, b) = (projected[i], projected[(i + 1) % n]);
                        list.segment(a.0, b.0, 0.5 * (a.1 + b.1), stroke);
                    }
                }
            }
        });
    }
    let edge_alpha_mul = cx.s.edges.presentation.alphas.fill;
    if edge_alpha_mul > MIN_DRAW_ALPHA {
        for_each_edge(cx, selection, |e, color, alpha, width| {
            let stroke = Stroke::new(width, palette::with_alpha(color, alpha * edge_alpha_mul));
            let (a, b) = (nodes[e.a.0 as usize], nodes[e.b.0 as usize]);
            list.segment(a.0, b.0, 0.5 * (a.1 + b.1), stroke);
        });
    }
    let atom_alpha_mul = cx.s.atoms.presentation.alphas.fill;
    for_each_atom(cx, selection, |idx, radius, fill, outline| {
        let (pos, depth) = nodes[idx];
        let fill_color = fill.map_or(Color32::TRANSPARENT, |(c, a)| palette::with_alpha(c, a * atom_alpha_mul));
        let stroke = outline.map_or(Stroke::NONE, |(c, a, w)| Stroke::new(w, palette::with_alpha(c, a * atom_alpha_mul)));
        if atom_alpha_mul > MIN_DRAW_ALPHA && (fill_color != Color32::TRANSPARENT || stroke != Stroke::NONE) {
            list.disc(pos, radius, depth, fill_color, stroke);
        }
    });
    list.paint(cx.painter);
}
