//! 2D `egui::Painter` overlays painted above the Cartography ("Sandwich") scene:
//! selection/hover highlights and residue/atom text labels.

use super::{
    ATOM_FONT_MAX_PX, ATOM_FONT_MIN_PX, ATOM_FONT_ZOOM_SCALE, ATOM_LABEL_ALPHA_SCALE,
    ATOM_LABEL_OFFSET_PX, Ctx, LABEL_PILL_ALPHA, MIN_DRAW_ALPHA, OUTLINE_GAP_PX,
    TERRITORY_FONT_MAX_PX, TERRITORY_FONT_MIN_PX, TERRITORY_FONT_ZOOM_SCALE,
    TERRITORY_LABEL_ALPHA_SCALE, for_each_edge,
};
use crate::state::{ColorLens, SIDE_PAINT_ORDER, Selection, TerritoryColorLens};
use crate::style::{LabelColorLens, LabelPosition, LabelStyle, ScalarMetric, lenses, palette};
use egui::{Align2, Color32, FontId, Pos2, Stroke, vec2};
use glam::Vec3;
use smorgasprot_core::structure::{AtomIdx, ResidueIdx};

/// Outlines in the highlight colour around the selected atom, contact edge (with its atoms) and
/// territory, thick; the same around whatever is under the pointer, thin. Only drawn items are
/// outlined.
pub(super) fn paint_highlights(cx: &Ctx, selection: &Selection, nodes: &[(Pos2, f32)]) {
    let hover = Stroke::new(cx.highlight.hover_width_px, cx.highlight_color);
    let select = Stroke::new(cx.highlight.selection_width_px, cx.highlight_color);

    let territory = |residue: Option<ResidueIdx>, stroke: Stroke| {
        let Some(residue) = residue.filter(|_| cx.s.territories.visible) else { return };
        let Some(terr) = cx.iface.map.territories.iter().find(|t| t.global_residue == residue) else { return };
        if cx.s.side_alpha(terr.side) > MIN_DRAW_ALPHA {
            for ring in cx.territory_loops(terr) {
                let points = ring.into_iter().map(|p| cx.camera.project(p, cx.rect).0).collect();
                cx.painter.add(egui::Shape::closed_line(points, stroke));
            }
        }
    };
    territory(selection.selected_residue, select);
    territory(selection.hovered_residue, hover);

    if selection.selected_edge.is_some() || selection.hovered_edge.is_some() {
        for_each_edge(cx, selection, |e, _, _, width_pt| {
            let (Some(na), Some(nb)) = (cx.ds.node(e.a), cx.ds.node(e.b)) else { return };
            let (ga, gb) = (na.global_atom, nb.global_atom);
            let stroke = if selection.is_edge_selected(ga, gb) {
                select
            } else if selection.is_edge_hovered(ga, gb) {
                hover
            } else {
                return;
            };
            let (a, b) = (nodes[e.a.0 as usize].0, nodes[e.b.0 as usize].0);
            cx.painter.add(egui::Shape::closed_line(stadium(a, b, 0.5 * width_pt + OUTLINE_GAP_PX), stroke));
        });
    }

    let ring = |atom: AtomIdx, stroke: Stroke| {
        if !cx.s.atoms.visible {
            return;
        }
        let Some(node) = cx.ds.node_by_global_atom(atom) else { return };
        let radius = cx.atom_radius(node);
        if cx.s.side_alpha(node.side) > MIN_DRAW_ALPHA && radius > 0.0 {
            cx.painter.circle_stroke(nodes[node.idx.0 as usize].0, radius + OUTLINE_GAP_PX, stroke);
        }
    };
    let ends = |edge: Option<(AtomIdx, AtomIdx)>| edge.into_iter().flat_map(|(a, b)| [a, b]);
    for atom in selection.selected_atom.into_iter().chain(ends(selection.selected_edge)) {
        ring(atom, select);
    }
    for atom in selection.hovered_atom.into_iter().chain(ends(selection.hovered_edge)) {
        ring(atom, hover);
    }
}

/// The outline of a capsule of half-width `r` around segment `a`–`b`, as a closed polyline.
pub(super) fn stadium(a: Pos2, b: Pos2, r: f32) -> Vec<Pos2> {
    const ARC_STEPS: usize = 10;
    let dir = (b - a).normalized();
    let dir = if dir.is_finite() && dir != egui::Vec2::ZERO { dir } else { egui::Vec2::X };
    let base = dir.angle();
    let arc = |center: Pos2, start: f32| {
        (0..=ARC_STEPS).map(move |i| {
            let t = start + std::f32::consts::PI * i as f32 / ARC_STEPS as f32;
            center + r * egui::Vec2::angled(t)
        })
    };
    // The end cap sweeps the far side of `b`, then the start cap the far side of `a`.
    let half_pi = std::f32::consts::FRAC_PI_2;
    arc(b, base - half_pi).chain(arc(a, base + half_pi)).collect()
}

/// A label's colour for the lens-independent cases: theme ink, fixed, or a metric's colormap at
/// `metric`'s normalized value.
fn label_color(cx: &Ctx, style: &LabelStyle, metric: Option<(ScalarMetric, f32)>) -> Color32 {
    match (style.color.lens, metric) {
        (_, Some((m, t))) => lenses::sample_metric_color(m, t, cx.pal),
        (LabelColorLens::Fixed, None) => style.color.fixed,
        _ => cx.pal.chrome.ink,
    }
}

/// Multiplier on a label's base font size: the `× scale`, times a data-driven factor in
/// `[0.75, 1.5]` when sized by a metric (normalized value `t`).
fn label_size_factor(style: &LabelStyle, t: Option<f32>) -> f32 {
    style.size_scale * t.map_or(1.0, |t| 0.75 + 0.75 * t)
}

/// Paints `text` anchored at `pos`, optionally over a rounded pill in the viewport colour.
#[allow(clippy::too_many_arguments)]
fn paint_label(cx: &Ctx, pos: Pos2, align: Align2, text: String, px: f32, color: Color32, pill: bool, alpha: f32) {
    let galley = cx.painter.layout_no_wrap(text, FontId::proportional(px), palette::with_alpha(color, alpha));
    let rect = align.anchor_size(pos, galley.size());
    if pill {
        let pad = vec2(0.4 * px, 0.1 * px);
        let bg = palette::with_alpha(cx.pal.chrome.viewport_bg, alpha * LABEL_PILL_ALPHA);
        cx.painter.rect_filled(rect.expand2(pad), 0.5 * rect.height() + pad.y, bg);
    }
    cx.painter.galley(rect.min, galley, Color32::PLACEHOLDER);
}

/// Topmost z-layer: territory and atom text labels painted above all polygons, edges, and atom discs.
pub(super) fn paint_labels(cx: &Ctx, nodes: &[(Pos2, f32)]) {
    if cx.s.territories.labels.enabled {
        let terr_px = (cx.camera.zoom * TERRITORY_FONT_ZOOM_SCALE).clamp(TERRITORY_FONT_MIN_PX, TERRITORY_FONT_MAX_PX);
        let blend = cx.s.contour_sheet_blend.clamp(0.0, 0.99);
        for side in SIDE_PAINT_ORDER {
            let alpha = cx.s.side_alpha(side);
            if alpha <= MIN_DRAW_ALPHA {
                continue;
            }
            for terr in cx.iface.map.territories.iter().filter(|t| t.side == side && !t.contours.is_empty()) {
                if let Some(label_text) = lenses::format_territory_label(
                    terr,
                    &cx.iface.map.nodes,
                    &cx.iface.atom_meta,
                    &cx.s.territories.labels,
                ) {
                    let p_atom = Vec3::from(terr.label_center_3d);
                    let p_sheet = Vec3::from(terr.label_center_3d_sheet);
                    let label_3d = p_atom.lerp(p_sheet, blend).to_array();
                    let center_pos = cx.morph(label_3d, terr.label_center_uv, side).0;
                    let (label_pos, align) = match cx.s.territories.labels.position {
                        LabelPosition::Center => (center_pos, Align2::CENTER_CENTER),
                        LabelPosition::Top => {
                            let min_y = terr
                                .contours
                                .iter()
                                .flat_map(|ring| {
                                    ring.uv.iter().zip(&ring.atoms_3d).enumerate().map(|(i, (&uv, &pa))| {
                                        let pa = Vec3::from(pa);
                                        let ps = ring.sheet_3d.get(i).map_or(pa, |&p| Vec3::from(p));
                                        cx.morph(pa.lerp(ps, blend).to_array(), uv, side).0.y
                                    })
                                })
                                .fold(center_pos.y, f32::min);
                            (Pos2::new(center_pos.x, min_y - ATOM_LABEL_OFFSET_PX), Align2::CENTER_BOTTOM)
                        }
                    };
                    let style = &cx.s.territories.labels.style;
                    let nodes = &cx.iface.map.nodes;
                    let norm = |m: ScalarMetric| m.territory_norm(terr, nodes, cx.s.bfactor_mode, cx.lenses);
                    let color = match style.color.lens {
                        LabelColorLens::MatchFill if cx.s.territories.fill.lens != TerritoryColorLens::Off => {
                            lenses::territory_fill_color(
                                terr,
                                nodes,
                                &cx.iface.atom_meta,
                                cx.s.territories.fill.lens,
                                cx.s.territories.fill.fixed,
                                cx.s.bfactor_mode,
                                cx.lenses,
                                cx.pal,
                            )
                        }
                        LabelColorLens::MatchFill => cx.pal.sides.side(terr.side),
                        lens => label_color(cx, style, lens.scalar_metric().map(|m| (m, norm(m)))),
                    };
                    let px = terr_px * label_size_factor(style, style.size.scalar_metric().map(norm));
                    let alpha = alpha * TERRITORY_LABEL_ALPHA_SCALE;
                    paint_label(cx, label_pos, align, label_text, px, color, style.pill, alpha);
                }
            }
        }
    }

    if cx.s.atoms.labels.enabled {
        let atom_px = (cx.camera.zoom * ATOM_FONT_ZOOM_SCALE).clamp(ATOM_FONT_MIN_PX, ATOM_FONT_MAX_PX);
        let style = &cx.s.atoms.labels.style;
        for ((node, meta), &(pos, _)) in cx.iface.map.nodes.iter().zip(&cx.iface.atom_meta).zip(nodes) {
            let alpha = cx.s.side_alpha(node.side);
            if alpha <= MIN_DRAW_ALPHA {
                continue;
            }
            if let Some(label_text) = lenses::format_atom_label(node, meta, &cx.s.atoms.labels) {
                let (label_pos, align) = match cx.s.atoms.labels.position {
                    LabelPosition::Center => (pos, Align2::CENTER_CENTER),
                    LabelPosition::Top => {
                        let radius = cx.atom_radius(node);
                        (pos + vec2(0.0, -(radius + ATOM_LABEL_OFFSET_PX)), Align2::CENTER_BOTTOM)
                    }
                };
                let norm = |m: ScalarMetric| m.atom_norm(node, cx.s.bfactor_mode, cx.lenses);
                let color = match style.color.lens {
                    LabelColorLens::MatchFill if cx.s.atoms.fill.lens != ColorLens::Off => lenses::atom_fill_color(
                        node,
                        meta,
                        cx.s.atoms.fill.lens,
                        cx.s.atoms.fill.fixed,
                        cx.s.bfactor_mode,
                        cx.lenses,
                        cx.pal,
                    ),
                    LabelColorLens::MatchFill => cx.pal.sides.side(node.side),
                    lens => label_color(cx, style, lens.scalar_metric().map(|m| (m, norm(m)))),
                };
                let px = atom_px * label_size_factor(style, style.size.scalar_metric().map(norm));
                paint_label(cx, label_pos, align, label_text, px, color, style.pill, alpha * ATOM_LABEL_ALPHA_SCALE);
            }
        }
    }
}
