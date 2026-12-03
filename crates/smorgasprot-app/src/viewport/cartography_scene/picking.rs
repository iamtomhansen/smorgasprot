//! Screen-space node projection and hit-testing (atom → contact edge → residue territory)
//! for the Cartography ("Sandwich") scene.

use super::{Ctx, EDGE_PICK_RADIUS_PX, MIN_INTERACTIVE_ALPHA, PICK_RADIUS_PX, for_each_edge, for_each_territory};
use crate::dataset::ViewerDataset;
use crate::state::{CartographyViewSettings, Selection, UiState};
use crate::viewport::plane_space::PlaneFrame;
use egui::{Painter, Pos2, Rect};
use smorgasprot_core::AtomNodeIdx;
use smorgasprot_core::structure::{AtomIdx, ResidueIdx};

/// Screen `(position, depth)` of every interface node under the current morph, indexed like `map.nodes`.
pub fn project_nodes(ds: &ViewerDataset, rect: Rect, s: &CartographyViewSettings) -> Vec<(Pos2, f32)> {
    let Some(iface) = ds.active_interface() else { return Vec::new() };
    let frame = PlaneFrame::from(&iface.map);
    iface
        .map
        .nodes
        .iter()
        .map(|n| {
            let uv = if s.use_relaxed_uv { n.pos_uv } else { n.pos_uv_raw };
            let local = frame.morph(n.pos_3d.to_array(), uv.to_array(), n.side, s.flatten.value, s.book.value);
            s.camera.project(local, rect)
        })
        .collect()
}

/// Nearest visible node within [`PICK_RADIUS_PX`] of `pointer`.
pub fn pick_atom(
    ds: &ViewerDataset,
    s: &CartographyViewSettings,
    nodes: &[(Pos2, f32)],
    pointer: Pos2,
) -> Option<AtomNodeIdx> {
    if !s.atoms.visible {
        return None;
    }
    let iface = ds.active_interface()?;
    nodes
        .iter()
        .zip(&iface.map.nodes)
        .filter(|(_, n)| s.side_alpha(n.side) > MIN_INTERACTIVE_ALPHA)
        .map(|(&(p, _), n)| (p.distance_sq(pointer), n.idx))
        .filter(|(d2, _)| *d2 < PICK_RADIUS_PX * PICK_RADIUS_PX)
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, idx)| idx)
}

/// What a click in Sandwich lands on.
pub enum Pick {
    Atom(AtomNodeIdx),
    /// A contact edge, by its endpoints' global atoms.
    Edge(AtomIdx, AtomIdx),
    /// A residue territory, by its residue.
    Territory(ResidueIdx),
    Background,
}

impl Pick {
    /// The atom, residue and contact this pick points at: an atom brings its residue along.
    pub fn targets(&self, ds: &ViewerDataset) -> (Option<AtomIdx>, Option<ResidueIdx>, Option<(AtomIdx, AtomIdx)>) {
        match *self {
            Pick::Atom(idx) => {
                let node = ds.node(idx);
                let residue = node.and_then(|n| ds.territory(n.territory)).map(|t| t.global_residue);
                (node.map(|n| n.global_atom), residue, None)
            }
            Pick::Edge(a, b) => (None, None, Some(Selection::edge_key(a, b))),
            Pick::Territory(residue) => (None, Some(residue), None),
            Pick::Background => (None, None, None),
        }
    }
}

/// What a click at `pointer` selects, by priority: atom, contact edge, territory, else background.
/// Only what is drawn can be picked.
pub fn pick(
    painter: &Painter,
    rect: Rect,
    ds: &ViewerDataset,
    state: &UiState,
    nodes: &[(Pos2, f32)],
    pointer: Pos2,
) -> Pick {
    if let Some(idx) = pick_atom(ds, &state.cartography, nodes, pointer) {
        return Pick::Atom(idx);
    }
    let Some(iface) = ds.active_interface() else { return Pick::Background };
    let cx = Ctx::new(painter, rect, ds, iface, state);
    // Unselected styling, so a highlighted (wider) edge is no easier to hit than any other.
    let unselected = Selection::default();

    let mut nearest_edge: Option<(f32, AtomNodeIdx, AtomNodeIdx)> = None;
    for_each_edge(&cx, &unselected, |e, _, _, width_pt| {
        let (Some(&(a, _)), Some(&(b, _))) = (nodes.get(e.a.0 as usize), nodes.get(e.b.0 as usize)) else { return };
        let d = distance_to_segment(pointer, a, b);
        if d <= (0.5 * width_pt).max(EDGE_PICK_RADIUS_PX) && nearest_edge.is_none_or(|(best, ..)| d < best) {
            nearest_edge = Some((d, e.a, e.b));
        }
    });
    if let Some((_, a, b)) = nearest_edge
        && let (Some(a), Some(b)) = (ds.node(a), ds.node(b))
    {
        return Pick::Edge(a.global_atom, b.global_atom);
    }

    if cx.s.territories.visible {
        let mut hit = None;
        // Later territories paint on top, so the last hit is the visible one.
        for_each_territory(&cx, &unselected, |terr, loops, _, fill, border, _| {
            if fill.is_none() && border.is_none() {
                return;
            }
            let screen: Vec<Vec<Pos2>> =
                loops.iter().map(|ring| ring.iter().map(|&p| cx.camera.project(p, rect).0).collect()).collect();
            if inside_rings(pointer, &screen) {
                hit = Some(terr.global_residue);
            }
        });
        if let Some(residue) = hit {
            return Pick::Territory(residue);
        }
    }
    Pick::Background
}

pub(super) fn distance_to_segment(p: Pos2, a: Pos2, b: Pos2) -> f32 {
    let ab = b - a;
    let t = if ab.length_sq() > 0.0 { ((p - a).dot(ab) / ab.length_sq()).clamp(0.0, 1.0) } else { 0.0 };
    p.distance(a + ab * t)
}

/// Even-odd test against all `rings` together, so holes count as outside.
pub(super) fn inside_rings(p: Pos2, rings: &[Vec<Pos2>]) -> bool {
    let mut inside = false;
    for ring in rings {
        for (i, &a) in ring.iter().enumerate() {
            let b = ring[(i + 1) % ring.len()];
            if (a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x) {
                inside = !inside;
            }
        }
    }
    inside
}
