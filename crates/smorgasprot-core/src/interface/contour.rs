//! Residue territory 2D/3D contour generation.
//! 
//! ## Summary
//! This is just a visualization layer tool. It draws borders around the 2D projections of residues
//! and/or molecules in the interface map. [`compute_territory_contours`] is the main entry point,
//! and it computes the model's [`ResidueTerritory`]s.
//! 
//! ## Considerations
//! The size of the contour is scaled by the buried surface area of each atom, giving a visual
//! sense of the relative contribution of each atom and residue to the interface. I considered
//! allowing other data to be embedded in the contour size channel, but found that these alternate
//! views were less useful at best, misleading at worst. The buried surface area is an intuitive
//! choice.
//! 
//! A union is applied to same-residue contours, which is then smoothed. A "bridge" is added to
//! make the whole residue contiguous ([`route_bridges_for_disconnected`]).
//! 
//! ## TODO
//! - This style of contour could be called "blobby Voronoi" or similar, but others could be made
//!   available.
//! - Presets could be added for e.g. "shrinkwrap" and "True ΔSASA" contour styles, which would be
//!   useful for publication figures.
//! - Support SVG export of contours for vector graphics and publication figures.

use super::definition::InterfaceSide;
use super::model::{AtomNode, ProjectionPlane, ResidueTerritory};
use crate::model::SurfaceMesh;
use crate::spatial::SpatialGrid;
use glam::{Vec2, Vec3};
use std::cmp::Ordering;
use std::collections::{BinaryHeap, VecDeque};

crate::param_group! {
    /// Padded, Voronoi-clipped residue territory contours on the 2D map.
    pub struct ContourParams("contour", "Residue Territories") {
        /// Blend between shrinkwrap (`0.0`) and true buried-SASA circle area `π r² = ΔSASA` (`1.0`).
        #[desc = "How accurately the padding radius reflects the buried surface area of each atom. 1 = true ΔSASA, but is often less readable."]
        sasa_area_scale: f32 = 0.75, 0.0..=1.0, "ΔSASA area scaling (0=shrinkwrap, 1=SASA)", "";
        /// Smallest padding disc around an atom (Å).
        #[desc = "Minimum radius to draw around each atom to indicate its territory."]
        min_padding_radius_a: f32 = 0.1, 0.0..=3.0, "Min atom padding radius", "Å";
        /// Largest padding disc around an atom (Å).
        #[desc = "Maximum radius to draw around each atom to indicate its territory."]
        max_padding_radius_a: f32 = 10.0, 0.0..=10.0, "Max atom padding radius", "Å";
        /// Smooth-minimum blend radius joining atom discs (Å).
        #[desc = "Smooth-minimum blend radius for atom discs (0 = sharp corners, 1 = blobby contours)"]
        smin_blend_a: f32 = 0.5, 0.0..=3.0, "Smoothing radius", "Å";
        /// Radius of capsules bridging bonded atoms (Å).
        #[desc = "Adds bridges of this width to keep multi-atom surface patches contiguous."]
        bridge_capsule_radius_a: f32 = 0.1, 0.0..=1.0, "Territory bridge width", "Å";
        /// Inter-territory Voronoi gap (Å).
        #[desc = "Distance to enforce between neighbouring territories."]
        voronoi_gap_a: f32 = 0.1, 0.0..=1.0, "Inter-territory gap", "Å";
        /// Spacing of interior Steiner vertices inside each territory mesh (Å; 0 = boundary-only ear clipping).
        interior_mesh_step_a: f32 = 1.5, 0.0..=5.0, "Interior mesh spacing", "Å";
        /// Gaussian width for draping contours onto 3D atoms (Å).
        relief_drape_sigma_a: f32 = 1.85, 0.1..=5.0, "3D relief drape Gaussian width", "Å";
    }
}

/// Fixed Chaikin corner-cutting passes on each territory outline.
const CHAIKIN_PASSES: usize = 1;

/// Padding (Å) added around each residue's Marching Squares bounding box beyond `r + smin_blend_a`.
const MS_BBOX_PAD_A: f32 = 0.45;
/// Minimum Marching Squares cell size (Å) when resolving thin bridges.
const MS_MIN_STEP_A: f32 = 0.12;
/// Maximum Marching Squares cell size (Å) for smooth territory contours.
const MS_MAX_STEP_A: f32 = 0.25;
/// Target Marching Squares cell size as a fraction of `bridge_capsule_radius_a`.
const MS_BRIDGE_STEP_FRACTION: f32 = 0.75;
/// Minimum and maximum Marching Squares grid resolution (cells per side).
const MS_MIN_RES: usize = 32;
const MS_MAX_RES: usize = 96;
/// Hard-core radius (Å) around every atom center that no neighboring territory may engulf.
const ATOM_CORE_RADIUS_A: f32 = 0.35;

/// An atom's 2D territory disc radius from its buried surface area and `sasa_area_scale`.
/// sasa_area_scale of 0 = shrinkwrap, 1 = draw true ΔSASA.
#[inline]
pub fn atom_padding_radius_a(buried_sasa_a2: f32, p: &ContourParams) -> f32 {
    let r_sasa = (buried_sasa_a2.max(0.0) / std::f32::consts::PI).sqrt();
    let r_scaled = r_sasa * p.sasa_area_scale.clamp(0.0, 1.0);
    r_scaled.clamp(p.min_padding_radius_a, p.max_padding_radius_a)
}

/// Polynomial C^1 smooth minimum of two signed distances `a` and `b` with blend radius `k`.
#[inline]
fn smin_poly(a: f32, b: f32, k: f32) -> f32 {
    if k <= 1e-5 {
        return a.min(b);
    }
    let h = (k - (a - b).abs()).max(0.0) / k;
    a.min(b) - h * h * k * 0.25
}

/// Prepares geometry for 2D and 3D contours on the interface map. Contours are concave, smooth,
/// and non-overlapping. Computes 2D contours (`contour_uv`), 3D surface-draped relief contours
/// (`contour_3d`), and pole-of-inaccessibility label centers (`label_center_uv`,
/// `label_center_3d`) for all residue territories in an `InterfaceMap`.
pub fn compute_territory_contours(
    territories: &mut [ResidueTerritory],
    nodes: &[AtomNode],
    plane: &ProjectionPlane,
    mesh: Option<(&SurfaceMesh, &[[f32; 2]])>,
    params: &ContourParams,
) {
    let n_terr = territories.len();
    if n_terr == 0 || nodes.is_empty() {
        return;
    }

    let origin = Vec3::from(plane.origin);
    let axis_u = Vec3::from(plane.axis_u);
    let axis_v = Vec3::from(plane.axis_v);
    let plane_normal = Vec3::from(plane.normal);

    // Assign all nodes to their respective residue territories. Each side of the interface
    // independently computes its own contours.
    let terr_sides: Vec<_> = territories.iter().map(|t| t.side).collect();
    // Map of territory_idx -> Vec<(uv, padding_radius, 3D delta from flat plane)>
    let terr_atoms: Vec<Vec<(Vec2, f32, Vec3)>> = (0..n_terr)
        .map(|t_idx| {
            territories[t_idx]
                .member_atoms
                .iter()
                .map(|&a_idx| {
                    let n = &nodes[a_idx.0 as usize];
                    let uv = Vec2::from(n.pos_uv);
                    let flat_3d = origin + uv.x * axis_u + uv.y * axis_v;
                    let delta_3d = Vec3::from(n.pos_3d) - flat_3d;
                    (uv, atom_padding_radius_a(n.buried_sasa_a2, params), delta_3d)
                })
                .collect()
        })
        .collect();

    // Index every atom in a SpatialGrid scaled by the largest possible atom padding radius so
    // each territory finds same-side neighbors in O(1).
    let max_r = terr_atoms
        .iter()
        .flat_map(|atoms| atoms.iter().map(|&(_, r, _)| r))
        .fold(params.min_padding_radius_a, f32::max);
    let neighbor_reach = (2.0 * max_r + params.smin_blend_a + params.voronoi_gap_a + 1.0).max(4.0);
    let mut atom_grid = SpatialGrid::new(neighbor_reach);
    for (t_idx, atoms) in terr_atoms.iter().enumerate() {
        for &(p, _, _) in atoms {
            atom_grid.insert(t_idx as u32, [p.x, p.y, 0.0]);
        }
    }
    let mut seen_neighbor = vec![usize::MAX; n_terr];

    for t_idx in 0..n_terr {
        let side = terr_sides[t_idx];
        let my_atoms = &terr_atoms[t_idx];
        if my_atoms.is_empty() {
            continue;
        }

        let centroid =
            my_atoms.iter().map(|&(p, _, _)| p).sum::<Vec2>() / (my_atoms.len() as f32);

        // Query SpatialGrid around each atom of this territory to collect nearby same-side
        // residues (grouped per residue so `smin_poly` is evaluated identically on both sides).
        let mut other_residues: Vec<&[(Vec2, f32, Vec3)]> = Vec::new();
        let mut other_atoms_flat: Vec<(Vec2, f32)> = Vec::new();
        for &(p, r, _) in my_atoms {
            let query_r = r + max_r + params.smin_blend_a + params.voronoi_gap_a + 1.0;
            atom_grid.query_radius([p.x, p.y, 0.0], query_r, |id, _, _| {
                let o_idx = id as usize;
                if o_idx != t_idx && terr_sides[o_idx] == side && seen_neighbor[o_idx] != t_idx {
                    seen_neighbor[o_idx] = t_idx;
                    other_residues.push(&terr_atoms[o_idx]);
                    for &(op, orad, _) in &terr_atoms[o_idx] {
                        other_atoms_flat.push((op, orad));
                    }
                }
            });
        }

        // Compute a padded 2D bounding box and adaptive grid resolution for Marching Squares.
        // Cell size scales down with bridge width so thin bridges span multiple grid cells cleanly.
        let mut min_bb = Vec2::splat(f32::INFINITY);
        let mut max_bb = Vec2::splat(f32::NEG_INFINITY);
        for &(p, r, _) in my_atoms {
            let reach = r + params.smin_blend_a + MS_BBOX_PAD_A;
            min_bb = min_bb.min(p - Vec2::splat(reach));
            max_bb = max_bb.max(p + Vec2::splat(reach));
        }
        let target_step = if params.bridge_capsule_radius_a > 1e-4 {
            (params.bridge_capsule_radius_a * MS_BRIDGE_STEP_FRACTION).clamp(MS_MIN_STEP_A, MS_MAX_STEP_A)
        } else {
            MS_MAX_STEP_A
        };
        let span = (max_bb - min_bb).max_element().max(1.0);
        let res = ((span / target_step).ceil() as usize + 1).clamp(MS_MIN_RES, MS_MAX_RES);

        let step = (max_bb - min_bb) / ((res - 1) as f32);
        let mut sdf = vec![0.0_f32; res * res];

        // Evaluate the Marching Squares scalar field (atom smooth-unions + Voronoi clipping) on the 2D grid.
        for iy in 0..res {
            for ix in 0..res {
                let p = Vec2::new(
                    min_bb.x + (ix as f32) * step.x,
                    min_bb.y + (iy as f32) * step.y,
                );
                sdf[iy * res + ix] = evaluate_clipped_atoms_sdf(p, my_atoms, &other_residues, params);
            }
        }

        // Flood-fill the Marching Squares interior (`sdf < 0`) to check contiguity, then route
        // bridges only between disconnected atom islands and merge them into the SDF grid.
        let bridges = if params.bridge_capsule_radius_a > 1e-4 {
            route_bridges_for_disconnected(my_atoms, &other_atoms_flat, &sdf, res, min_bb, step, params)
        } else {
            Vec::new()
        };
        if !bridges.is_empty() {
            for iy in 0..res {
                for ix in 0..res {
                    let p = Vec2::new(
                        min_bb.x + (ix as f32) * step.x,
                        min_bb.y + (iy as f32) * step.y,
                    );
                    sdf[iy * res + ix] = union_bridges_sdf(sdf[iy * res + ix], p, &bridges, params);
                }
            }
        }

        // Track the deepest negative Marching Squares grid point as the Pole of Inaccessibility for labels.
        let mut best_poi_uv = centroid;
        let mut min_sdf_val = f32::INFINITY;
        for iy in 0..res {
            for ix in 0..res {
                let val = sdf[iy * res + ix];
                if val < min_sdf_val {
                    min_sdf_val = val;
                    best_poi_uv = Vec2::new(
                        min_bb.x + (ix as f32) * step.x,
                        min_bb.y + (iy as f32) * step.y,
                    );
                }
            }
        }

        // Extract the closed counter-clockwise zero-contour polygon via Marching Squares.
        let raw_loop = extract_marching_squares_loop(&sdf, res, min_bb, step);

        // Apply a corner-cutting pass to smooth out contours.
        let mut boundary = raw_loop;
        for _ in 0..CHAIKIN_PASSES {
            boundary = chaikin_smooth(&boundary);
        }

        // Build interior Steiner mesh vertices (boundary 0..B + interior grid points strictly inside).
        let mut mesh_uv = boundary.clone();
        if params.interior_mesh_step_a > 0.05 && boundary.len() >= 3 {
            let h = params.interior_mesh_step_a;
            let margin = -0.25 * h;
            let mut y = min_bb.y + 0.5 * h;
            while y < max_bb.y {
                let mut x = min_bb.x + 0.5 * h;
                while x < max_bb.x {
                    let pt = Vec2::new(x, y);
                    let base_val = evaluate_clipped_atoms_sdf(pt, my_atoms, &other_residues, params);
                    let full_val = union_bridges_sdf(base_val, pt, &bridges, params);
                    if full_val < margin && point_in_polygon(pt, &boundary) {
                        mesh_uv.push(pt);
                    }
                    x += h;
                }
                y += h;
            }
        }

        let triangles = if mesh_uv.len() > boundary.len() {
            let delaunay = triangulate_delaunay_interior(&boundary, &mesh_uv);
            if delaunay.is_empty() {
                mesh_uv.truncate(boundary.len());
                triangulate_polygon(&boundary)
            } else {
                delaunay
            }
        } else {
            triangulate_polygon(&boundary)
        };

        // Drape both to atomic centers (blend = 0.0) and onto the curved uv_mesh sheet (blend = 1.0).
        let drape_atoms = |uv: Vec2| -> [f32; 3] {
            drape_uv_to_3d(uv, my_atoms, origin, axis_u, axis_v, params).to_array()
        };
        let drape_sheet = |uv: Vec2| -> [f32; 3] {
            if let Some((sheet_mesh, sheet_uv)) = mesh {
                drape_uv_onto_sheet(uv, sheet_mesh, sheet_uv, side, plane_normal).to_array()
            } else {
                drape_atoms(uv)
            }
        };

        let n_boundary = boundary.len();
        let mesh_3d_atoms: Vec<[f32; 3]> = mesh_uv.iter().map(|&uv| drape_atoms(uv)).collect();
        let mesh_3d_sheet: Vec<[f32; 3]> = mesh_uv.iter().map(|&uv| drape_sheet(uv)).collect();

        territories[t_idx].contour_triangles = triangles;
        territories[t_idx].contour_uv = boundary.into_iter().map(|v| v.to_array()).collect();
        territories[t_idx].contour_3d = mesh_3d_atoms[..n_boundary].to_vec();
        territories[t_idx].contour_3d_sheet = mesh_3d_sheet[..n_boundary].to_vec();
        territories[t_idx].contour_mesh_uv = mesh_uv.into_iter().map(|v| v.to_array()).collect();
        territories[t_idx].contour_mesh_3d_atoms = mesh_3d_atoms;
        territories[t_idx].contour_mesh_3d_sheet = mesh_3d_sheet;
        territories[t_idx].label_center_uv = best_poi_uv.to_array();
        territories[t_idx].label_center_3d = drape_atoms(best_poi_uv);
        territories[t_idx].label_center_3d_sheet = drape_sheet(best_poi_uv);
        territories[t_idx].local_uv_anchor = centroid.to_array();
    }
}

/// Smooth `smin_poly` union of a single residue's atom discs at `p`.
#[inline]
fn residue_smooth_sdf(p: Vec2, atoms: &[(Vec2, f32, Vec3)], blend_a: f32) -> f32 {
    let mut d = f32::INFINITY;
    for &(c, r, _) in atoms {
        let sd = p.distance(c) - r;
        d = if d.is_infinite() { sd } else { smin_poly(d, sd, blend_a) };
    }
    d
}

/// Evaluates the Voronoi-clipped smooth union of `my_atoms` against `other_residues` (no bridges).
/// Normalizes `(S_my - S_other)` by its local gradient magnitude so `voronoi_gap_a` is an exact
/// perpendicular distance in Å without grazing-angle peeling, and protects each atom's hard core.
fn evaluate_clipped_atoms_sdf(
    p: Vec2,
    my_atoms: &[(Vec2, f32, Vec3)],
    other_residues: &[&[(Vec2, f32, Vec3)]],
    params: &ContourParams,
) -> f32 {
    let s_my = residue_smooth_sdf(p, my_atoms, params.smin_blend_a);
    if s_my > 0.5 || other_residues.is_empty() {
        return s_my;
    }

    let nearest_other_smooth = |pt: Vec2| -> f32 {
        let mut best = f32::INFINITY;
        for &other_atoms in other_residues {
            let so = residue_smooth_sdf(pt, other_atoms, params.smin_blend_a);
            if so < best {
                best = so;
            }
        }
        best
    };

    let s_other = nearest_other_smooth(p);
    let diff = s_my - s_other;

    // Gradient-normalize `diff` via central differences so the gap is perpendicular in Å.
    const EPS: f32 = 0.05;
    let fx = (residue_smooth_sdf(p + Vec2::X * EPS, my_atoms, params.smin_blend_a)
        - nearest_other_smooth(p + Vec2::X * EPS))
        - (residue_smooth_sdf(p - Vec2::X * EPS, my_atoms, params.smin_blend_a)
            - nearest_other_smooth(p - Vec2::X * EPS));
    let fy = (residue_smooth_sdf(p + Vec2::Y * EPS, my_atoms, params.smin_blend_a)
        - nearest_other_smooth(p + Vec2::Y * EPS))
        - (residue_smooth_sdf(p - Vec2::Y * EPS, my_atoms, params.smin_blend_a)
            - nearest_other_smooth(p - Vec2::Y * EPS));
    let grad_norm = (Vec2::new(fx, fy) / (2.0 * EPS)).length().max(0.35);

    let voronoi_clip = diff / grad_norm + 0.5 * params.voronoi_gap_a;
    let clipped = s_my.max(voronoi_clip);

    // Hard-core guard: never allow a large-ΔSASA neighbor to engulf an atom's own center core.
    let mut core_my = f32::INFINITY;
    for &(c, r, _) in my_atoms {
        core_my = core_my.min(p.distance(c) - r.min(ATOM_CORE_RADIUS_A));
    }
    if core_my < 0.0 {
        let mut core_other = f32::INFINITY;
        for &other_atoms in other_residues {
            for &(oc, orad, _) in other_atoms {
                core_other = core_other.min(p.distance(oc) - orad.min(ATOM_CORE_RADIUS_A));
            }
        }
        if core_my < core_other - 0.5 * params.voronoi_gap_a {
            return clipped.min(core_my);
        }
    }

    clipped
}

/// Signed distance to a finite oriented rectangle from `a` to `b` with half-width `hw`
/// (flush at endpoints `a` and `b` so bridges do not bulge small atoms' circles).
fn sd_box_segment(p: Vec2, a: Vec2, b: Vec2, hw: f32) -> f32 {
    let ab = b - a;
    let len = ab.length();
    if len < 1e-5 {
        return p.distance(a) - hw;
    }
    let dir = ab / len;
    let perp = Vec2::new(-dir.y, dir.x);
    let mid = 0.5 * (a + b);
    let rel = p - mid;
    let dx = rel.dot(dir).abs() - 0.5 * len;
    let dy = rel.dot(perp).abs() - hw;
    let outside = Vec2::new(dx.max(0.0), dy.max(0.0)).length();
    let inside = dx.max(dy).min(0.0);
    outside + inside
}

/// Unions rectangular bridge segments onto an already-clipped atom SDF without Voronoi clipping.
/// Skipped when `bridge_capsule_radius_a <= 1e-4` and uses a bounded junction blend so
/// `smin_blend_a` cannot bulge bridges into neighboring territories.
fn union_bridges_sdf(mut d: f32, p: Vec2, bridges: &[(Vec2, Vec2)], params: &ContourParams) -> f32 {
    let hw = params.bridge_capsule_radius_a;
    if hw <= 1e-4 {
        return d;
    }
    let k = hw.min(0.25);
    for &(a, b) in bridges {
        d = smin_poly(d, sd_box_segment(p, a, b, hw), k);
    }
    d
}

/// Checks atom contiguity via 2D SDF grid flood-fill and routes detour (or straight fallback)
/// bridge segments only between disconnected atom islands.
fn route_bridges_for_disconnected(
    my_atoms: &[(Vec2, f32, Vec3)],
    other_atoms: &[(Vec2, f32)],
    sdf: &[f32],
    res: usize,
    min_bb: Vec2,
    step: Vec2,
    params: &ContourParams,
) -> Vec<(Vec2, Vec2)> {
    let n = my_atoms.len();
    if n <= 1 {
        return Vec::new();
    }

    // 1. Flood-fill interior grid cells (`sdf < 0`) into connected components.
    let mut comp = vec![u32::MAX; res * res];
    let mut next_comp = 0u32;
    let mut queue = VecDeque::new();
    for start in 0..(res * res) {
        if sdf[start] >= 0.0 || comp[start] != u32::MAX {
            continue;
        }
        comp[start] = next_comp;
        queue.push_back(start);
        while let Some(idx) = queue.pop_front() {
            let ix = idx % res;
            let iy = idx / res;
            for (dx, dy) in [(-1isize, 0isize), (1, 0), (0, -1), (0, 1)] {
                let nx = ix as isize + dx;
                let ny = iy as isize + dy;
                if nx >= 0 && nx < res as isize && ny >= 0 && ny < res as isize {
                    let nidx = (ny as usize) * res + (nx as usize);
                    if sdf[nidx] < 0.0 && comp[nidx] == u32::MAX {
                        comp[nidx] = next_comp;
                        queue.push_back(nidx);
                    }
                }
            }
        }
        next_comp += 1;
    }

    // 2. Assign each atom to its grid component (searching 3x3 neighborhood if on boundary).
    let mut atom_comp = vec![0usize; n];
    for (i, &(pos, _, _)) in my_atoms.iter().enumerate() {
        let gx = ((pos.x - min_bb.x) / step.x.max(1e-4)).round().clamp(0.0, (res - 1) as f32) as usize;
        let gy = ((pos.y - min_bb.y) / step.y.max(1e-4)).round().clamp(0.0, (res - 1) as f32) as usize;
        let mut found = comp[gy * res + gx];
        if found == u32::MAX {
            'search: for dy in -1isize..=1 {
                for dx in -1isize..=1 {
                    let nx = (gx as isize + dx).clamp(0, (res - 1) as isize) as usize;
                    let ny = (gy as isize + dy).clamp(0, (res - 1) as isize) as usize;
                    if comp[ny * res + nx] != u32::MAX {
                        found = comp[ny * res + nx];
                        break 'search;
                    }
                }
            }
        }
        atom_comp[i] = if found == u32::MAX { next_comp as usize + i } else { found as usize };
    }

    // 3. Connect disconnected components via Prim's MST over component IDs.
    let mut merged = vec![false; n];
    let first_c = atom_comp[0];
    for i in 0..n {
        if atom_comp[i] == first_c {
            merged[i] = true;
        }
    }

    let mut bridges = Vec::new();
    while let Some((best_i, best_j)) = (0..n)
        .filter(|&i| merged[i])
        .flat_map(|i| (0..n).filter(|&j| !merged[j]).map(move |j| (i, j)))
        .min_by(|&(i1, j1), &(i2, j2)| {
            let d1 = my_atoms[i1].0.distance_squared(my_atoms[j1].0);
            let d2 = my_atoms[i2].0.distance_squared(my_atoms[j2].0);
            d1.total_cmp(&d2)
        })
    {
        let c_new = atom_comp[best_j];
        for k in 0..n {
            if atom_comp[k] == c_new {
                merged[k] = true;
            }
        }
        let a = my_atoms[best_i].0;
        let b = my_atoms[best_j].0;
        if let Some(poly) = detour_path_2d(a, b, other_atoms, params) {
            for w in poly.windows(2) {
                bridges.push((w[0], w[1]));
            }
        } else {
            bridges.push((a, b));
        }
    }

    bridges
}

#[derive(Copy, Clone, PartialEq)]
struct GridNode {
    cost: f32,
    idx: usize,
}
impl Eq for GridNode {}
impl Ord for GridNode {
    fn cmp(&self, other: &Self) -> Ordering {
        other.cost.total_cmp(&self.cost)
    }
}
impl PartialOrd for GridNode {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Attempts to route a 2D Dijkstra path from `a` to `b` through empty space outside `other_atoms`
/// within a bounded detour budget; returns `None` if no detour exists so caller falls back to `(a, b)`.
fn detour_path_2d(a: Vec2, b: Vec2, other_atoms: &[(Vec2, f32)], params: &ContourParams) -> Option<Vec<Vec2>> {
    const CELL_A: f32 = 0.4;
    const MAX_DETOUR_FACTOR: f32 = 2.5;
    const MAX_DETOUR_ABS_A: f32 = 15.0;

    let straight = a.distance(b);
    if straight < CELL_A * 1.5 || other_atoms.is_empty() {
        return None;
    }
    let max_len = (straight * MAX_DETOUR_FACTOR).min(MAX_DETOUR_ABS_A);
    let pad = 4.0_f32;
    let min_p = a.min(b) - Vec2::splat(pad);
    let max_p = a.max(b) + Vec2::splat(pad);
    let nx = (((max_p.x - min_p.x) / CELL_A).ceil() as usize + 1).clamp(4, 64);
    let ny = (((max_p.y - min_p.y) / CELL_A).ceil() as usize + 1).clamp(4, 64);

    let to_cell = |p: Vec2| -> (usize, usize) {
        (
            ((p.x - min_p.x) / CELL_A).round().clamp(0.0, (nx - 1) as f32) as usize,
            ((p.y - min_p.y) / CELL_A).round().clamp(0.0, (ny - 1) as f32) as usize,
        )
    };
    let (sx, sy) = to_cell(a);
    let (gx, gy) = to_cell(b);
    let start_idx = sy * nx + sx;
    let goal_idx = gy * nx + gx;

    let clearance = params.bridge_capsule_radius_a + params.voronoi_gap_a;
    let mut passable = vec![true; nx * ny];
    for iy in 0..ny {
        for ix in 0..nx {
            let p = min_p + Vec2::new(ix as f32 * CELL_A, iy as f32 * CELL_A);
            if p.distance(a) < 0.8 || p.distance(b) < 0.8 {
                continue;
            }
            if other_atoms.iter().any(|&(op, orad)| p.distance(op) < orad + clearance) {
                passable[iy * nx + ix] = false;
            }
        }
    }

    let mut dist = vec![f32::INFINITY; nx * ny];
    let mut prev = vec![usize::MAX; nx * ny];
    let mut heap = BinaryHeap::new();
    dist[start_idx] = 0.0;
    heap.push(GridNode { cost: 0.0, idx: start_idx });

    while let Some(GridNode { cost, idx }) = heap.pop() {
        if idx == goal_idx {
            let mut path = Vec::new();
            let mut cur = goal_idx;
            while cur != usize::MAX {
                let ix = cur % nx;
                let iy = cur / nx;
                path.push(min_p + Vec2::new(ix as f32 * CELL_A, iy as f32 * CELL_A));
                cur = prev[cur];
            }
            path.reverse();
            if let Some(first) = path.first_mut() {
                *first = a;
            }
            if let Some(last) = path.last_mut() {
                *last = b;
            }
            // String-pull via line-of-sight so straight runs become single clean segments (no knobs).
            let mut pulled = vec![a];
            let mut anchor = 0usize;
            while anchor + 1 < path.len() {
                let mut furthest = anchor + 1;
                for cand in (anchor + 2)..path.len() {
                    let pa = path[anchor];
                    let pb = path[cand];
                    let dist = pa.distance(pb);
                    let steps = (dist / (CELL_A * 0.5)).ceil().max(1.0) as usize;
                    let clear = (1..steps).all(|s| {
                        let t = s as f32 / steps as f32;
                        let p = pa.lerp(pb, t);
                        if p.distance(a) < 0.8 || p.distance(b) < 0.8 {
                            return true;
                        }
                        !other_atoms.iter().any(|&(op, orad)| p.distance(op) < orad + clearance)
                    });
                    if clear {
                        furthest = cand;
                    }
                }
                pulled.push(path[furthest]);
                anchor = furthest;
            }
            return Some(pulled);
        }
        if cost > dist[idx] || cost > max_len {
            continue;
        }
        let ix = idx % nx;
        let iy = idx / nx;
        for (dx, dy, step_len) in [
            (-1isize, 0isize, CELL_A),
            (1, 0, CELL_A),
            (0, -1, CELL_A),
            (0, 1, CELL_A),
            (-1, -1, CELL_A * std::f32::consts::SQRT_2),
            (1, -1, CELL_A * std::f32::consts::SQRT_2),
            (-1, 1, CELL_A * std::f32::consts::SQRT_2),
            (1, 1, CELL_A * std::f32::consts::SQRT_2),
        ] {
            let nx_i = ix as isize + dx;
            let ny_i = iy as isize + dy;
            if nx_i >= 0 && nx_i < nx as isize && ny_i >= 0 && ny_i < ny as isize {
                let nidx = (ny_i as usize) * nx + (nx_i as usize);
                if !passable[nidx] {
                    continue;
                }
                let nd = cost + step_len;
                if nd <= max_len && nd < dist[nidx] {
                    dist[nidx] = nd;
                    prev[nidx] = idx;
                    heap.push(GridNode { cost: nd, idx: nidx });
                }
            }
        }
    }

    None
}

/// Computes barycentric coordinates `(w0, w1, w2)` of `p` with respect to 2D triangle `(a, b, c)`
/// and returns `(clamped_bary, dist_sq_to_triangle)`.
fn closest_barycentric_2d(p: Vec2, a: Vec2, b: Vec2, c: Vec2) -> ([f32; 3], f32) {
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(ap);
    let d2 = ac.dot(ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return ([1.0, 0.0, 0.0], p.distance_squared(a));
    }
    let bp = p - b;
    let d3 = ab.dot(bp);
    let d4 = ac.dot(bp);
    if d3 >= 0.0 && d4 <= d3 {
        return ([0.0, 1.0, 0.0], p.distance_squared(b));
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3).max(1e-8);
        let q = a + ab * v;
        return ([1.0 - v, v, 0.0], p.distance_squared(q));
    }
    let cp = p - c;
    let d5 = ab.dot(cp);
    let d6 = ac.dot(cp);
    if d6 >= 0.0 && d5 <= d6 {
        return ([0.0, 0.0, 1.0], p.distance_squared(c));
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6).max(1e-8);
        let q = a + ac * w;
        return ([1.0 - w, 0.0, w], p.distance_squared(q));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6)).max(1e-8);
        let q = b + (c - b) * w;
        return ([0.0, 1.0 - w, w], p.distance_squared(q));
    }
    let denom = 1.0 / (va + vb + vc).max(1e-8);
    let v = vb * denom;
    let w = vc * denom;
    ([1.0 - v - w, v, w], 0.0)
}

/// Drapes a 2D `(u, v)` contour vertex directly onto its containing (or nearest) 3D triangle of
/// `sheet_mesh` using barycentric coordinates, with a small `±0.08 Å` normal offset per side.
/// Because barycentric interpolation commutes with linear interpolation, the draped contour
/// stays synchronized with the deforming `uv_mesh` at every `flatten_t ∈ [0, 1]`.
fn drape_uv_onto_sheet(
    uv: Vec2,
    sheet_mesh: &SurfaceMesh,
    sheet_uv: &[[f32; 2]],
    _side: InterfaceSide,
    _plane_normal: Vec3,
) -> Vec3 {
    let n_verts = sheet_mesh.vertices.len().min(sheet_uv.len());
    let mut best_d2 = f32::INFINITY;
    let mut best_pos = Vec3::ZERO;

    for &[i0, i1, i2] in &sheet_mesh.triangles {
        let (u0, u1, u2) = (i0 as usize, i1 as usize, i2 as usize);
        if u0 >= n_verts || u1 >= n_verts || u2 >= n_verts {
            continue;
        }
        let a2 = Vec2::from(sheet_uv[u0]);
        let b2 = Vec2::from(sheet_uv[u1]);
        let c2 = Vec2::from(sheet_uv[u2]);
        let ([w0, w1, w2], d2) = closest_barycentric_2d(uv, a2, b2, c2);
        if d2 < best_d2 {
            best_d2 = d2;
            let v0 = Vec3::from(sheet_mesh.vertices[u0]);
            let v1 = Vec3::from(sheet_mesh.vertices[u1]);
            let v2 = Vec3::from(sheet_mesh.vertices[u2]);
            best_pos = w0 * v0 + w1 * v1 + w2 * v2;
            if d2 == 0.0 {
                break;
            }
        }
    }

    best_pos
}

/// Drapes a 2D projection-plane point `uv` onto the residue's 3D atomic relief at `flatten_t = 0.0`
/// using Gaussian-kernel interpolation of each atom's 3D displacement vector.
fn drape_uv_to_3d(
    uv: Vec2,
    my_atoms: &[(Vec2, f32, Vec3)],
    origin: Vec3,
    axis_u: Vec3,
    axis_v: Vec3,
    p: &ContourParams,
) -> Vec3 {
    let base_flat = origin + uv.x * axis_u + uv.y * axis_v;
    let inv_two_sigma_sq = 1.0 / (2.0 * p.relief_drape_sigma_a * p.relief_drape_sigma_a);

    let mut w_sum = 0.0_f32;
    let mut delta_sum = Vec3::ZERO;
    for &(atom_uv, _, delta_3d) in my_atoms {
        let d2 = uv.distance_squared(atom_uv);
        let w = (-d2 * inv_two_sigma_sq).exp().max(1e-5);
        w_sum += w;
        delta_sum += w * delta_3d;
    }

    if w_sum > 0.0 {
        base_flat + (delta_sum / w_sum)
    } else {
        base_flat
    }
}

/// Extracts the primary closed counter-clockwise zero-contour polygon from a `res x res`
/// scalar field using Marching Squares with linear edge interpolation.
fn extract_marching_squares_loop(sdf: &[f32], res: usize, min_bb: Vec2, step: Vec2) -> Vec<Vec2> {
    // Directed segments (from_edge_id, to_edge_id, to_pos)
    // Edge ID encoding (`vert` = res * res keeps the two ranges disjoint):
    //   Horizontal edge (ix, iy) -> (ix+1, iy):   id = iy * res + ix
    //   Vertical edge   (ix, iy) -> (ix, iy+1):   id = vert + iy * res + ix
    let vert = res * res;
    let mut directed_edges: Vec<(usize, usize, Vec2, Vec2)> = Vec::new();

    let interp = |p0: Vec2, p1: Vec2, v0: f32, v1: f32| -> Vec2 {
        let denom = v0 - v1;
        let t = if denom.abs() > 1e-6 {
            (v0 / denom).clamp(0.0, 1.0)
        } else {
            0.5
        };
        p0.lerp(p1, t)
    };

    for iy in 0..(res - 1) {
        for ix in 0..(res - 1) {
            let v00 = sdf[iy * res + ix];
            let v10 = sdf[iy * res + (ix + 1)];
            let v11 = sdf[(iy + 1) * res + (ix + 1)];
            let v01 = sdf[(iy + 1) * res + ix];

            // Bitmask: bit 1 = inside (sdf < 0.0)
            let mut mask = 0u8;
            if v00 < 0.0 {
                mask |= 1;
            }
            if v10 < 0.0 {
                mask |= 2;
            }
            if v11 < 0.0 {
                mask |= 4;
            }
            if v01 < 0.0 {
                mask |= 8;
            }
            if mask == 0 || mask == 15 {
                continue;
            }

            let p00 = Vec2::new(min_bb.x + (ix as f32) * step.x, min_bb.y + (iy as f32) * step.y);
            let p10 = Vec2::new(p00.x + step.x, p00.y);
            let p11 = Vec2::new(p00.x + step.x, p00.y + step.y);
            let p01 = Vec2::new(p00.x, p00.y + step.y);

            // 4 cell edges: Bottom (B), Right (R), Top (T), Left (L)
            let id_b = iy * res + ix;
            let id_r = vert + iy * res + (ix + 1);
            let id_t = (iy + 1) * res + ix;
            let id_l = vert + iy * res + ix;

            let pt_b = interp(p00, p10, v00, v10);
            let pt_r = interp(p10, p11, v10, v11);
            let pt_t = interp(p01, p11, v01, v11);
            let pt_l = interp(p00, p01, v00, v01);

            // Emit directed segments keeping inside (sdf < 0) on the left (counter-clockwise loop)
            match mask {
                1 => directed_edges.push((id_l, id_b, pt_l, pt_b)),
                2 => directed_edges.push((id_b, id_r, pt_b, pt_r)),
                3 => directed_edges.push((id_l, id_r, pt_l, pt_r)),
                4 => directed_edges.push((id_r, id_t, pt_r, pt_t)),
                5 => {
                    // Saddle case: connect keeping interior connected
                    directed_edges.push((id_l, id_t, pt_l, pt_t));
                    directed_edges.push((id_r, id_b, pt_r, pt_b));
                }
                6 => directed_edges.push((id_b, id_t, pt_b, pt_t)),
                7 => directed_edges.push((id_l, id_t, pt_l, pt_t)),
                8 => directed_edges.push((id_t, id_l, pt_t, pt_l)),
                9 => directed_edges.push((id_t, id_b, pt_t, pt_b)),
                10 => {
                    directed_edges.push((id_b, id_l, pt_b, pt_l));
                    directed_edges.push((id_t, id_r, pt_t, pt_r));
                }
                11 => directed_edges.push((id_t, id_r, pt_t, pt_r)),
                12 => directed_edges.push((id_r, id_l, pt_r, pt_l)),
                13 => directed_edges.push((id_r, id_b, pt_r, pt_b)),
                14 => directed_edges.push((id_b, id_l, pt_b, pt_l)),
                _ => {}
            }
        }
    }

    if directed_edges.is_empty() {
        return Vec::new();
    }

    // Stitch directed edges into closed loops and return the longest loop
    let mut used = vec![false; directed_edges.len()];
    let mut best_loop: Vec<Vec2> = Vec::new();

    for start_idx in 0..directed_edges.len() {
        if used[start_idx] {
            continue;
        }
        used[start_idx] = true;
        let mut poly = vec![directed_edges[start_idx].2, directed_edges[start_idx].3];
        let start_node = directed_edges[start_idx].0;
        let mut cur_node = directed_edges[start_idx].1;

        while cur_node != start_node {
            let mut found_next = None;
            for (idx, &(u, v, _, pt_v)) in directed_edges.iter().enumerate() {
                if !used[idx] && u == cur_node {
                    used[idx] = true;
                    if v != start_node {
                        poly.push(pt_v);
                    }
                    found_next = Some(v);
                    break;
                }
            }
            match found_next {
                Some(next_node) => cur_node = next_node,
                None => break,
            }
        }

        if poly.len() > best_loop.len() {
            best_loop = poly;
        }
    }

    best_loop
}

/// Applies Chaikin's corner-cutting algorithm to smooth a closed polygon `poly`.
fn chaikin_smooth(poly: &[Vec2]) -> Vec<Vec2> {
    let n = poly.len();
    if n < 3 {
        return poly.to_vec();
    }
    let mut out = Vec::with_capacity(n * 2);
    for i in 0..n {
        let p0 = poly[i];
        let p1 = poly[(i + 1) % n];
        out.push(0.75 * p0 + 0.25 * p1);
        out.push(0.25 * p0 + 0.75 * p1);
    }
    out
}

/// Ear-clipping triangulation of a simple (non-self-intersecting) polygon, convex or concave.
fn triangulate_polygon(points: &[Vec2]) -> Vec<[u32; 3]> {
    let n = points.len();
    if n < 3 {
        return Vec::new();
    }

    // Area's sign gives the polygon's winding; ear-clipping needs it to tell convex corners from reflex ones.
    let signed_area_x2: f32 =
        (0..n).map(|i| { let (a, b) = (points[i], points[(i + 1) % n]); a.x * b.y - b.x * a.y }).sum();
    let ccw = signed_area_x2 > 0.0;
    let cross = |o: Vec2, a: Vec2, b: Vec2| (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
    let is_convex_corner = |prev: Vec2, cur: Vec2, next: Vec2| {
        let c = cross(prev, cur, next);
        if ccw { c > 0.0 } else { c < 0.0 }
    };
    let point_in_triangle = |p: Vec2, a: Vec2, b: Vec2, c: Vec2| {
        let (d1, d2, d3) = (cross(a, b, p), cross(b, c, p), cross(c, a, p));
        let (has_neg, has_pos) = (d1 < 0.0 || d2 < 0.0 || d3 < 0.0, d1 > 0.0 || d2 > 0.0 || d3 > 0.0);
        !(has_neg && has_pos)
    };

    let mut indices: Vec<u32> = (0..n as u32).collect();
    let mut triangles = Vec::with_capacity(n.saturating_sub(2));
    // Each successful clip removes one vertex; bail rather than loop forever on degenerate input.
    let mut remaining_attempts = n * n;
    while indices.len() > 3 && remaining_attempts > 0 {
        remaining_attempts -= 1;
        let m = indices.len();
        let mut clipped = false;
        for i in 0..m {
            let (ip, ic, inx) = (indices[(i + m - 1) % m], indices[i], indices[(i + 1) % m]);
            let (a, b, c) = (points[ip as usize], points[ic as usize], points[inx as usize]);
            if !is_convex_corner(a, b, c) {
                continue;
            }
            let is_ear = !indices
                .iter()
                .any(|&k| k != ip && k != ic && k != inx && point_in_triangle(points[k as usize], a, b, c));
            if is_ear {
                triangles.push([ip, ic, inx]);
                indices.remove(i);
                clipped = true;
                break;
            }
        }
        if !clipped {
            break;
        }
    }
    if indices.len() == 3 {
        triangles.push([indices[0], indices[1], indices[2]]);
    }
    triangles
}

/// Ray-casting point-in-polygon test in 2D.
fn point_in_polygon(p: Vec2, poly: &[Vec2]) -> bool {
    let n = poly.len();
    if n < 3 {
        return false;
    }
    let mut inside = false;
    let mut j = n - 1;
    for i in 0..n {
        let pi = poly[i];
        let pj = poly[j];
        if ((pi.y > p.y) != (pj.y > p.y))
            && (p.x < (pj.x - pi.x) * (p.y - pi.y) / (pj.y - pi.y) + pi.x)
        {
            inside = !inside;
        }
        j = i;
    }
    inside
}

/// Returns true if `p` lies strictly inside the circumcircle of CCW triangle `(a, b, c)`.
fn in_circumcircle(p: Vec2, a: Vec2, b: Vec2, c: Vec2) -> bool {
    let (ax, ay) = ((a.x - p.x) as f64, (a.y - p.y) as f64);
    let (bx, by) = ((b.x - p.x) as f64, (b.y - p.y) as f64);
    let (cx, cy) = ((c.x - p.x) as f64, (c.y - p.y) as f64);
    let orient = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
    let det = (ax * ax + ay * ay) * (bx * cy - cx * by)
        - (bx * bx + by * by) * (ax * cy - cx * ay)
        + (cx * cx + cy * cy) * (ax * by - bx * ay);
    if orient >= 0.0 { det > 1e-10 } else { det < -1e-10 }
}

/// Bowyer–Watson 2D Delaunay triangulation of `points` (boundary `0..boundary.len()` + interior
/// Steiner vertices), filtered to triangles whose centroid lies inside `boundary`.
fn triangulate_delaunay_interior(boundary: &[Vec2], points: &[Vec2]) -> Vec<[u32; 3]> {
    let n = points.len();
    if n < 3 || boundary.len() < 3 {
        return Vec::new();
    }

    let mut min_p = Vec2::splat(f32::INFINITY);
    let mut max_p = Vec2::splat(f32::NEG_INFINITY);
    for &p in points {
        min_p = min_p.min(p);
        max_p = max_p.max(p);
    }
    let span = (max_p.x - min_p.x).max(max_p.y - min_p.y).max(1.0);
    let mid = 0.5 * (min_p + max_p);

    // Super-triangle containing all points.
    let mut pts = Vec::with_capacity(n + 3);
    pts.extend_from_slice(points);
    let s0 = n;
    let s1 = n + 1;
    let s2 = n + 2;
    pts.push(Vec2::new(mid.x - 20.0 * span, mid.y - span));
    pts.push(Vec2::new(mid.x, mid.y + 20.0 * span));
    pts.push(Vec2::new(mid.x + 20.0 * span, mid.y - span));

    let mut tris: Vec<[usize; 3]> = vec![[s0, s1, s2]];

    for p_idx in 0..n {
        let p = pts[p_idx];
        let mut bad = Vec::new();
        for (ti, &[a, b, c]) in tris.iter().enumerate() {
            if in_circumcircle(p, pts[a], pts[b], pts[c]) {
                bad.push(ti);
            }
        }
        if bad.is_empty() {
            continue;
        }

        // Collect boundary edges of the polygonal hole (edges belonging to only 1 bad triangle).
        let mut edges: Vec<(usize, usize)> = Vec::with_capacity(bad.len() * 3);
        for &ti in &bad {
            let [a, b, c] = tris[ti];
            edges.push((a, b));
            edges.push((b, c));
            edges.push((c, a));
        }

        let mut poly_edges = Vec::new();
        for (ei, &(u, v)) in edges.iter().enumerate() {
            let shared = edges
                .iter()
                .enumerate()
                .any(|(ej, &(a, b))| ej != ei && ((a == u && b == v) || (a == v && b == u)));
            if !shared {
                poly_edges.push((u, v));
            }
        }

        // Remove bad triangles (in reverse index order).
        for &ti in bad.iter().rev() {
            tris.swap_remove(ti);
        }

        for (u, v) in poly_edges {
            tris.push([u, v, p_idx]);
        }
    }

    // Drop super-triangle vertices and keep only triangles strictly inside the concave boundary.
    let mut out = Vec::with_capacity(tris.len());
    for [a, b, c] in tris {
        if a >= n || b >= n || c >= n {
            continue;
        }
        let centroid = (pts[a] + pts[b] + pts[c]) / 3.0;
        if point_in_polygon(centroid, boundary) {
            // Ensure CCW winding.
            let cross = (pts[b] - pts[a]).perp_dot(pts[c] - pts[a]);
            if cross >= 0.0 {
                out.push([a as u32, b as u32, c as u32]);
            } else {
                out.push([a as u32, c as u32, b as u32]);
            }
        }
    }
    out
}
