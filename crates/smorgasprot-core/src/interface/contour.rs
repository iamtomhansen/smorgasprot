//! Residue territory 2D/3D contour generation.
//! 
//! ## Summary
//! This is a visualization layer tool. It draws borders around the 2D projections of residues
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
//! Each side's atoms partition the map as a power diagram (`geometry::fit_power_radii`) whose radii
//! are fitted so every atom's region has its target area, so no atom can swallow a neighbor. A
//! residue's territory is the smooth union of its atoms' regions and may be several separate
//! pieces; its area is measured before optional display-only connectors join them
//! ([`route_bridges_for_disconnected`]).
//! 
//! ## TODO
//! - This style of contour could be called "blobby Voronoi" or similar, but others could be made
//!   available.
//! - Presets could be added for e.g. "shrinkwrap" and "True ΔSASA" contour styles, which would be
//!   useful for publication figures.
//! - Support SVG export of contours for vector graphics and publication figures.

use super::definition::InterfaceSide;
use super::model::{AtomNode, ContourLoop, ProjectionPlane, ResidueTerritory};
use crate::isosurface::SurfaceMesh;
use std::f32::consts::PI;

use crate::geometry::{
    Grid2, Smoothing, SpatialGrid2D, clip_half_plane, fit_power_radii, signed_area, simplify_closed,
    split_encroached_edges, surface_net_2d,
};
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
        /// Join a territory's separate pieces with display-only connectors.
        #[desc = "Draws connectors between a territory's separate pieces. Display only: connectors never count toward the territory's area."]
        connectors: bool = true, "Connect territory pieces";
        /// Target for automatic SASA scaling: mean fraction of each territory's atoms inside it.
        #[desc = "Auto SASA scale picks the largest scale at which territories keep, on average, at least this fraction of their atoms inside them."]
        auto_scale_min_inside: f32 = 0.95, 0.5..=1.0, "Auto scale: atoms inside own territory", "";
        /// Half-width of the connectors (Å); narrower connectors render with artifacts.
        #[desc = "Half-width of the connectors joining a territory's separate pieces."]
        bridge_capsule_radius_a: f32 = 0.1, 0.1..=1.0, "Territory connector width", "Å";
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

/// Target number of grid samples across the thinnest contour feature (padding, connector, blend).
const SAMPLES_PER_FEATURE: f32 = 4.0;
/// Finest grid step (Å). Cost scales with cells (each one evaluates the clipped SDF), and edge
/// interpolation already places the contour to sub-cell accuracy.
const MIN_STEP_A: f32 = 0.12;
/// Coarsest grid step (Å), used when no feature size is set.
const MAX_STEP_A: f32 = 0.25;
/// Upper bound on grid cells per territory, which coarsens the step for large residues.
const MAX_GRID_CELLS: usize = 128 * 128;
/// Largest deviation (Å) allowed when simplifying finished outlines; far below what is visible,
/// while cutting the vertex count that triangulation cost grows with.
const OUTLINE_TOLERANCE_A: f32 = 0.02;
/// Longest outline edge (Å) after simplification; outline vertices are draped into 3D one by one,
/// so longer edges would cut flat chords across the relief.
const MAX_OUTLINE_EDGE_A: f32 = 0.5;
/// How far (Å) smoothing and simplification can carry an outline past its atoms' discs, beyond
/// the smooth-union bulge (`smin_blend_a / 4`).
const OUTLINE_REACH_A: f32 = 0.25;
/// Surface-net relaxation of territory outlines before Chaikin corner cutting.
const CONTOUR_SMOOTHING: Smoothing = Smoothing { passes: 2, factor: 0.5 };
/// Largest relative error between an atom's region and its target area before fitting stops.
const AREA_FIT_TOLERANCE: f32 = 1e-3;
/// Newton iteration cap for fitting each side's power-diagram radii.
const AREA_FIT_MAX_ITERATIONS: usize = 50;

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
/// and non-overlapping. Computes each territory's outline loops (`contours`, in 2D and draped in
/// 3D), fill mesh, drawn and target areas, and pole-of-inaccessibility label centers.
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
    let mut terr_atoms: Vec<Vec<(Vec2, f32, Vec3)>> = (0..n_terr)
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

    // Each atom's target area is its padding disc. Fit every side's power-diagram radii so each
    // atom's region reaches that area exactly, replacing the target radius with the fitted one.
    let target_areas: Vec<f32> = terr_atoms
        .iter()
        .map(|atoms| atoms.iter().map(|&(_, r, _)| PI * r * r).sum())
        .collect();
    for side in [InterfaceSide::SideA, InterfaceSide::SideB] {
        let members: Vec<(usize, usize)> = (0..n_terr)
            .filter(|&t| terr_sides[t] == side)
            .flat_map(|t| (0..terr_atoms[t].len()).map(move |k| (t, k)))
            .collect();
        let centers: Vec<Vec2> = members.iter().map(|&(t, k)| terr_atoms[t][k].0).collect();
        let targets: Vec<f32> = members.iter().map(|&(t, k)| PI * terr_atoms[t][k].1.powi(2)).collect();
        let fit = fit_power_radii(&centers, &targets, AREA_FIT_TOLERANCE, AREA_FIT_MAX_ITERATIONS);
        for (&(t, k), region) in members.iter().zip(&fit.regions) {
            terr_atoms[t][k].1 = region.fitted_radius;
        }
    }

    // Index every atom in a SpatialGrid scaled by the largest possible atom padding radius so
    // each territory finds same-side neighbors for Voronoi clipping in O(1).
    let max_r = terr_atoms
        .iter()
        .flat_map(|atoms| atoms.iter().map(|&(_, r, _)| r))
        .fold(params.min_padding_radius_a, f32::max);
    let neighbor_reach = (2.0 * max_r + params.smin_blend_a + params.voronoi_gap_a + 1.0).max(4.0);
    let mut atom_grid = SpatialGrid2D::new(neighbor_reach);
    for (t_idx, atoms) in terr_atoms.iter().enumerate() {
        for &(p, _, _) in atoms {
            atom_grid.insert(t_idx, p);
        }
    }
    // Territories are shaped independently, so they run in parallel; results keep their order.
    let shapes = crate::parallel::map_indices(n_terr, |t_idx| -> Option<TerritoryShape> {
        let side = terr_sides[t_idx];
        let my_atoms = &terr_atoms[t_idx];
        if my_atoms.is_empty() {
            return None;
        }

        let centroid =
            my_atoms.iter().map(|&(p, _, _)| p).sum::<Vec2>() / (my_atoms.len() as f32);
        
        let min_feature = [
            2.0 * params.min_padding_radius_a,
            2.0 * params.bridge_capsule_radius_a,
            params.smin_blend_a,
        ]
        .into_iter()
        .filter(|&v| v > 0.0)
        .fold(f32::INFINITY, f32::min);

        // Query SpatialGrid around each atom of this territory to collect nearby same-side atoms
        // of other residues.
        let mut other_atoms_flat: Vec<(Vec2, f32)> = Vec::new();
        let mut seen_neighbor = vec![false; n_terr];
        for &(p, r, _) in my_atoms {
            let query_r = r + max_r + params.smin_blend_a + params.voronoi_gap_a + 1.0;
            atom_grid.query_radius(p, query_r, |o_idx, _, _| {
                if o_idx != t_idx && terr_sides[o_idx] == side && !seen_neighbor[o_idx] {
                    seen_neighbor[o_idx] = true;
                    for &(op, orad, _) in &terr_atoms[o_idx] {
                        other_atoms_flat.push((op, orad));
                    }
                }
            });
        }

        // Each atom's "power cell" for the power diagram. The territory is their smooth union.
        let cells: Vec<AtomCell> = my_atoms
            .iter()
            .map(|&(c, rho, _)| AtomCell::new(c, rho, &other_atoms_flat, params.voronoi_gap_a, OUTLINE_REACH_A + 0.25 * params.smin_blend_a))
            .filter(|cell| cell.bounds.is_some())
            .collect();

        // Size the grid to the cells' actual extent (a fitted disc can be mostly claimed by
        // neighbors), so the thinnest feature spans `SAMPLES_PER_FEATURE` cells, coarsened when
        // needed to stay within `MAX_GRID_CELLS` (every cell costs a territory-SDF evaluation).
        let Some((cells_min, cells_max)) = cells
            .iter()
            .filter_map(|cell| cell.bounds)
            .reduce(|(lo, hi), (a, b)| (lo.min(a), hi.max(b)))
        else {
            return None;
        };
        let span = cells_max - cells_min + Vec2::splat(2.0 * params.smin_blend_a);
        let step = (min_feature / SAMPLES_PER_FEATURE)
            .clamp(MIN_STEP_A, MAX_STEP_A)
            .max((span.x * span.y / MAX_GRID_CELLS as f32).sqrt());

        // Pad by the blend radius plus one cell per side so the contour never touches the grid edge.
        let reach = params.smin_blend_a + 2.0 * step;
        let min_bb = cells_min - Vec2::splat(reach);
        let max_bb = cells_max + Vec2::splat(reach);
        let grid = Grid2::covering(min_bb, max_bb, step);

        // Evaluate the scalar field.
        let sdf = grid.sample(|p| territory_sdf(p, &cells, params.smin_blend_a));

        // The deepest interior sample is the label's pole of inaccessibility.
        let best_poi_uv = (0..grid.ny)
            .flat_map(|iy| (0..grid.nx).map(move |ix| (ix, iy)))
            .min_by(|&(ax, ay), &(bx, by)| sdf[grid.index(ax, ay)].total_cmp(&sdf[grid.index(bx, by)]))
            .map_or(centroid, |(ix, iy)| grid.point(ix, iy));

        // Outline every piece (outer loops CCW, holes CW) and measure the territory's area.
        // Smooth, then enforce the gap, then simplify: simplifying first would leave long edges
        // whose endpoints the gap then moves onto different axes, cutting across the corner
        // between them.
        let half_gap = 0.5 * params.voronoi_gap_a;
        let outline = |field: &[f32], exempt: &dyn Fn(Vec2) -> bool| -> Vec<Vec<Vec2>> {
            surface_net_2d(&grid, field, CONTOUR_SMOOTHING)
                .into_iter()
                .map(|mut ring| {
                    for _ in 0..CHAIKIN_PASSES {
                        ring = chaikin_smooth(&ring);
                    }
                    enforce_gap(&mut ring, &cells, half_gap, exempt);
                    simplify_closed(&ring, OUTLINE_TOLERANCE_A)
                })
                .collect()
        };
        let mut loops = outline(&sdf, &|_| false);

        // Report drawn area (before optional connectors) to assess quality of the power-diagram fit.
        let contour_area_a2: f32 = loops.iter().map(|ring| signed_area(ring)).sum();

        // Optional: Connectors join separate islands into one territory (display only).
        let connectors = if params.connectors && loops.len() > 1 {
            route_bridges_for_disconnected(my_atoms, &other_atoms_flat, &grid, &sdf, params)
        } else {
            Vec::new()
        };
        if !connectors.is_empty() {
            let joined: Vec<f32> = (0..grid.len())
                .map(|i| union_bridges_sdf(sdf[i], grid.point(i % grid.nx, i / grid.nx), &connectors, params))
                .collect();
            let on_connector = |p: Vec2| {
                connectors.iter().any(|&(a, b)| sd_box_segment(p, a, b, params.bridge_capsule_radius_a) < grid.step)
            };
            loops = outline(&joined, &on_connector);
        }

        // Interior Steiner points, then outline edges split until the Delaunay fill contains them all.
        let mut interior: Vec<Vec2> = Vec::new();
        if params.interior_mesh_step_a > 0.05 && loops.iter().any(|ring| ring.len() >= 3) {
            let h = params.interior_mesh_step_a;
            let margin = -0.25 * h;
            let mut y = min_bb.y + 0.5 * h;
            while y < max_bb.y {
                let mut x = min_bb.x + 0.5 * h;
                while x < max_bb.x {
                    let pt = Vec2::new(x, y);
                    let base_val = territory_sdf(pt, &cells, params.smin_blend_a);
                    let full_val = union_bridges_sdf(base_val, pt, &connectors, params);
                    if full_val < margin && point_in_loops(pt, &loops) {
                        interior.push(pt);
                    }
                    x += h;
                }
                y += h;
            }
        }

        let loops = split_encroached_edges(&loops, &interior, MAX_OUTLINE_EDGE_A);

        // Fill mesh vertices: every outline vertex in loop order, then the interior points.
        let n_boundary: usize = loops.iter().map(Vec::len).sum();
        let mut mesh_uv: Vec<Vec2> = loops.concat();
        mesh_uv.extend(interior);
        let triangles = if mesh_uv.len() > n_boundary {
            let delaunay = triangulate_delaunay_interior(&loops, &mesh_uv);
            if delaunay.is_empty() {
                mesh_uv.truncate(n_boundary);
                triangulate_outer_loops(&loops)
            } else {
                delaunay
            }
        } else {
            triangulate_outer_loops(&loops)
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

        let mesh_3d_atoms: Vec<[f32; 3]> = mesh_uv.iter().map(|&uv| drape_atoms(uv)).collect();
        let mesh_3d_sheet: Vec<[f32; 3]> = mesh_uv.iter().map(|&uv| drape_sheet(uv)).collect();

        let mut offset = 0;
        let contours = loops
            .iter()
            .map(|ring| {
                let range = offset..offset + ring.len();
                offset = range.end;
                ContourLoop {
                    uv: ring.iter().map(|v| v.to_array()).collect(),
                    atoms_3d: mesh_3d_atoms[range.clone()].to_vec(),
                    sheet_3d: mesh_3d_sheet[range].to_vec(),
                }
            })
            .collect();

        Some(TerritoryShape {
            triangles,
            contours,
            contour_area_a2,
            mesh_uv: mesh_uv.into_iter().map(|v| v.to_array()).collect(),
            mesh_3d_atoms,
            mesh_3d_sheet,
            label_center_uv: best_poi_uv.to_array(),
            label_center_3d: drape_atoms(best_poi_uv),
            label_center_3d_sheet: drape_sheet(best_poi_uv),
            local_uv_anchor: centroid.to_array(),
        })
    });

    for ((territory, shape), target_area_a2) in territories.iter_mut().zip(shapes).zip(target_areas) {
        let Some(shape) = shape else { continue };
        territory.contour_triangles = shape.triangles;
        territory.contours = shape.contours;
        territory.contour_area_a2 = shape.contour_area_a2;
        territory.target_area_a2 = target_area_a2;
        territory.contour_mesh_uv = shape.mesh_uv;
        territory.contour_mesh_3d_atoms = shape.mesh_3d_atoms;
        territory.contour_mesh_3d_sheet = shape.mesh_3d_sheet;
        territory.label_center_uv = shape.label_center_uv;
        territory.label_center_3d = shape.label_center_3d;
        territory.label_center_3d_sheet = shape.label_center_3d_sheet;
        territory.local_uv_anchor = shape.local_uv_anchor;
    }
}

/// One territory's computed outline, fill mesh and label placement.
struct TerritoryShape {
    triangles: Vec<[u32; 3]>,
    contours: Vec<ContourLoop>,
    contour_area_a2: f32,
    mesh_uv: Vec<[f32; 2]>,
    mesh_3d_atoms: Vec<[f32; 3]>,
    mesh_3d_sheet: Vec<[f32; 3]>,
    label_center_uv: [f32; 2],
    label_center_3d: [f32; 3],
    label_center_3d_sheet: [f32; 3],
    local_uv_anchor: [f32; 2],
}

/// One atom's share of its territory: its fitted disc clipped by the radical axis of every
/// overlapping atom from another residue.
struct AtomCell {
    center: Vec2,
    radius: f32,
    /// Half-planes `(n, offset)` keeping local points with `x · n ≤ offset` (the radical axes, with
    /// no gap). Only those bounding the cell are kept, since each one costs an evaluation per grid
    /// sample; the cell is widened by `reach` first, so axes that smoothing can push an outline
    /// across stay available to [`enforce_gap`].
    planes: Vec<(Vec2, f32)>,
    /// World-space bounding box, or `None` if the cell is empty.
    bounds: Option<(Vec2, Vec2)>,
}

impl AtomCell {
    fn new(center: Vec2, radius: f32, others: &[(Vec2, f32)], gap_a: f32, reach: f32) -> Self {
        let empty = Self { center, radius, planes: Vec::new(), bounds: None };
        let candidates: Vec<(Vec2, f32)> = others
            .iter()
            .filter_map(|&(other, other_radius)| {
                let d = other - center;
                let dist = d.length();
                (dist > 1e-6 && dist < radius + reach + other_radius + gap_a).then(|| {
                    let offset = (dist * dist + radius * radius - other_radius * other_radius) / (2.0 * dist);
                    (d / dist, offset)
                })
            })
            .collect();

        // Clip a polygon circumscribing the disc (plus `widen`); edges remember which half-plane
        // cut them.
        let clip = |widen: f32, inset: f32| -> (Vec<Vec2>, Vec<usize>) {
            const SEGMENTS: usize = 32;
            let r = (radius + widen) / (PI / SEGMENTS as f32).cos();
            let mut polygon: Vec<Vec2> = (0..SEGMENTS)
                .map(|k| Vec2::from_angle(2.0 * PI * k as f32 / SEGMENTS as f32) * r)
                .collect();
            let mut tags: Vec<Option<usize>> = vec![None; SEGMENTS];
            for (k, &(normal, offset)) in candidates.iter().enumerate() {
                (polygon, tags) = clip_half_plane(&polygon, &tags, normal, offset - inset, Some(k));
                if polygon.len() < 3 {
                    return (Vec::new(), Vec::new());
                }
            }
            (polygon, tags.into_iter().flatten().collect())
        };
        let (polygon, _) = clip(0.0, 0.0);
        if polygon.is_empty() {
            return empty;
        }
        let (_, mut bounding) = clip(reach, 0.0);
        bounding.extend(clip(reach, 0.5 * gap_a).1);
        bounding.sort_unstable();
        bounding.dedup();

        let lo = polygon.iter().fold(Vec2::splat(f32::INFINITY), |a, &b| a.min(b));
        let hi = polygon.iter().fold(Vec2::splat(f32::NEG_INFINITY), |a, &b| a.max(b));
        Self {
            center,
            radius,
            planes: bounding.into_iter().map(|k| candidates[k]).collect(),
            bounds: Some((center + lo, center + hi)),
        }
    }

    /// Signed distance (negative inside), exact to the disc and to each radical axis, given the
    /// disc distance `disc` already computed at `p`.
    fn sdf_from_disc(&self, p: Vec2, disc: f32) -> f32 {
        let local = p - self.center;
        self.planes.iter().fold(disc, |d, &(n, offset)| d.max(local.dot(n) - offset))
    }

    /// Signed distance to the cell's radical axes alone (no disc), negative on the cell's side.
    fn axis_distance(&self, p: Vec2) -> f32 {
        let local = p - self.center;
        self.planes.iter().fold(f32::NEG_INFINITY, |d, &(n, offset)| d.max(local.dot(n) - offset))
    }

    /// Power distance `|p − c|² − ρ²`, which decides which atom's axes apply at `p`.
    fn power(&self, p: Vec2) -> f32 {
        p.distance_squared(self.center) - self.radius * self.radius
    }

    /// The radical axis `p` lies furthest beyond once inset by `half_gap`, and by how much.
    fn worst_gap_violation(&self, p: Vec2, half_gap: f32) -> Option<(Vec2, f32)> {
        let local = p - self.center;
        self.planes
            .iter()
            .map(|&(n, offset)| (n, local.dot(n) - offset + half_gap))
            .filter(|&(_, excess)| excess > 0.0)
            .max_by(|a, b| a.1.total_cmp(&b.1))
    }
}

/// Moves outline vertices at least `half_gap` inside every radical axis of the cell that owns
/// them (lowest power, as in the diagram), undoing any crossing introduced by smoothing. Vertices
/// for which `exempt` holds (connector outlines) are left in place.
fn enforce_gap(ring: &mut [Vec2], cells: &[AtomCell], half_gap: f32, exempt: &dyn Fn(Vec2) -> bool) {
    // A few passes settle vertices near a corner where two axes meet.
    const PASSES: usize = 3;
    for v in ring.iter_mut() {
        if exempt(*v) {
            continue;
        }
        for _ in 0..PASSES {
            let Some(owner) = cells.iter().min_by(|a, b| a.power(*v).total_cmp(&b.power(*v))) else {
                return;
            };
            let Some((normal, excess)) = owner.worst_gap_violation(*v, half_gap) else {
                break;
            };
            *v -= normal * excess;
        }
    }
}

/// Smooth `smin_poly` union of a residue's atom cells at `p`, clipped to the residue's region of
/// the power diagram so the blend cannot bridge across another residue lying between its atoms.
#[inline]
fn territory_sdf(p: Vec2, cells: &[AtomCell], blend_a: f32) -> f32 {
    let mut d = f32::INFINITY;
    for cell in cells {
        // A cell's value is at least its disc distance, and `smin_poly` ignores values beyond
        // `d + blend_a`, so its half-planes only matter when the disc is that close.
        let disc = p.distance(cell.center) - cell.radius;
        if disc >= d + blend_a {
            continue;
        }
        let sd = cell.sdf_from_disc(p, disc);
        d = if d.is_infinite() { sd } else { smin_poly(d, sd, blend_a) };
    }
    // The own atom with the lowest power decides which radical axes bound the residue at `p`.
    let owner = cells.iter().min_by(|a, b| a.power(p).total_cmp(&b.power(p)));
    match owner {
        Some(owner) => d.max(owner.axis_distance(p)),
        None => d,
    }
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

/// Unions rectangular connector segments onto a territory SDF without clipping, using a bounded
/// junction blend so `smin_blend_a` cannot bulge connectors into neighboring territories.
fn union_bridges_sdf(mut d: f32, p: Vec2, bridges: &[(Vec2, Vec2)], params: &ContourParams) -> f32 {
    let hw = params.bridge_capsule_radius_a;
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
    grid: &Grid2,
    sdf: &[f32],
    params: &ContourParams,
) -> Vec<(Vec2, Vec2)> {
    let n = my_atoms.len();
    if n <= 1 {
        return Vec::new();
    }

    // 1. Flood-fill interior grid samples (`sdf < 0`) into 4-connected components.
    let mut comp = vec![u32::MAX; grid.len()];
    let mut next_comp = 0u32;
    let mut queue = VecDeque::new();
    for start in 0..grid.len() {
        if sdf[start] >= 0.0 || comp[start] != u32::MAX {
            continue;
        }
        comp[start] = next_comp;
        queue.push_back(start);
        while let Some(idx) = queue.pop_front() {
            let (ix, iy) = (idx % grid.nx, idx / grid.nx);
            for (dx, dy) in [(-1isize, 0isize), (1, 0), (0, -1), (0, 1)] {
                let (jx, jy) = (ix as isize + dx, iy as isize + dy);
                if jx >= 0 && jx < grid.nx as isize && jy >= 0 && jy < grid.ny as isize {
                    let nidx = grid.index(jx as usize, jy as usize);
                    if sdf[nidx] < 0.0 && comp[nidx] == u32::MAX {
                        comp[nidx] = next_comp;
                        queue.push_back(nidx);
                    }
                }
            }
        }
        next_comp += 1;
    }

    // 2. Assign each atom to its grid component (searching the 3x3 neighborhood if on boundary).
    let mut atom_comp = vec![0usize; n];
    for (i, &(pos, _, _)) in my_atoms.iter().enumerate() {
        let (gx, gy) = grid.nearest(pos);
        let mut found = comp[grid.index(gx, gy)];
        if found == u32::MAX {
            'search: for dy in -1isize..=1 {
                for dx in -1isize..=1 {
                    let jx = (gx as isize + dx).clamp(0, grid.nx as isize - 1) as usize;
                    let jy = (gy as isize + dy).clamp(0, grid.ny as isize - 1) as usize;
                    if comp[grid.index(jx, jy)] != u32::MAX {
                        found = comp[grid.index(jx, jy)];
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

/// Largest `sasa_area_scale` at which territories keep, on average, at least
/// `params.auto_scale_min_inside` of their atoms inside them.
///
/// Fitted areas are exact at any scale, so crowding shows up instead as atoms whose own position
/// another residue's region has claimed. Each atom is tested against the fitted power diagram (no
/// outlines are built), and the scale is found by bisection, assuming the fraction falls as scale
/// grows.
pub fn auto_sasa_area_scale(territories: &[ResidueTerritory], nodes: &[AtomNode], params: &ContourParams) -> f32 {
    const BISECTION_STEPS: usize = 7;
    let meets_target = |scale: f32| {
        let mut trial = params.clone();
        trial.sasa_area_scale = scale;
        mean_atoms_inside(territories, nodes, &trial) >= params.auto_scale_min_inside
    };
    if meets_target(1.0) {
        return 1.0;
    }
    let (mut lo, mut hi) = (0.0_f32, 1.0_f32);
    for _ in 0..BISECTION_STEPS {
        let mid = 0.5 * (lo + hi);
        if meets_target(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// Mean over territories of the fraction of their atoms that the fitted power diagram assigns to
/// their own residue, at least half the inter-territory gap from any other residue's region.
fn mean_atoms_inside(territories: &[ResidueTerritory], nodes: &[AtomNode], params: &ContourParams) -> f32 {
    let mut inside = vec![0usize; territories.len()];
    for side in [InterfaceSide::SideA, InterfaceSide::SideB] {
        let members: Vec<(usize, usize)> = territories
            .iter()
            .enumerate()
            .filter(|(_, t)| t.side == side)
            .flat_map(|(t, terr)| terr.member_atoms.iter().map(move |a| (t, a.0 as usize)))
            .collect();
        let centers: Vec<Vec2> = members.iter().map(|&(_, a)| Vec2::from(nodes[a].pos_uv)).collect();
        let targets: Vec<f32> = members
            .iter()
            .map(|&(_, a)| PI * atom_padding_radius_a(nodes[a].buried_sasa_a2, params).powi(2))
            .collect();
        let radii = fit_power_radii(&centers, &targets, AREA_FIT_TOLERANCE, AREA_FIT_MAX_ITERATIONS).radii();

        // Only atoms whose disc covers a point can have a lower power there than the point's own atom.
        let max_r = radii.iter().copied().fold(0.0_f32, f32::max);
        let mut grid = SpatialGrid2D::new(max_r.max(1e-3));
        for (k, &c) in centers.iter().enumerate() {
            grid.insert(k, c);
        }
        let half_gap = 0.5 * params.voronoi_gap_a;
        for (k, &(territory, _)) in members.iter().enumerate() {
            let p = centers[k];
            let mut nearby = Vec::new();
            grid.query_radius(p, max_r, |j, _, d_sq| nearby.push((j, d_sq - radii[j] * radii[j])));
            // The residue's own lowest-power atom must beat every foreign atom by at least half the
            // gap (measured along their radical axis), since the drawn outline is inset that far.
            let own = nearby
                .iter()
                .filter(|&&(j, _)| members[j].0 == territory)
                .fold((k, -radii[k] * radii[k]), |best, &(j, power)| if power < best.1 { (j, power) } else { best });
            let clear = nearby.iter().filter(|&&(j, _)| members[j].0 != territory).all(|&(j, power)| {
                let dist = centers[own.0].distance(centers[j]);
                dist <= 1e-6 || (power - own.1) / (2.0 * dist) >= half_gap
            });
            if clear {
                inside[territory] += 1;
            }
        }
    }

    let fractions: Vec<f32> = territories
        .iter()
        .zip(&inside)
        .filter(|(t, _)| t.side.is_assigned() && !t.member_atoms.is_empty())
        .map(|(t, &n)| n as f32 / t.member_atoms.len() as f32)
        .collect();
    if fractions.is_empty() { 1.0 } else { fractions.iter().sum::<f32>() / fractions.len() as f32 }
}

/// How closely drawn territory areas match their targets across a map.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TerritoryAreaFit {
    /// Total drawn area over total target area.
    pub total_ratio: f32,
    /// Mean of `contour_area_a2 / target_area_a2`.
    pub mean_ratio: f32,
    /// The ratio furthest from 1 (by log ratio); usually a tiny territory, which outline smoothing
    /// shrinks proportionally more.
    pub worst_ratio: f32,
    /// Index into the territories of `worst_ratio`.
    pub worst_territory: usize,
}

/// Summarizes drawn vs. target area over territories with a positive target, or `None` if none.
pub fn territory_area_fit(territories: &[ResidueTerritory]) -> Option<TerritoryAreaFit> {
    let ratios: Vec<(usize, f32)> = territories
        .iter()
        .enumerate()
        .filter(|(_, t)| t.target_area_a2 > 0.0)
        .map(|(i, t)| (i, t.contour_area_a2 / t.target_area_a2))
        .collect();
    let &(worst_territory, worst_ratio) = ratios
        .iter()
        .max_by(|a, b| a.1.max(1e-6).ln().abs().total_cmp(&b.1.max(1e-6).ln().abs()))?;
    let mean_ratio = ratios.iter().map(|&(_, r)| r).sum::<f32>() / ratios.len() as f32;
    let (drawn, target) = territories
        .iter()
        .filter(|t| t.target_area_a2 > 0.0)
        .fold((0.0, 0.0), |(d, t), terr| (d + terr.contour_area_a2, t + terr.target_area_a2));
    Some(TerritoryAreaFit { total_ratio: drawn / target, mean_ratio, worst_ratio, worst_territory })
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

/// Even-odd inside test across all loops, so separate pieces count as inside and holes do not.
fn point_in_loops(p: Vec2, loops: &[Vec<Vec2>]) -> bool {
    loops.iter().filter(|ring| point_in_polygon(p, ring)).count() % 2 == 1
}

/// Ear-clips each counter-clockwise loop independently, indexing into all loops concatenated.
/// Holes are not cut out; this is only the fallback when Delaunay triangulation fails.
fn triangulate_outer_loops(loops: &[Vec<Vec2>]) -> Vec<[u32; 3]> {
    let mut triangles = Vec::new();
    let mut offset = 0u32;
    for ring in loops {
        if signed_area(ring) > 0.0 {
            triangles.extend(triangulate_polygon(ring).into_iter().map(|t| t.map(|i| i + offset)));
        }
        offset += ring.len() as u32;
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

/// Bowyer–Watson 2D Delaunay triangulation of `points` (every `loops` vertex + interior Steiner
/// vertices), filtered to triangles whose centroid lies inside `loops`.
fn triangulate_delaunay_interior(loops: &[Vec<Vec2>], points: &[Vec2]) -> Vec<[u32; 3]> {
    let n = points.len();
    if n < 3 || loops.iter().all(|ring| ring.len() < 3) {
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

    // Drop super-triangle vertices and keep only triangles inside the outline.
    let mut out = Vec::with_capacity(tris.len());
    for [a, b, c] in tris {
        if a >= n || b >= n || c >= n {
            continue;
        }
        let centroid = (pts[a] + pts[b] + pts[c]) / 3.0;
        if point_in_loops(centroid, loops) {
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
