//! Shrake–Rupley solvent-accessible surface area calculation.
//!
//! ## Summary
//! Computes per-atom unbound (SASA_a, `free_sasa_a2`), bound (SASA_ab, `complex_sasa_a2`), and 
//! buried (ΔSASA, `buried_sasa_a2`) solvent-accessible surface area across `SideA` and `SideB`
//! of an [`InterfacePartition`]. The primary entry point is [`compute_complex_sasa`], configured
//! by [`SasaParams`].
//!
//! ## Considerations
//! - **Quadrature**: Uses González (2010) golden-angle Fibonacci sphere test points (72 points ≈ 1%
//!   area error, deterministic).
//! - **Heavy-atom representation**: vdW radii from `pdbtbx` (`vdw_radius_a`) plus `probe_radius_a`
//! - **Near-interface shortcut**: Atoms that are too far from the interface to possibly be
//!   occluded by the opposite partner skip the expensive sphere quadrature (`buried_sasa_a2 = 0.0`).
//! - `buried_sasa_a2` is computed from `free_sasa_a2 - complex_sasa_a2`, but cached as an attribute
//!   for convenience because it is frequently needed.
//! - Rolling marble?: Rolling marble algorithms are more accurate for absolute SASA, but Shrake-
//!   Rupley (Fibonacci sphere sampling) is sufficient and allows per-atom ΔSASA and minimum
//!   cross-interface distance to be computed in a single pass.
//!
//! ## References
//! - Lee, B., Richards, F. M. (1971). The interpretation of protein structures: estimation of
//!   static accessibility. https://doi.org/10.1016/0022-2836(71)90324-X
//! - Shrake, A., Rupley, J. A. (1973). Environment and exposure to solvent of protein atoms.
//!   Lysozyme and insulin. https://doi.org/10.1016/0022-2836(73)90011-9
//! - González, Á. (2010). Measurement of areas on a sphere using Fibonacci and latitude–longitude
//!   lattices. https://doi.org/10.1007/s11004-009-9257-x
//! 
//! ## TODO
//! - Optionally sort neighbor lists by `r_j_sq` descending for earlier loop termination.
//! - Add small padding to radius of e.g. CH2, CH3 groups to account for hydrogen atoms that aren't
//!   explicitly part of the structure (probably added when `chematic` is added).

use crate::chemistry::amino_acids::ElementExt;
use crate::interface::definition::InterfacePartition;
use crate::structure::{AtomRecord, Structure};
use crate::geometry::SpatialGrid3D;
use glam::Vec3;

crate::param_group! {
    /// Shrake-Rupley ΔSASA.
    #[desc = "Calculates solvent-accessible surface area loss upon complex formation via Shrake-Rupley sphere quadrature."]
    pub struct SasaParams("sasa", "Solvent Accessibility (ΔSASA)") {
        /// Water probe radius added to each van der Waals radius (Å).
        #[desc = "Effective radius of a solvent sphere for solvent-accessible surface area calculations."]
        probe_radius_a: f32 = 1.4, 0.5..=3.0, "Probe radius", "Å";
        /// Fibonacci test points per atom sphere; 72 gives about 1 % error.
        #[desc = "Number of golden-angle Fibonacci lattice points distributed on each atom's solvent-expanded sphere."]
        sphere_points: usize = 72, 12..=1000, "Sphere test points", "";
        /// Spatial hash bucket width (Å); affects speed only.
        #[desc = "Bucket width for the uniform voxel grid used to accelerate neighbor search. Affects calculation speed, not results."]
        grid_resolution_a: f32 = 6.4, 2.0..=12.0, "Spatial grid cell size", "Å";
    }
}

/// Per-atom SASA metrics in Å².
#[derive(Debug, Clone, Copy, Default)]
pub struct AtomSasa {
    /// Solvent-accessible surface area of the atom in its isolated partner (`SideA` or `SideB` alone).
    /// Left at `0.0` for far-from-interface atoms skipped by the near-interface shortcut.
    pub free_sasa_a2: f32,
    /// Solvent-accessible surface area of the atom in the bound `SideA` + `SideB` complex.
    /// Left at `0.0` for far-from-interface atoms skipped by the near-interface shortcut.
    pub complex_sasa_a2: f32,
    /// Surface area lost upon complex formation (`free_sasa_a2 - complex_sasa_a2`).
    pub buried_sasa_a2: f32,
    /// Shortest 3D center-to-center distance to any heavy atom on the opposite interface side.
    pub min_cross_dist_a: f32,
}

/// Generates `n` uniformly distributed unit vectors on the sphere via a golden-angle Fibonacci lattice.
fn fibonacci_sphere(n: usize) -> Vec<Vec3> {
    let golden_angle = std::f32::consts::PI * (3.0 - 5.0_f32.sqrt());
    (0..n)
        .map(|i| {
            let y = 1.0 - (2.0 * (i as f32 + 0.5)) / (n as f32);
            let r = (1.0 - y * y).max(0.0).sqrt();
            let theta = golden_angle * (i as f32);
            Vec3::new(r * theta.cos(), y, r * theta.sin())
        })
        .collect()
}

/// Computes `AtomSasa` (unbound SASA, bound SASA, ΔSASA, and closest cross-side distance)
/// for all atoms assigned to `SideA` or `SideB` in `partition`, ignoring `Unassigned` chains.
pub fn compute_complex_sasa(
    structure: &Structure,
    partition: &InterfacePartition,
    p: &SasaParams,
) -> Vec<AtomSasa> {
    let n_atoms = structure.atoms.len();
    let mut results = vec![
        AtomSasa {
            min_cross_dist_a: f32::INFINITY,
            ..Default::default()
        };
        n_atoms
    ];

    let atom_sides = partition.atom_sides(structure);

    let is_sasa_atom = |i: usize, atom: &AtomRecord| {
        atom_sides[i].is_assigned()
            && atom.element.is_heavy_atom()
            && !structure.residue(atom.residue_idx).kind.is_solvent_or_buffer()
    };

    // 1. Index all assigned (SideA and SideB) non-solvent heavy atoms into a 3D spatial grid.
    let mut grid = SpatialGrid3D::new(p.grid_resolution_a);
    for (i, atom) in structure.atoms.iter().enumerate() {
        if is_sasa_atom(i, atom) {
            grid.insert(i as u32, atom.pos_3d);
        }
    }

    // Precompute unit sphere test directions and the solid-angle weight (4π / N) per test point.
    let sphere_pts = fibonacci_sphere(p.sphere_points);
    let weight_per_pt = 4.0 * std::f32::consts::PI / (p.sphere_points as f32);

    // Center-to-center distance (Å) beyond which two typical heavy atoms (`~1.7 Å`) plus two
    // probes cannot occlude each other; atoms farther than this from any cross-side neighbor
    // skip sphere quadrature (`ΔSASA = 0`). For water, 3.4 + 2.0 * 1.4 = 6.2 Å.
    let near_interface_cutoff_a: f32 = 3.4 + 2.0 * p.probe_radius_a;
    let max_vdw = structure
        .atoms
        .iter()
        .filter(|a| a.element.is_heavy_atom())
        .map(|a| a.vdw_radius_a)
        .fold(1.85_f32, f32::max);

    let mut same_neighbors: Vec<(Vec3, f32)> = Vec::with_capacity(64);
    let mut cross_neighbors: Vec<(Vec3, f32)> = Vec::with_capacity(64);

    for (i, atom) in structure.atoms.iter().enumerate() {
        if !is_sasa_atom(i, atom) {
            continue;
        }
        let side_i = atom_sides[i];

        let pos_i = atom.pos_3d;
        // Solvent-expanded radius R_i = r_vdW + r_probe
        let r_i = atom.vdw_radius_a + p.probe_radius_a;
        // Upper bound on distance at which any neighbor's expanded sphere R_j can intersect R_i,
        // floored at `near_interface_cutoff_a` so `min_cross_dist_a` is accurate.
        let query_reach = (r_i + max_vdw + p.probe_radius_a).max(near_interface_cutoff_a);

        same_neighbors.clear();
        cross_neighbors.clear();
        let mut min_cross_d2 = f32::INFINITY;

        // 2. Partition nearby atoms into same-side neighbors (intra-partner occlusion)
        //    and opposite-side neighbors (cross-interface occlusion).
        grid.query_radius(atom.pos_3d, query_reach, |j_u32, pos_j, d2| {
            let j = j_u32 as usize;
            if i == j {
                return;
            }
            let other = &structure.atoms[j];
            let side_j = atom_sides[j];
            if !side_j.is_assigned() {
                return;
            }
            let r_j = other.vdw_radius_a + p.probe_radius_a;
            let max_d = r_i + r_j;
            if side_j != side_i && d2 < min_cross_d2 {
                min_cross_d2 = d2;
            }
            if d2 < max_d * max_d {
                if side_j == side_i {
                    same_neighbors.push((pos_j, r_j * r_j));
                } else {
                    cross_neighbors.push((pos_j, r_j * r_j));
                }
            }
        });

        let min_cross_dist_a = min_cross_d2.sqrt();
        results[i].min_cross_dist_a = min_cross_dist_a;

        // Fast skip: if no opposite-side expanded sphere touches R_i, ΔSASA is identically 0.
        if cross_neighbors.is_empty() && min_cross_dist_a > near_interface_cutoff_a {
            continue;
        }

        let mut free_exposed = 0usize;
        let mut complex_exposed = 0usize;

        // 3. Test each point on atom i's expanded sphere against same-side and cross-side neighbors:
        'pts: for &u in &sphere_pts {
            let test_pt = pos_i + r_i * u;

            // (a) Intra-partner burial check: if occluded by an atom on the SAME side, this surface
            //     patch is already buried inside the isolated partner's own interior and cannot
            //     contribute to interface ΔSASA.
            for &(nbr_pos, r_j_sq) in &same_neighbors {
                if test_pt.distance_squared(nbr_pos) < r_j_sq {
                    continue 'pts;
                }
            }

            // (b) The point is solvent-exposed in the unbound partner (free state).
            free_exposed += 1;

            // (c) Cross-interface burial check: test whether binding the opposite partner occludes
            //     this previously solvent-exposed point.
            let mut occluded_by_partner = false;
            for &(nbr_pos, r_j_sq) in &cross_neighbors {
                if test_pt.distance_squared(nbr_pos) < r_j_sq {
                    occluded_by_partner = true;
                    break;
                }
            }
            if !occluded_by_partner {
                complex_exposed += 1;
            }
        }

        // 4. Convert point counts to surface areas (4π R_i^2 * count / N).
        //    Note that `buried_sasa` (ΔSASA = free_sasa - complex_sasa) counts ONLY points that
        //    were exposed on the isolated partner in step (b) and occluded by the opposite partner in step (c).
        let area_scale = r_i * r_i * weight_per_pt;
        let free_sasa = (free_exposed as f32) * area_scale;
        let complex_sasa = (complex_exposed as f32) * area_scale;
        let buried_sasa = (free_sasa - complex_sasa).max(0.0);

        results[i].free_sasa_a2 = free_sasa;
        results[i].complex_sasa_a2 = complex_sasa;
        results[i].buried_sasa_a2 = buried_sasa;
    }

    results
}
