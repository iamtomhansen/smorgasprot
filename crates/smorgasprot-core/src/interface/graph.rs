//! 3D interfacial atom-node, residue-territory, and interaction-edge graph extraction.
//!
//! ## Summary
//! Combines per-atom ΔSASA ([`compute_complex_sasa`]), local aliphatic packing density
//! ([`compute_aliphatic_packing_scores`]), and pairwise biophysical contact classification
//! ([`classify_pair_edge`]) to build the 3D interface graph ([`ResidueTerritory`], [`AtomNode`],
//! [`InterfaceEdge`]) for an [`InterfacePartition`]. The main entry point is
//! [`extract_3d_interface_graph`].

use std::collections::HashMap;

use glam::{Vec2, Vec3};

use super::definition::{InterfacePartition, InterfaceSide};
use super::model::{
    AtomInteraction, AtomNode, AtomNodeIdx, EdgeKind, InterfaceEdge, ResidueTerritory, TerritoryIdx,
};
use crate::chemistry::amino_acids::{ElementExt, print_three_letter_code};
use crate::geometry::SpatialGrid3D;
use crate::physics::{
    ContactParams, classify_pair_edge, compute_aliphatic_packing_scores,
    precompute_covalent_base_positions,
};
use crate::sasa::{SasaParams, compute_complex_sasa};
use crate::structure::{BondKind, ResidueIdx, SecStruct, Structure};

/// Distance from each assigned atom to its nearest opposite-side atom, or `INFINITY` beyond `reach_a`.
/// Searched independently of SASA, whose neighbor query stops near the probe cutoff.
fn min_cross_distances(
    structure: &Structure,
    atom_sides: &[InterfaceSide],
    reach_a: Option<f32>,
) -> Vec<f32> {
    let mut dists = vec![f32::INFINITY; structure.atoms.len()];
    let Some(reach_a) = reach_a.filter(|r| *r > 0.0) else {
        return dists;
    };
    let mut grid = SpatialGrid3D::new(reach_a);
    for (i, atom) in structure.atoms.iter().enumerate() {
        if atom_sides[i].is_assigned() {
            grid.insert(i as u32, atom.pos_3d);
        }
    }
    for (i, atom) in structure.atoms.iter().enumerate() {
        let side = atom_sides[i];
        if !side.is_assigned() {
            continue;
        }
        let mut min_d2 = f32::INFINITY;
        grid.query_radius(atom.pos_3d, reach_a, |j, _, d2| {
            if atom_sides[j as usize] == side.opposite() && d2 < min_d2 {
                min_d2 = d2;
            }
        });
        dists[i] = min_d2.sqrt();
    }
    dists
}

/// Extracts the 3D interfacial atom nodes, residue groups, and classified 3D interaction edges
/// from `structure` using the active `partition`.
pub fn extract_3d_interface_graph(
    structure: &Structure,
    partition: &InterfacePartition,
    sasa_p: &SasaParams,
    p: &ContactParams,
) -> Result<(Vec<ResidueTerritory>, Vec<AtomNode>, Vec<InterfaceEdge>), String> {
    let atom_sides = partition.atom_sides(structure);
    let assigned_mask: Vec<bool> = atom_sides.iter().map(|s| s.is_assigned()).collect();

    let sasa_vec = compute_complex_sasa(structure, partition, sasa_p);
    let aliphatic_scores = compute_aliphatic_packing_scores(structure, &assigned_mask, p);

    let multi_chain_a = partition.group_a_chains.len() > 1;
    let multi_chain_b = partition.group_b_chains.len() > 1;
    let cross_dists =
        min_cross_distances(structure, &atom_sides, partition.max_proximity_cutoff_a());

    let mut res_to_territory: HashMap<ResidueIdx, TerritoryIdx> = HashMap::new();
    let mut territories: Vec<ResidueTerritory> = Vec::new();
    let mut nodes: Vec<AtomNode> = Vec::new();

    for (a_idx, atom) in structure.atoms.iter().enumerate() {
        let side = atom_sides[a_idx];
        if !side.is_assigned() {
            continue;
        }
        let sasa = &sasa_vec[a_idx];
        if !partition.is_interfacial(sasa.buried_sasa_a2, cross_dists[a_idx]) {
            continue;
        }

        let terr_idx = *res_to_territory.entry(atom.residue_idx).or_insert_with(|| {
            let t_idx = TerritoryIdx(territories.len() as u32);
            let res = structure.residue(atom.residue_idx);
            let chain_id = &structure.chain(res.chain_idx).chain_id;
            let res3: [u8; 3] = [res.res_name[0], res.res_name[1], res.res_name[2]];
            let title_name = print_three_letter_code(&res3);
            let ins_str = if res.ins_code == ' ' {
                String::new()
            } else {
                res.ins_code.to_string()
            };
            let prefix_chain = match side {
                InterfaceSide::SideA => multi_chain_a,
                InterfaceSide::SideB => multi_chain_b,
                InterfaceSide::None => false,
            };
            let label_top = if prefix_chain {
                format!("{chain_id}:{title_name} {}{ins_str}", res.seq_num)
            } else {
                format!("{title_name} {}{ins_str}", res.seq_num)
            };
            let label_bottom = match res.sec_struct {
                SecStruct::Helix(_) => "helix".to_string(),
                SecStruct::Sheet => "sheet".to_string(),
                SecStruct::Loop => "loop".to_string(),
            };
            territories.push(ResidueTerritory {
                idx: t_idx,
                global_residue: atom.residue_idx,
                side,
                chain_id: chain_id.clone(),
                label_top,
                label_bottom,
                member_atoms: Vec::new(),
                buried_sasa_a2: 0.0,
                unsatisfied_polar_buried_sasa_a2: 0.0,
                contours: Vec::new(),
                contour_area_a2: 0.0,
                target_area_a2: 0.0,
                contour_mesh_uv: Vec::new(),
                contour_mesh_3d_atoms: Vec::new(),
                contour_mesh_3d_sheet: Vec::new(),
                contour_triangles: Vec::new(),
                label_center_uv: Vec2::ZERO,
                label_center_3d: Vec3::ZERO,
                label_center_3d_sheet: Vec3::ZERO,
                local_uv_anchor: Vec2::ZERO,
            });
            t_idx
        });

        let p_idx = AtomNodeIdx(nodes.len() as u32);
        territories[terr_idx.0 as usize].member_atoms.push(p_idx);
        territories[terr_idx.0 as usize].buried_sasa_a2 += sasa.buried_sasa_a2;

        nodes.push(AtomNode {
            idx: p_idx,
            global_atom: atom.idx,
            territory: terr_idx,
            side,
            b_factor: atom.b_factor,
            free_sasa_a2: sasa.free_sasa_a2,
            complex_sasa_a2: sasa.complex_sasa_a2,
            buried_sasa_a2: sasa.buried_sasa_a2,
            aliphatic_score: aliphatic_scores[a_idx],
            pos_3d: atom.pos_3d,
            pos_uv_raw: Vec2::ZERO,
            pos_uv: Vec2::ZERO,
            is_unsatisfied_buried_polar: false,
            interactions: Vec::new(),
        });
    }

    if nodes.is_empty() {
        return Err("No interfacial atoms found between Side A and Side B chains".to_string());
    }

    // Classify all 3D first-shell pairs and populate vectorized node.interactions.
    let covalent_bases = precompute_covalent_base_positions(structure);
    let bonded_pairs: HashMap<(u32, u32), BondKind> = structure
        .bonds
        .iter()
        .map(|b| ((b.a.0.min(b.b.0), b.a.0.max(b.b.0)), b.kind))
        .collect();
    // Per-atom bonded neighbors, for the 1-3 exclusion test below.
    let mut neighbors: HashMap<u32, Vec<u32>> = HashMap::new();
    for bond in &structure.bonds {
        neighbors.entry(bond.a.0).or_default().push(bond.b.0);
        neighbors.entry(bond.b.0).or_default().push(bond.a.0);
    }
    let shares_bonded_neighbor = |a: u32, b: u32| {
        neighbors.get(&a).is_some_and(|ns_a| {
            neighbors
                .get(&b)
                .is_some_and(|ns_b| ns_a.iter().any(|n| ns_b.contains(n)))
        })
    };
    let mut edges = Vec::new();

    for i in 0..nodes.len() {
        let pi = nodes[i].pos_3d;
        let g_i = nodes[i].global_atom.0 as usize;
        let atom_i = &structure.atoms[g_i];
        let res_i = &structure.residues[atom_i.residue_idx.0 as usize];
        let base_i = covalent_bases[g_i];

        for j in (i + 1)..nodes.len() {
            let pj = nodes[j].pos_3d;
            let dist = pi.distance(pj);
            if dist > p.first_shell_cutoff_a {
                continue;
            }

            let g_j = nodes[j].global_atom.0 as usize;
            let atom_j = &structure.atoms[g_j];
            let res_j = &structure.residues[atom_j.residue_idx.0 as usize];
            let base_j = covalent_bases[g_j];
            let bonded = bonded_pairs
                .get(&((g_i as u32).min(g_j as u32), (g_i as u32).max(g_j as u32)))
                .copied();
            let one_bond_removed =
                bonded.is_none() && shares_bonded_neighbor(g_i as u32, g_j as u32);

            let Some((kind, _overlap_a)) = classify_pair_edge(
                atom_i,
                res_i,
                base_i,
                atom_j,
                res_j,
                base_j,
                dist,
                bonded,
                one_bond_removed,
                p,
            ) else {
                continue;
            };

            let is_cross = nodes[i].side != nodes[j].side;
            let p_i = AtomNodeIdx(i as u32);
            let p_j = AtomNodeIdx(j as u32);

            edges.push(InterfaceEdge {
                a: p_i,
                b: p_j,
                is_cross_interface: is_cross,
                kind,
                dist_3d_a: dist,
                dist_2d_a: dist,
                strain_2d_a: 0.0,
            });

            // Every edge is stored twice, once in each node's interactions list, for fast access.
            nodes[i].interactions.push(AtomInteraction {
                partner: p_j,
                is_cross_interface: is_cross,
                kind,
                dist_3d_a: dist,
            });
            nodes[j].interactions.push(AtomInteraction {
                partner: p_i,
                is_cross_interface: is_cross,
                kind,
                dist_3d_a: dist,
            });
        }
    }

    // Mark buried unsatisfied polar atoms (polar N/O buried at interface with 0 H-bonds or salt bridges).
    for node in &mut nodes {
        let atom = &structure.atoms[node.global_atom.0 as usize];
        let has_polar_satisfaction = node
            .interactions
            .iter()
            .any(|inter| matches!(inter.kind, EdgeKind::HBond | EdgeKind::SaltBridge));

        if atom.element.is_h_bond_partner()
            && node.buried_sasa_a2 > p.unsat_polar_min_buried_a2
            && node.complex_sasa_a2 < p.unsat_polar_max_exposed_a2
            && !has_polar_satisfaction
        {
            node.is_unsatisfied_buried_polar = true;
            territories[node.territory.0 as usize].unsatisfied_polar_buried_sasa_a2 +=
                node.buried_sasa_a2;
        }
    }

    Ok((territories, nodes, edges))
}
