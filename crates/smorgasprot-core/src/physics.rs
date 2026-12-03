//! Biophysical contact scoring and local chemical environment density heuristics:
//! van der Waals clashes (MolProbity / Probe), hydrogen bonds (Baker–Hubbard / HBPLUS),
//! salt bridges, buried unsatisfied polars, and local aliphatic packing density (ChimeraX Fermi MLP).
//!
//! ## Works referenced
//! 1. **All-Atom Steric Clash Tolerances (`Probe` / `MolProbity` / `Phenix`):**
//!    Word, J. M., Lovell, S. C., LaBean, T. H., Taylor, H. C., Zalis, M. E., Presley, B. K.,
//!    Richardson, J. S., & Richardson, D. C. (1999). Visualizing and quantifying molecular
//!    goodness-of-fit: small-probe contact dots with explicit hydrogen atoms.
//!    *Journal of Molecular Biology*, 285(4), 1711–1733; Chen, V. B. et al. (2010).
//!    MolProbity: all-atom structure validation for macromolecular crystallography.
//!    *Acta Crystallographica Section D*, 66(1), 12–21.
//! 2. **Hydrogen Bond Geometric & Angular Criteria (Baker–Hubbard / McDonald–Thornton):**
//!    Baker, E. N., & Hubbard, R. E. (1984). Hydrogen bonding in globular proteins.
//!    *Progress in Biophysics and Molecular Biology*, 44(2), 97–179; McDonald, I. K., &
//!    Thornton, J. M. (1994). Satisfying hydrogen bonding potential in proteins (`HBPLUS`).
//!    *Journal of Molecular Biology*, 238(5), 777–793.
//! 3. **Molecular Lipophilicity Potential (MLP) & ChimeraX Fermi Distance-Decay Kernel:**
//!    Audry, E. et al. (1986). *Eur. J. Med. Chem.*, 21, 71–72; Gaillard, P., Carrupt, P.-A.,
//!    Testa, B., & Boudon, A. (1994). Molecular Lipophilicity Potential, a tool in 3D QSAR:
//!    Method and applications. *Journal of Computer-Aided Molecular Design*, 8(2), 83–96;
//!    Laguerre, M. et al. (1997). *Journal of Pharmaceutical Sciences*, 86(10), 1174–1182.
//! 4. **Protein Interface Hydrophobic Hotspots ("O-Ring" Architecture):**
//!    Bogan, A. A., & Thorn, K. S. (1998). Anatomy of hot spots in protein interfaces.
//!    *Journal of Molecular Biology*, 280(1), 1–9.

use crate::chemistry::amino_acids::{AminoAcid, ChemistryClass};
use crate::contacts::EdgeKind;
use crate::contacts::h_bonds::is_hydrogen_bond_baker_hubbard;
use crate::contacts::salt_bridges::is_salt_bridge;
use crate::contacts::vdw_contacts::check_steric_clash;
use crate::geometry::SpatialGrid3D;
use crate::structure::{AtomRecord, BondKind, Element, ResidueRecord, Structure};
use glam::Vec3;

crate::param_group! {
    /// Distance and angle criteria for contacts, clashes, H-bonds, and salt bridges.
    pub struct ContactParams("contacts", "Contacts & interactions") {
        /// First-shell neighbor cutoff for springs and contacts (Å).
        first_shell_cutoff_a: f32 = 4.5, 3.0..=8.0, "First-shell neighbor cutoff", "Å";
        /// Allowed van der Waals overlap before a pair counts as a clash (Å).
        clash_tolerance_a: f32 = 0.40, 0.0..=1.5, "vdW clash tolerance", "Å";
        /// Allowed overlap for H-bonded polar pairs before a clash (Å).
        hbond_clash_tolerance_a: f32 = 0.65, 0.0..=1.5, "H-bond clash tolerance", "Å";
        /// Minimum donor–acceptor heavy-atom distance for an H-bond (Å).
        hbond_min_dist_a: f32 = 2.35, 2.0..=3.0, "H-bond min distance", "Å";
        /// Maximum donor–acceptor heavy-atom distance for an H-bond (Å).
        hbond_max_dist_a: f32 = 3.50, 2.8..=4.5, "H-bond max distance", "Å";
        /// Minimum antecedent–donor–acceptor angle for an H-bond (degrees).
        hbond_min_antecedent_angle_deg: f32 = 100.0, 60.0..=180.0, "H-bond min angle", "°";
        /// Maximum distance between opposite charge centers for a salt bridge (Å).
        salt_bridge_max_dist_a: f32 = 4.0, 3.0..=6.0, "Salt bridge max distance", "Å";
        /// Neighborhood radius for the aliphatic packing score (Å).
        aliphatic_env_radius_a: f32 = 8.0, 4.0..=12.0, "Aliphatic neighborhood radius", "Å";
        /// Half-weight distance of the Fermi packing kernel (Å).
        fermi_half_dist_a: f32 = 4.5, 2.0..=8.0, "Fermi kernel half-distance", "Å";
        /// Steepness of the Fermi packing kernel (1/Å).
        fermi_steepness_inv_a: f32 = 1.5, 0.1..=5.0, "Fermi kernel steepness", "1/Å";
        /// A polar atom without H-bond or salt bridge is unsatisfied if it buries more than this (Å²) ...
        unsat_polar_min_buried_a2: f32 = 2.0, 0.0..=20.0, "Unsat polar min buried area", "Å²";
        /// ... and keeps less than this solvent-exposed area in the complex (Å²).
        unsat_polar_max_exposed_a2: f32 = 1.5, 0.0..=20.0, "Unsat polar max exposed area", "Å²";
    }
}

/// Unified biophysical classifier for any pair of interfacial heavy atoms (same- or cross-side).
///
/// `base_a` and `base_b` are the optional 3D coordinates of the covalently bonded antecedent ("base")
/// heavy atoms attached to `atom_a` and `atom_b`, used to enforce the Baker & Hubbard (1984) angular
/// criterion on hydrogen bonds. `bonded` is the actual `BondKind` `complex.bonds`
/// (`contacts::covalent::compute_bonds_geometric`) found for this pair, if any — checked before non-covalent
/// classification, so e.g. a disulfide (~2.05 Å S-S) is never mistaken for a steric clash. This
/// reuses `BondKind` directly rather than re-deriving an equivalent classification here.
///
/// `one_bond_removed` is whether the pair shares a common bonded neighbor (1-3, e.g. backbone
/// N...C across Cα) without being bonded to each other directly — Probe/MolProbity (Word et al.
/// 1999, cited above) excludes both 1-2 *and* 1-3 pairs from clash/polar scoring, since they're
/// geometrically constrained by bond lengths and angles, not independent non-bonded contacts.
/// Skipping this would flag ordinary bonded-angle geometry as a severe steric clash.
///
/// Returns `Some((EdgeKind, overlap_a))` if the atoms lie within `p.first_shell_cutoff_a` (default `4.5 A`).
#[allow(clippy::too_many_arguments)]
pub fn classify_pair_edge(
    atom_a: &AtomRecord,
    res_a: &ResidueRecord,
    base_a: Option<Vec3>,
    atom_b: &AtomRecord,
    res_b: &ResidueRecord,
    base_b: Option<Vec3>,
    dist_a: f32,
    bonded: Option<BondKind>,
    one_bond_removed: bool,
    p: &ContactParams,
) -> Option<(EdgeKind, f32)> {
    if dist_a > p.first_shell_cutoff_a {
        return None;
    }

    if let Some(kind) = bonded {
        return Some((EdgeKind::Covalent(kind), 0.0));
    }

    if !one_bond_removed {
        if res_a.idx != res_b.idx
            && let Some(overlap_a) = check_steric_clash(atom_a, atom_b, dist_a, p)
        {
            return Some((EdgeKind::Clash, overlap_a));
        }

        if is_salt_bridge(atom_a, res_a, atom_b, res_b, dist_a, p) {
            return Some((EdgeKind::SaltBridge, 0.0));
        }

        if is_hydrogen_bond_baker_hubbard(atom_a, base_a, atom_b, base_b, dist_a, p) {
            return Some((EdgeKind::HBond, 0.0));
        }
    }

    Some((EdgeKind::VanDerWaalsContact, 0.0))
}

/// Precomputes the 3D position of each atom's closest covalently bonded antecedent ("base")
/// heavy atom within the same residue, derived from `complex.bonds` (filtered to same-residue
/// pairs directly — `BondKind::Backbone` alone isn't enough, since it also covers the
/// inter-residue peptide link).
///
/// Examples:
/// - For `Ser OG`, the covalent base is `CB`.
/// - For `Glu OE1/OE2`, the covalent base is `CD`.
/// - For backbone `O`, the covalent base is `C`; for backbone `N`, the covalent base is `CA`.
pub fn precompute_covalent_base_positions(structure: &Structure) -> Vec<Option<Vec3>> {
    let mut bases: Vec<Option<(Vec3, f32)>> = vec![None; structure.atoms.len()];
    let pos = |idx: u32| Vec3::from(structure.atoms[idx as usize].pos_3d);

    let mut consider = |i: u32, j: u32| {
        let (pi, pj) = (pos(i), pos(j));
        let d2 = pi.distance_squared(pj);
        let slot = &mut bases[i as usize];
        if slot.is_none_or(|(_, best_d2)| d2 < best_d2) {
            *slot = Some((pj, d2));
        }
    };
    for bond in &structure.bonds {
        let same_residue = structure.atoms[bond.a.0 as usize].residue_idx == structure.atoms[bond.b.0 as usize].residue_idx;
        if !same_residue {
            continue;
        }
        consider(bond.a.0, bond.b.0);
        consider(bond.b.0, bond.a.0);
    }

    bases.into_iter().map(|b| b.map(|(p, _)| p)).collect()
}

/// Returns true if `res_a` and `res_b` are adjacent covalently linked polypeptide residues (`|Δseq| <= 1`) on the same chain.
#[inline]
pub fn is_adjacent_backbone_pair(res_a: &ResidueRecord, res_b: &ResidueRecord) -> bool {
    res_a.chain_idx == res_b.chain_idx
        && (res_a.seq_num - res_b.seq_num).abs() <= 1
        && res_a.kind.is_polypeptide()
        && res_b.kind.is_polypeptide()
}

/// Returns the intrinsic apolar/aliphatic weight $w_j \in [0, 1]$ of an atom for local hydrophobic
/// packing density calculations:
/// - Sidechain carbon/sulfur on an Aliphatic residue (`Ala, Val, Leu, Ile, Met`): `1.0`
/// - Sidechain carbon on an Aromatic or Proline residue (`Phe, Tyr, Trp, Pro`): `0.85`
/// - Non-carbonyl sidechain carbon on a polar/charged residue (e.g. `CB, CG` methylene stem): `0.5`
/// - Backbone `CA`: `0.25`
/// - Polar `N, O`, carbonyl `C`, or charged functional carbons (`CZ` of Arg, `CG` of Asp, `CD` of Glu): `0.0`
pub fn intrinsic_aliphatic_weight(atom: &AtomRecord, res: &ResidueRecord) -> f32 {
    if !matches!(atom.element, Element::C | Element::S) {
        return 0.0;
    }
    let aname = std::str::from_utf8(&atom.atom_name).unwrap_or("").trim();
    if aname == "C" {
        return 0.0; // Backbone carbonyl carbon is partially positive/polar
    }
    if aname == "CA" {
        return 0.25;
    }

    if let Some(aa) = res.kind.amino_acid() {
        match aa.chemistry_class() {
            ChemistryClass::Aliphatic => 1.0,
            ChemistryClass::Aromatic => {
                // Exclude Tyr phenolic CZ adjacent to OH
                if aa == AminoAcid::Tyr && aname == "CZ" {
                    0.3
                } else {
                    0.85
                }
            }
            ChemistryClass::SpecialGlyPro => 0.85,
            ChemistryClass::PolarNeutral | ChemistryClass::Positive | ChemistryClass::Negative => {
                // Terminal functional carbons directly bonded to O/N carry partial charge
                if matches!(
                    (aa, aname),
                    (AminoAcid::Asp, "CG")
                        | (AminoAcid::Asn, "CG")
                        | (AminoAcid::Glu, "CD")
                        | (AminoAcid::Gln, "CD")
                        | (AminoAcid::Arg, "CZ")
                ) {
                    0.0
                } else {
                    0.50
                }
            }
        }
    } else {
        0.50
    }
}

/// Evaluates the normalized Laguerre et al. (1997) / UCSF ChimeraX `mlp` Fermi distance-decay function:
/// (1 + exp(-a * d0)) / (1 + exp(a * (d - d0)))
/// where d0 = `p.fermi_half_dist_a` (default 4.50 A) and a = `p.fermi_steepness_inv_a` (default 1.50 A^-1).
#[inline]
pub fn fermi_distance_kernel(dist_a: f32, p: &ContactParams) -> f32 {
    let num = 1.0 + (-p.fermi_steepness_inv_a * p.fermi_half_dist_a).exp();
    let den = 1.0 + (p.fermi_steepness_inv_a * (dist_a - p.fermi_half_dist_a)).exp();
    num / den
}

/// Computes the local 3D aliphatic/hydrophobic packing density score for every atom in `complex`.
///
/// Combines non-negative apolar carbon/sulfur weights [`intrinsic_aliphatic_weight`] (wj in [0, 1])
/// with the exact **UCSF ChimeraX / Laguerre et al. (1997) Fermi distance-decay kernel** [`fermi_distance_kernel`]
/// over all neighboring non-same-residue apolar atoms within `p.aliphatic_env_radius_a`:
pub fn compute_aliphatic_packing_scores(
    structure: &Structure,
    included_mask: &[bool],
    p: &ContactParams,
) -> Vec<f32> {
    let n_atoms = structure.atoms.len();
    let mut scores = vec![0.0_f32; n_atoms];
    let mut weights = vec![0.0_f32; n_atoms];

    let mut grid = SpatialGrid3D::new(p.aliphatic_env_radius_a);
    for (i, atom) in structure.atoms.iter().enumerate() {
        if !included_mask.get(i).copied().unwrap_or(false) {
            continue;
        }
        let res = &structure.residues[atom.residue_idx.0 as usize];
        let w = intrinsic_aliphatic_weight(atom, res);
        weights[i] = w;
        if w > 0.0 {
            grid.insert(i as u32, atom.pos_3d);
        }
    }

    for (i, atom) in structure.atoms.iter().enumerate() {
        if !included_mask.get(i).copied().unwrap_or(false) {
            continue;
        }
        let mut env_sum = weights[i];
        let res_i = atom.residue_idx;

        grid.query_radius(atom.pos_3d, p.aliphatic_env_radius_a, |j_u32, _pos_j, d2| {
            let j = j_u32 as usize;
            if structure.atoms[j].residue_idx == res_i {
                return;
            }
            let dist = d2.sqrt();
            env_sum += weights[j] * fermi_distance_kernel(dist, p);
        });

        scores[i] = env_sum;
    }

    scores
}
