//! Backbone torsion angles (φ, ψ, ω).
//! 
//! ## Summary
//! Helper module to compute torsion angles for atomic bonds and for amino acid backbones. For
//! proteins, the main function is [`assign_backbone_torsions`], which computes φ, ψ and ω for
//! every residue and safely handles missing atoms and terminal residues.
//! 
//! ## Considerations
//! Torsion angles are computed in degrees, where positive angles are right-handed rotations about
//! the bond axis. Because of the way that dihedral angles are defined, that axis goes from N-Cα
//! for φ, Cα-C for ψ, and C-N for ω.
//! 
//! ## TODO
//! - Sidechain torsions (χ1–χ6) for amino acids and ligands should live here.

use std::collections::HashSet;

use crate::geometry::dihedral_deg;
use crate::structure::{AtomIdx, AtomRecord, BackboneTorsions, ChainIdx, Structure};

/// Assigns backbone torsions to every residue; non-polypeptide residues are cleared.
pub fn assign_backbone_torsions(structure: &mut Structure) {
    let torsions = compute_backbone_torsions(structure);
    for (res, torsions) in structure.residues.iter_mut().zip(torsions) {
        res.bb_torsions = torsions;
    }
}

/// N, CA and C of one residue, as needed for its torsions and its neighbours'.
struct BackboneAtoms<'a> {
    polypeptide: bool,
    chain: ChainIdx,
    n: Option<&'a AtomRecord>,
    ca: Option<&'a AtomRecord>,
    c: Option<&'a AtomRecord>,
}

/// Per-residue backbone torsions. Neighbours count only across a C–N bond in the covalent bond
/// graph, so an angle spanning a chain break is `None`.
fn compute_backbone_torsions(structure: &Structure) -> Vec<BackboneTorsions> {
    let bonds: HashSet<(AtomIdx, AtomIdx)> =
        structure.bonds.iter().map(|b| (b.a.min(b.b), b.a.max(b.b))).collect();

    let residues: Vec<BackboneAtoms> = structure
        .residues
        .iter()
        .map(|res| BackboneAtoms {
            polypeptide: res.kind.is_polypeptide(),
            chain: res.chain_idx,
            n: structure.residue_atom(res.idx, "N"),
            ca: structure.residue_atom(res.idx, "CA"),
            c: structure.residue_atom(res.idx, "C"),
        })
        .collect();

    let peptide_bonded = |left: &BackboneAtoms, right: &BackboneAtoms| match (left.c, right.n) {
        (Some(c), Some(n)) => {
            left.polypeptide
                && right.polypeptide
                && left.chain == right.chain
                && bonds.contains(&(c.idx.min(n.idx), c.idx.max(n.idx)))
        }
        _ => false,
    };
    let pos = |atom: Option<&AtomRecord>| atom.map(|a| a.pos_3d);

    residues
        .iter()
        .enumerate()
        .map(|(i, curr)| {
            if !curr.polypeptide {
                return BackboneTorsions::default();
            }
            let prev = i.checked_sub(1).map(|j| &residues[j]).filter(|p| peptide_bonded(p, curr));
            let next = residues.get(i + 1).filter(|n| peptide_bonded(curr, n));

            BackboneTorsions {
                phi: prev.and_then(|p| {
                    dihedral_deg(pos(p.c)?, pos(curr.n)?, pos(curr.ca)?, pos(curr.c)?)
                }),
                psi: next.and_then(|n| {
                    dihedral_deg(pos(curr.n)?, pos(curr.ca)?, pos(curr.c)?, pos(n.n)?)
                }),
                omega: next.and_then(|n| {
                    dihedral_deg(pos(curr.ca)?, pos(curr.c)?, pos(n.n)?, pos(n.ca)?)
                }),
            }
        })
        .collect()
}
