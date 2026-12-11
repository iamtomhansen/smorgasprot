//! Opinion-free geometric and topological edits on [`Structure`].
//!
//! ## Summary
//! Provides direct transformations ([`translate`], [`rotate`], [`transform`]) and structural
//! mutation entry points for modifying a [`Structure`] in memory while preserving dense-index
//! invariants.
//!
//! ## Considerations
//! Only mathematically and topologically pure edits belong here. Operations that require chemical
//! or biophysical opinions (rotamer libraries, implicit hydrogen placement, protonation rules, or
//! clash-resolving sidechain mutation) are intentionally excluded and belong in downstream crates.
//!
//! ## TODO
//! - Implement index-preserving topological edits (`retain_atoms`, `delete_atoms`, `merge`,
//!   `split_chains`, `insert_component` using CCD ideal coordinates) once the mutation invariant
//!   policy for derived bonds and frames is finalized.

use glam::{DMat4, DQuat, DVec3};

use crate::model::{AtomIdx, FrameIdx, Structure};

/// Translates all atom coordinates in `frame_idx` by `delta` (Å).
pub fn translate(structure: &mut Structure, frame_idx: FrameIdx, delta: DVec3) {
    for pos in &mut structure.frame_mut(frame_idx).coords {
        *pos += delta;
    }
}

/// Rotates all atom coordinates in `frame_idx` around `pivot` (Å) by `rotation`.
pub fn rotate(structure: &mut Structure, frame_idx: FrameIdx, pivot: DVec3, rotation: DQuat) {
    for pos in &mut structure.frame_mut(frame_idx).coords {
        *pos = pivot + rotation * (*pos - pivot);
    }
}

/// Applies an arbitrary affine transform `matrix` to all atom coordinates in `frame_idx`.
pub fn transform(structure: &mut Structure, frame_idx: FrameIdx, matrix: DMat4) {
    for pos in &mut structure.frame_mut(frame_idx).coords {
        *pos = matrix.transform_point3(*pos);
    }
}

/// Placeholder: retains only atoms for which `keep` returns true, compacting atom/residue/chain
/// ranges and remapping bond and connection indices.
pub fn retain_atoms(_structure: &mut Structure, _keep: impl FnMut(AtomIdx) -> bool) {
    todo!("Dense-index-preserving atom retention/deletion is TBD")
}

/// Placeholder: merges `other` into `target`, appending its chains, residues, atoms, and bonds.
pub fn merge(_target: &mut Structure, _other: &Structure) -> crate::error::Result<()> {
    Err(crate::error::StructureError::Unsupported {
        feature: "structure merging across single- and multi-frame structures is TBD".to_owned(),
    })
}
