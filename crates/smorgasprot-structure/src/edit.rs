//! Opinion-free geometric transforms, rigid-body alignment, and index-preserving topological edits
//! on [`Structure`].
//!
//! ## Summary
//! Provides mathematically and topologically pure mutations on [`Structure`] while strictly
//! preserving dense-index invariants across chains, residues, atoms, frames, bonds, and
//! connections:
//! - **Whole-frame & subset transforms**: [`translate`], [`rotate`], [`transform`],
//!   [`translate_atoms`], [`rotate_atoms`], [`transform_atoms`], [`center_of_geometry`].
//! - **Rigid-body alignment & plane orientation ([`align`])**: Kabsch–Umeyama superimposition
//!   ([`kabsch_transform`], [`superimpose_atoms`], [`rmsd`]), exact local-frame snapping
//!   ([`align_frame_transform`]), minimal-angle plane coplanarity ([`make_coplanar_transform`]),
//!   and Euclidean geometry helpers ([`plane_normal`], [`bond_angle`], [`dihedral_angle`],
//!   [`rotate_around_axis`]).
//! - **Topological subsetting & scene composition**: [`retain_atoms`], [`delete_atoms`],
//!   [`extract_atoms`], [`split_chains`], [`merge`], and [`merge_with`].
//!
//! ## Considerations
//! - **No biophysical opinions**: Edits never reject steric clashes, overlapping coordinates, or
//!   non-standard valence states—intermediate poses (e.g. during GUI docking setup or MD system
//!   assembly) are always permitted.
//! - **Dense-index integrity**: Every topological edit guarantees contiguous `Chain → Residue →
//!   Atom` ranges, matching `Frame` vector lengths across all frames, and remapped `Bond` /
//!   `DepositedConnection` indices (dropping edges whose endpoints were removed).
//!
//! ## TODO
//! - Add `insert_component` helper using CCD ideal 3D coordinates (`feature = "ccd"`).

pub mod align;

use std::collections::{HashMap, HashSet};

use glam::{DMat4, DQuat, DVec3};

use crate::error::{Result, StructureError};
use crate::model::{
    Atom, AtomIdx, Bond, Chain, ChainIdx, ChainName, DepositedConnection, DepositedSecStruct,
    EntityIdx, Frame, FrameIdx, Residue, ResidueIdx, Structure,
};

pub use align::{
    AlignmentResult, align_frame_transform, bond_angle, dihedral_angle, kabsch_transform,
    make_coplanar_transform, plane_normal, rmsd, rotate_around_axis, superimpose_atoms,
};

// --- Whole-Frame & Subset Geometric Transforms --------------------------------------------------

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

/// Translates only the specified `atoms` in `frame_idx` by `delta` (Å).
pub fn translate_atoms(
    structure: &mut Structure,
    frame_idx: FrameIdx,
    atoms: impl IntoIterator<Item = AtomIdx>,
    delta: DVec3,
) {
    let coords = &mut structure.frame_mut(frame_idx).coords;
    for idx in atoms {
        coords[idx.0 as usize] += delta;
    }
}

/// Rotates only the specified `atoms` in `frame_idx` around `pivot` (Å) by `rotation`.
pub fn rotate_atoms(
    structure: &mut Structure,
    frame_idx: FrameIdx,
    atoms: impl IntoIterator<Item = AtomIdx>,
    pivot: DVec3,
    rotation: DQuat,
) {
    let coords = &mut structure.frame_mut(frame_idx).coords;
    for idx in atoms {
        let p = &mut coords[idx.0 as usize];
        *p = pivot + rotation * (*p - pivot);
    }
}

/// Applies an arbitrary affine transform `matrix` to only the specified `atoms` in `frame_idx`.
pub fn transform_atoms(
    structure: &mut Structure,
    frame_idx: FrameIdx,
    atoms: impl IntoIterator<Item = AtomIdx>,
    matrix: DMat4,
) {
    let coords = &mut structure.frame_mut(frame_idx).coords;
    for idx in atoms {
        let p = &mut coords[idx.0 as usize];
        *p = matrix.transform_point3(*p);
    }
}

/// Returns the unweighted geometric centroid (Å) of `atoms` in `frame_idx`, or `None` if `atoms`
/// is empty.
pub fn center_of_geometry(
    structure: &Structure,
    frame_idx: FrameIdx,
    atoms: impl IntoIterator<Item = AtomIdx>,
) -> Option<DVec3> {
    let coords = &structure.frame(frame_idx).coords;
    let mut sum = DVec3::ZERO;
    let mut count = 0usize;
    for idx in atoms {
        sum += coords[idx.0 as usize];
        count += 1;
    }
    (count > 0).then(|| sum / count as f64)
}

/// Returns all [`AtomIdx`] handles belonging to `chain_idx` (useful as a subset for
/// [`transform_atoms`] or [`superimpose_atoms`]).
pub fn chain_atom_indices(structure: &Structure, chain_idx: ChainIdx) -> Vec<AtomIdx> {
    let (start, end) = structure.chain(chain_idx).atom_range(structure);
    (start..end).map(AtomIdx).collect()
}

// --- Index-Preserving Topological Filtering & Extraction ----------------------------------------

/// Non-destructively extracts a new [`Structure`] containing only atoms for which `keep` returns
/// `true`, compacting chain/residue/atom ranges, slicing all coordinate frames, and remapping
/// bonds and deposited connections.
pub fn extract_atoms(
    structure: &Structure,
    mut keep: impl FnMut(&Atom, &Residue, &Chain) -> bool,
) -> Structure {
    // 1. Evaluate predicate across every atom in `Chain → Residue → Atom` order.
    let mut keep_mask = vec![false; structure.atoms.len()];
    for chain in &structure.chains {
        for res in structure.chain_residues(chain.idx) {
            for atom in structure.residue_atoms(res.idx) {
                if keep(atom, res, chain) {
                    keep_mask[atom.idx.0 as usize] = true;
                }
            }
        }
    }
    extract_by_mask(structure, &keep_mask, structure.name.clone())
}

/// Retains in-place only atoms for which `keep` returns `true`, compacting all dense indices,
/// coordinate frames, bonds, and deposited connections.
pub fn retain_atoms(
    structure: &mut Structure,
    keep: impl FnMut(&Atom, &Residue, &Chain) -> bool,
) {
    *structure = extract_atoms(structure, keep);
}

/// Deletes the specified `atoms` in-place, compacting all dense indices, coordinate frames, bonds,
/// and deposited connections.
pub fn delete_atoms(structure: &mut Structure, remove: impl IntoIterator<Item = AtomIdx>) {
    let mut keep_mask = vec![true; structure.atoms.len()];
    for idx in remove {
        if let Some(slot) = keep_mask.get_mut(idx.0 as usize) {
            *slot = false;
        }
    }
    *structure = extract_by_mask(structure, &keep_mask, structure.name.clone());
}

/// Splits `structure` into one standalone [`Structure`] per [`Chain`], preserving all coordinate
/// frames, intra-chain bonds, and connections.
pub fn split_chains(structure: &Structure) -> Vec<Structure> {
    structure
        .chains
        .iter()
        .map(|chain| {
            let mut mask = vec![false; structure.atoms.len()];
            let (start, end) = chain.atom_range(structure);
            for slot in &mut mask[start as usize..end as usize] {
                *slot = true;
            }
            let name = format!("{}_{}", structure.name, chain.auth_asym_id);
            extract_by_mask(structure, &mask, name)
        })
        .collect()
}

/// Compacts `structure` using a per-atom boolean mask while upholding every dense-index invariant.
fn extract_by_mask(structure: &Structure, keep_mask: &[bool], name: String) -> Structure {
    let mut new_chains = Vec::new();
    let mut new_residues = Vec::new();
    let mut new_atoms = Vec::new();
    let mut atom_remap: Vec<Option<AtomIdx>> = vec![None; structure.atoms.len()];
    let mut kept_auth_chains: HashSet<ChainName> = HashSet::new();

    // 1. Rebuild contiguous chains, residues, and atoms.
    for src_chain in &structure.chains {
        let res_start_new = new_residues.len() as u32;
        let chain_idx_new = ChainIdx(new_chains.len() as u32);

        for src_res in structure.chain_residues(src_chain.idx) {
            let atom_start_new = new_atoms.len() as u32;
            let res_idx_new = ResidueIdx(new_residues.len() as u32);

            for src_atom in structure.residue_atoms(src_res.idx) {
                let old_i = src_atom.idx.0 as usize;
                if !keep_mask[old_i] {
                    continue;
                }
                let new_idx = AtomIdx(new_atoms.len() as u32);
                atom_remap[old_i] = Some(new_idx);
                new_atoms.push(Atom {
                    idx: new_idx,
                    residue_idx: res_idx_new,
                    chain_idx: chain_idx_new,
                    serial: src_atom.serial,
                    name: src_atom.name.clone(),
                    element: src_atom.element,
                    alt_loc: src_atom.alt_loc,
                    formal_charge: src_atom.formal_charge,
                    is_hetatm: src_atom.is_hetatm,
                });
            }

            let atom_end_new = new_atoms.len() as u32;
            if atom_end_new > atom_start_new {
                new_residues.push(Residue {
                    idx: res_idx_new,
                    chain_idx: chain_idx_new,
                    entity_idx: src_res.entity_idx,
                    auth_seq_id: src_res.auth_seq_id,
                    label_seq_id: src_res.label_seq_id,
                    ins_code: src_res.ins_code,
                    comp_id: src_res.comp_id.clone(),
                    atom_range: (atom_start_new, atom_end_new),
                });
            }
        }

        let res_end_new = new_residues.len() as u32;
        if res_end_new > res_start_new {
            kept_auth_chains.insert(src_chain.auth_asym_id.clone());
            new_chains.push(Chain {
                idx: chain_idx_new,
                auth_asym_id: src_chain.auth_asym_id.clone(),
                label_asym_id: src_chain.label_asym_id.clone(),
                residue_range: (res_start_new, res_end_new),
            });
        }
    }

    // 2. Slice every coordinate frame using the kept atom indices.
    let new_frames: Vec<Frame> = structure
        .frames
        .iter()
        .map(|src| {
            let mut coords = Vec::with_capacity(new_atoms.len());
            let mut b_factors = Vec::with_capacity(new_atoms.len());
            let mut occupancies = Vec::with_capacity(new_atoms.len());
            for (old_i, &kept) in keep_mask.iter().enumerate() {
                if kept {
                    coords.push(src.coords[old_i]);
                    b_factors.push(src.b_factors[old_i]);
                    occupancies.push(src.occupancies[old_i]);
                }
            }
            Frame {
                model_num: src.model_num,
                coords,
                b_factors,
                b_factor_kind: src.b_factor_kind,
                occupancies,
                unit_cell: src.unit_cell,
                time_ps: src.time_ps,
            }
        })
        .collect();

    // 3. Remap bonds and deposited connections, dropping any whose endpoint was deleted.
    let new_bonds: Vec<Bond> = structure
        .bonds
        .iter()
        .filter_map(|bond| {
            let a = atom_remap[bond.a.0 as usize]?;
            let b = atom_remap[bond.b.0 as usize]?;
            Some(Bond::periodic(a, b, bond.sym_b, bond.order, bond.origin))
        })
        .collect();

    let new_conns: Vec<DepositedConnection> = structure
        .deposited_connections
        .iter()
        .filter_map(|conn| {
            let a = atom_remap[conn.a.0 as usize]?;
            let b = atom_remap[conn.b.0 as usize]?;
            Some(DepositedConnection {
                a,
                b,
                kind: conn.kind.clone(),
                sym_a: conn.sym_a,
                sym_b: conn.sym_b,
                order: conn.order,
                dist_a: conn.dist_a,
            })
        })
        .collect();

    let new_sec_struct: Vec<DepositedSecStruct> = structure
        .deposited_sec_struct
        .iter()
        .filter(|ss| kept_auth_chains.contains(&ss.chain_id))
        .cloned()
        .collect();

    Structure {
        name,
        chains: new_chains,
        residues: new_residues,
        atoms: new_atoms,
        frames: new_frames,
        bonds: new_bonds,
        deposited_connections: new_conns,
        deposited_sec_struct: new_sec_struct,
        entities: structure.entities.clone(),
        crystal: structure.crystal.clone(),
        assemblies: structure.assemblies.clone(),
        inline_components: structure.inline_components.clone(),
    }
}

// --- Scene Composition (`merge` / `merge_with`) -------------------------------------------------

/// Options controlling how [`merge_with`] combines `other` into `target`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct MergeOptions {
    /// Automatically rename `other`'s chain IDs (`"A"` → `"A_2"`, etc.) if they collide with
    /// existing chain IDs in `target`. Default: `true`.
    pub rename_colliding_chains: bool,
    /// When one structure has 1 frame and the other has `N > 1` frames, broadcast the single frame
    /// across all `N` frames (e.g. adding a static ligand to an ensemble). Default: `true`.
    pub broadcast_single_frame: bool,
    /// Assign sequential 1-based `Atom::serial` numbers to appended atoms continuing past
    /// `target`'s highest serial. Default: `true`.
    pub renumber_serials: bool,
}

impl Default for MergeOptions {
    fn default() -> Self {
        Self {
            rename_colliding_chains: true,
            broadcast_single_frame: true,
            renumber_serials: true,
        }
    }
}

/// Summary returned by [`merge`] / [`merge_with`] identifying where `other` was placed in `target`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MergeReport {
    /// Contiguous `[start, end)` range of `other`'s appended atoms in `target.atoms`.
    pub atom_range: (u32, u32),
    /// Contiguous `[start, end)` range of `other`'s appended residues in `target.residues`.
    pub residue_range: (u32, u32),
    /// Contiguous `[start, end)` range of `other`'s appended chains in `target.chains`.
    pub chain_range: (u32, u32),
    /// Any `(original, renamed)` `auth_asym_id` pairs renamed to avoid chain-ID collisions.
    pub renamed_auth_chains: Vec<(ChainName, ChainName)>,
}

impl MergeReport {
    /// Iterator over the [`AtomIdx`] handles of all atoms just appended from `other`.
    pub fn atom_indices(&self) -> impl Iterator<Item = AtomIdx> {
        (self.atom_range.0..self.atom_range.1).map(AtomIdx)
    }
}

/// Appends `other` into `target` using default [`MergeOptions`], remapping all dense indices,
/// coordinate frames, bonds, connections, and inline components.
///
/// Overlapping coordinates between `target` and `other` are permitted without restriction so
/// callers can compose arbitrary intermediate scenes for docking or MD setup.
pub fn merge(target: &mut Structure, other: &Structure) -> Result<MergeReport> {
    merge_with(target, other, &MergeOptions::default())
}

/// Appends `other` into `target` according to `options`.
pub fn merge_with(
    target: &mut Structure,
    other: &Structure,
    options: &MergeOptions,
) -> Result<MergeReport> {
    let target_was_empty = target.atoms.is_empty() && target.frames.is_empty();

    // 1. Validate and harmonize frame counts before mutating `target`.
    let target_nframes = target.frames.len();
    let other_nframes = other.frames.len();
    let out_nframes = if target_was_empty {
        other_nframes
    } else if other.atoms.is_empty() && other_nframes == 0 {
        target_nframes
    } else if target_nframes == other_nframes {
        target_nframes
    } else if options.broadcast_single_frame && (target_nframes == 1 || other_nframes == 1) {
        target_nframes.max(other_nframes)
    } else {
        return Err(StructureError::InvalidValue {
            name: target.name.clone(),
            category: "edit".to_owned(),
            field: "frame_count".to_owned(),
            value: format!(
                "cannot merge {} frame(s) from '{}' into {} frame(s) in '{}'",
                other_nframes, other.name, target_nframes, target.name
            ),
            span: None,
        });
    };

    // Expand `target.frames` if `target` was empty or needs single-frame broadcasting.
    if target_was_empty {
        target.frames = other
            .frames
            .iter()
            .map(|f| Frame {
                model_num: f.model_num,
                coords: Vec::new(),
                b_factors: Vec::new(),
                b_factor_kind: f.b_factor_kind,
                occupancies: Vec::new(),
                unit_cell: f.unit_cell,
                time_ps: f.time_ps,
            })
            .collect();
        if target.crystal.is_none() {
            target.crystal = other.crystal.clone();
        }
    } else if target_nframes == 1 && out_nframes > 1 {
        let template = target.frames[0].clone();
        target.frames.reserve(out_nframes - 1);
        for f_idx in 1..out_nframes {
            let mut cloned = template.clone();
            cloned.model_num = other.frames[f_idx].model_num;
            cloned.time_ps = other.frames[f_idx].time_ps;
            target.frames.push(cloned);
        }
    }

    let atom_offset = target.atoms.len() as u32;
    let res_offset = target.residues.len() as u32;
    let chain_offset = target.chains.len() as u32;
    let entity_offset = target.entities.len() as u32;

    // 2. Append entities.
    target.entities.extend(other.entities.iter().cloned());

    // 3. Track existing chain names for optional collision-free renaming.
    let mut used_auth: HashSet<String> =
        target.chains.iter().map(|c| c.auth_asym_id.as_str().to_owned()).collect();
    let mut used_label: HashSet<String> = target
        .chains
        .iter()
        .filter_map(|c| c.label_asym_id.as_ref().map(|l| l.as_str().to_owned()))
        .collect();
    let mut auth_rename_map: HashMap<ChainName, ChainName> = HashMap::new();
    let mut renamed_auth_chains = Vec::new();

    for src_chain in &other.chains {
        let new_chain_idx = ChainIdx(chain_offset + src_chain.idx.0);
        let auth_asym_id = if options.rename_colliding_chains {
            let allocated = allocate_unique_chain_name(src_chain.auth_asym_id.as_str(), &mut used_auth);
            if allocated != src_chain.auth_asym_id {
                auth_rename_map.insert(src_chain.auth_asym_id.clone(), allocated.clone());
                renamed_auth_chains.push((src_chain.auth_asym_id.clone(), allocated.clone()));
            }
            allocated
        } else {
            used_auth.insert(src_chain.auth_asym_id.as_str().to_owned());
            src_chain.auth_asym_id.clone()
        };

        let label_asym_id = src_chain.label_asym_id.as_ref().map(|label| {
            if options.rename_colliding_chains {
                allocate_unique_chain_name(label.as_str(), &mut used_label)
            } else {
                used_label.insert(label.as_str().to_owned());
                label.clone()
            }
        });

        target.chains.push(Chain {
            idx: new_chain_idx,
            auth_asym_id,
            label_asym_id,
            residue_range: (
                res_offset + src_chain.residue_range.0,
                res_offset + src_chain.residue_range.1,
            ),
        });
    }

    // 4. Append residues with offset chain, entity, and atom ranges.
    target.residues.reserve(other.residues.len());
    for src_res in &other.residues {
        target.residues.push(Residue {
            idx: ResidueIdx(res_offset + src_res.idx.0),
            chain_idx: ChainIdx(chain_offset + src_res.chain_idx.0),
            entity_idx: src_res.entity_idx.map(|e| EntityIdx(entity_offset + e.0)),
            auth_seq_id: src_res.auth_seq_id,
            label_seq_id: src_res.label_seq_id,
            ins_code: src_res.ins_code,
            comp_id: src_res.comp_id.clone(),
            atom_range: (
                atom_offset + src_res.atom_range.0,
                atom_offset + src_res.atom_range.1,
            ),
        });
    }

    // 5. Append atoms with offset indices and optional sequential serial renumbering.
    let mut next_serial = target.atoms.iter().map(|a| a.serial).max().unwrap_or(0) + 1;
    target.atoms.reserve(other.atoms.len());
    for src_atom in &other.atoms {
        let serial = if options.renumber_serials {
            let s = next_serial;
            next_serial += 1;
            s
        } else {
            src_atom.serial
        };
        target.atoms.push(Atom {
            idx: AtomIdx(atom_offset + src_atom.idx.0),
            residue_idx: ResidueIdx(res_offset + src_atom.residue_idx.0),
            chain_idx: ChainIdx(chain_offset + src_atom.chain_idx.0),
            serial,
            name: src_atom.name.clone(),
            element: src_atom.element,
            alt_loc: src_atom.alt_loc,
            formal_charge: src_atom.formal_charge,
            is_hetatm: src_atom.is_hetatm,
        });
    }

    // 6. Append coordinate frames (broadcasting `other.frames[0]` when `other_nframes == 1`).
    if other_nframes > 0 {
        for (f_idx, dst_frame) in target.frames.iter_mut().enumerate() {
            let src_frame = if other_nframes == 1 { &other.frames[0] } else { &other.frames[f_idx] };
            dst_frame.coords.extend_from_slice(&src_frame.coords);
            dst_frame.b_factors.extend_from_slice(&src_frame.b_factors);
            dst_frame.occupancies.extend_from_slice(&src_frame.occupancies);
        }
    }

    // 7. Append remapped bonds, deposited connections, secondary structure, and inline components.
    target.bonds.reserve(other.bonds.len());
    for bond in &other.bonds {
        target.bonds.push(Bond::periodic(
            AtomIdx(atom_offset + bond.a.0),
            AtomIdx(atom_offset + bond.b.0),
            bond.sym_b,
            bond.order,
            bond.origin,
        ));
    }

    target.deposited_connections.reserve(other.deposited_connections.len());
    for conn in &other.deposited_connections {
        target.deposited_connections.push(DepositedConnection {
            a: AtomIdx(atom_offset + conn.a.0),
            b: AtomIdx(atom_offset + conn.b.0),
            kind: conn.kind.clone(),
            sym_a: conn.sym_a,
            sym_b: conn.sym_b,
            order: conn.order,
            dist_a: conn.dist_a,
        });
    }

    for ss in &other.deposited_sec_struct {
        let chain_id = auth_rename_map.get(&ss.chain_id).unwrap_or(&ss.chain_id).clone();
        target.deposited_sec_struct.push(DepositedSecStruct {
            chain_id,
            start_seq: ss.start_seq,
            end_seq: ss.end_seq,
            kind: ss.kind,
        });
    }

    for (comp_id, block) in &other.inline_components {
        if let Some(existing) = target.inline_components.iter_mut().find(|(k, _)| k == comp_id) {
            existing.1 = block.clone();
        } else {
            target.inline_components.push((comp_id.clone(), block.clone()));
        }
    }

    Ok(MergeReport {
        atom_range: (atom_offset, target.atoms.len() as u32),
        residue_range: (res_offset, target.residues.len() as u32),
        chain_range: (chain_offset, target.chains.len() as u32),
        renamed_auth_chains,
    })
}

/// Returns `base` if unused, otherwise `"{base}_2"`, `"{base}_3"`, etc.
fn allocate_unique_chain_name(base: &str, used: &mut HashSet<String>) -> ChainName {
    if used.insert(base.to_owned()) {
        return ChainName::new(base);
    }
    for suffix in 2usize.. {
        let candidate = format!("{base}_{suffix}");
        if used.insert(candidate.clone()) {
            return ChainName::new(candidate);
        }
    }
    unreachable!()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{StructureFormat, read_str};
    use crate::model::{BondOrder, BondOrigin};

    const MINI_CIF: &str = "\
data_mini
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM   1 N  N  . ALA A 1 1 ? 0.0 0.0 0.0 1.0 10.0 1 A 1
ATOM   2 C  CA . ALA A 1 1 ? 1.5 0.0 0.0 1.0 10.0 1 A 1
ATOM   3 C  C  . ALA A 1 1 ? 2.5 1.0 0.0 1.0 10.0 1 A 1
HETATM 4 C  C1 . LIG B 2 . ? 5.0 0.0 0.0 1.0 12.0 10 B 1
HETATM 5 O  O1 . LIG B 2 . ? 6.2 0.0 0.0 1.0 12.0 10 B 1
HETATM 6 O  O  . HOH C 3 . ? 9.0 9.0 9.0 1.0 20.0 99 C 1
";

    fn check_invariants(s: &Structure) {
        for (ci, chain) in s.chains.iter().enumerate() {
            assert_eq!(chain.idx.0 as usize, ci);
            assert!(chain.residue_range.0 < chain.residue_range.1);
            for ri in chain.residue_range.0..chain.residue_range.1 {
                let res = &s.residues[ri as usize];
                assert_eq!(res.idx.0, ri);
                assert_eq!(res.chain_idx, chain.idx);
                assert!(res.atom_range.0 < res.atom_range.1);
                for ai in res.atom_range.0..res.atom_range.1 {
                    let atom = &s.atoms[ai as usize];
                    assert_eq!(atom.idx.0, ai);
                    assert_eq!(atom.residue_idx, res.idx);
                    assert_eq!(atom.chain_idx, chain.idx);
                }
            }
        }
        for frame in &s.frames {
            assert_eq!(frame.coords.len(), s.atoms.len());
            assert_eq!(frame.b_factors.len(), s.atoms.len());
            assert_eq!(frame.occupancies.len(), s.atoms.len());
        }
        for bond in &s.bonds {
            assert!((bond.a.0 as usize) < s.atoms.len());
            assert!((bond.b.0 as usize) < s.atoms.len());
        }
    }

    #[test]
    fn retain_delete_extract_and_split_preserve_all_invariants() {
        let mut s = read_str("mini.cif", MINI_CIF, StructureFormat::Mmcif).unwrap();
        s.bonds.push(Bond::new(AtomIdx(0), AtomIdx(1), BondOrder::Single, BondOrigin::Explicit));
        s.bonds.push(Bond::new(AtomIdx(3), AtomIdx(4), BondOrder::Double, BondOrigin::Explicit));
        s.bonds.push(Bond::new(AtomIdx(4), AtomIdx(5), BondOrder::Single, BondOrigin::Explicit));

        // Non-destructive extract of ligand only.
        let lig = extract_atoms(&s, |_a, res, _c| res.comp_id == "LIG");
        check_invariants(&lig);
        assert_eq!(lig.atoms.len(), 2);
        assert_eq!(lig.chains.len(), 1);
        assert_eq!(lig.bonds.len(), 1);
        assert_eq!(lig.bonds[0].a, AtomIdx(0));
        assert_eq!(lig.bonds[0].b, AtomIdx(1));
        assert_eq!(lig.bonds[0].order, BondOrder::Double);

        // In-place removal of solvent (HOH): bond (4, 5) must be dropped cleanly.
        retain_atoms(&mut s, |_a, res, _c| res.comp_id != "HOH");
        check_invariants(&s);
        assert_eq!(s.atoms.len(), 5);
        assert_eq!(s.chains.len(), 2);
        assert_eq!(s.bonds.len(), 2);

        // Split into per-chain structures.
        let parts = split_chains(&s);
        assert_eq!(parts.len(), 2);
        check_invariants(&parts[0]);
        check_invariants(&parts[1]);
        assert_eq!(parts[0].atoms.len(), 3);
        assert_eq!(parts[1].atoms.len(), 2);

        // Delete a specific atom inside ALA (`CA`, index 1): drops bond (0, 1).
        delete_atoms(&mut s, [AtomIdx(1)]);
        check_invariants(&s);
        assert_eq!(s.atoms.len(), 4);
        assert_eq!(s.bonds.len(), 1);
        assert_eq!(s.bonds[0].a, AtomIdx(2));
        assert_eq!(s.bonds[0].b, AtomIdx(3));
    }

    #[test]
    fn merge_composes_scene_renames_chains_and_allows_overlapping_poses() {
        let mut receptor = read_str("rec.cif", MINI_CIF, StructureFormat::Mmcif).unwrap();
        let ligand = extract_atoms(&receptor, |_a, res, _c| res.comp_id == "LIG");
        retain_atoms(&mut receptor, |_a, res, _c| res.comp_id == "ALA");
        receptor
            .bonds
            .push(Bond::new(AtomIdx(0), AtomIdx(1), BondOrder::Single, BondOrigin::Explicit));

        // Put a second copy of receptor at the EXACT same coordinates (clashes allowed!) and a
        // ligand into an empty scene.
        let mut scene = Structure::default();
        let r1 = merge(&mut scene, &receptor).unwrap();
        let r2 = merge(&mut scene, &receptor).unwrap();
        let r3 = merge(&mut scene, &ligand).unwrap();

        check_invariants(&scene);
        assert_eq!(r1.atom_range, (0, 3));
        assert_eq!(r2.atom_range, (3, 6));
        assert_eq!(r3.atom_range, (6, 8));
        assert_eq!(r2.renamed_auth_chains, vec![(ChainName::new("A"), ChainName::new("A_2"))]);
        assert_eq!(scene.atoms.len(), 8);
        assert_eq!(scene.bonds.len(), 2);
        // Overlapping coordinates are preserved verbatim.
        assert_eq!(
            scene.position(FrameIdx(0), AtomIdx(0)),
            scene.position(FrameIdx(0), AtomIdx(3))
        );

        // Translate only the ligand subset in-place without moving the receptors.
        translate_atoms(&mut scene, FrameIdx(0), r3.atom_indices(), DVec3::new(0.0, 0.0, 10.0));
        assert_eq!(scene.position(FrameIdx(0), AtomIdx(6)).z, 10.0);
        assert_eq!(scene.position(FrameIdx(0), AtomIdx(0)).z, 0.0);
    }

    #[test]
    fn merge_broadcasts_static_ligand_across_multi_frame_ensemble() {
        let mut ensemble = read_str("rec.cif", MINI_CIF, StructureFormat::Mmcif).unwrap();
        let mut frame2 = ensemble.frames[0].clone();
        frame2.model_num = 2;
        ensemble.frames.push(frame2);

        let ligand = extract_atoms(&ensemble, |_a, res, _c| res.comp_id == "LIG");
        let mut static_lig = ligand;
        static_lig.frames.truncate(1); // 1-frame ligand merged into 2-frame ensemble.

        let report = merge(&mut ensemble, &static_lig).unwrap();
        check_invariants(&ensemble);
        assert_eq!(ensemble.frames.len(), 2);
        assert_eq!(report.atom_range, (6, 8));
    }
}
