//! Direct `.pdb` and `.cif` structure ingestion via `pdbtbx`.
//!
//! ## Summary
//! Uses `smorgasprot-structure` to parse a structure (a file, optionally gzipped, or bytes) and
//! load it into a [`Structure`] which is a rich data structure. Main entry point is
//! [`load_structure`] or for a data stream [`load_structure_from_bytes`].
//! 
//! ## Considerations
//! `Structure` is the in-memory model of a biochemical structure. gzip decompression is essential, as this is the
//! standard storage format for structure files in the PDB. Certain invariants are computed on load
//! (e.g. presence of solvent, hydrogens, or other atoms) as well as derived annotations (torsions,
//! secondary structure assignments). These can be computed on demand separately, but doing so
//! here avoids incomplete or inconsistent states.
//! 
//! Here, we are greedy with our data: load every chain, ensemble, piece of metadata, etc. because
//! memory should never be an issue for a single structure. It is easier for downstream analysis to
//! filter out e.g. solvent than to force a user to specify what to load and what not to load.
//! 
//! ## References
//! - Official format specifications: https://mmcif.wwpdb.org/pdbx-mmcif-home-page.html
//! 
//! ## TODO
//! - Load every MODEL rather than only the first (NMR ensembles, multi-state predictions), either
//!   ensemble-aware or with a user-facing choice of model.
//! - Element fallback: without an element column, `Element::from_symbol(atom_name)` reads `CA`,
//!   `CD`, `HG`, `NE` as Ca, Cd, Hg, Ne, and unmatched hydrogen names (e.g. `HA`) default to carbon,
//!   surviving the hydrogen filter. `has_metal` reads only the element column, so residue
//!   classification can disagree with per-atom elements.
//! - Alternate locations: confirm whether pdbtbx's `Residue::atoms()` yields every conformer. If
//!   so, all alt-locs load: `residue_atom` takes the first, geometric bonding may join A to B, and
//!   SASA counts both.
//! - `res_name: [u8; 3]` truncates 5-character CCD component IDs (and atom names beyond 4), so
//!   distinct components can collide.
//! - Do something with file metadata: in-file structure name, authors, date, etc.
//! - Do something about the ugly "Structure as RawStructure" -> Structure pattern here (new crate migration)

use std::collections::{HashMap, HashSet};
use std::path::Path;

use smorgasprot_structure::{
    ConnectionKind, Structure as RawStructure, decode_text, read_bytes,
};
pub use smorgasprot_structure::StructureFormat;

use crate::chemistry::amino_acids::{ElementExt, ResidueKind};
use crate::contacts::covalent::{BondParams, compute_bonds_geometric};
use crate::structure::dssp::{DsspParams, assign_secondary_structure};
use crate::structure::torsions::assign_backbone_torsions;
use crate::structure::{
    AtomIdx, AtomRecord, BackboneTorsions, Bond, BondKind, BondOrder, ChainIdx, ChainRecord,
    ResidueIdx, ResidueRecord, SecStruct, SidechainTorsions, Structure,
};

/// Decodes raw structure bytes (plain UTF-8 or gzipped) into UTF-8 text.
pub fn decode_structure_text(name: &str, bytes: &[u8]) -> Result<String, String> {
    decode_text(name, bytes).map_err(|e| e.to_string())
}

/// Reads a structure file then passes it into [`load_structure_from_bytes`] for parsing. Upon
/// loading, creates bond topology, computes torsions, and assigns secondary structure. Returns a
/// [`Structure`], or an error string if something goes wrong. `dssp` decides how/if secondary
/// structure is assigned.
pub fn load_structure(path: impl AsRef<Path>, dssp: &DsspParams) -> Result<Structure, String> {
    let path = path.as_ref();
    let bytes =
        std::fs::read(path).map_err(|e| format!("Failed to read {}: {e}", path.display()))?;
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default();
    load_structure_from_bytes(name, &bytes, dssp)
}

/// Loads all chains from an in-memory `.pdb`/`.cif` structure (optionally gzipped). Upon loading,
/// creates bond topology, computes torsions, and assigns secondary structure. Returns a
/// [`Structure`], or an error string if something goes wrong.
/// `name` is the file name: used to infer format and set default structure name.
/// `bytes` is the raw file bytes, optionally gzipped.
/// `dssp` decides how/if secondary structure is assigned.
pub fn load_structure_from_bytes(
    name: &str,
    bytes: &[u8],
    dssp: &DsspParams,
) -> Result<Structure, String> {
    // 1. Parse raw structure via `smorgasprot-structure` (opinion-free, lossless).
    let raw = read_bytes(name, bytes).map_err(|e| e.to_string())?;

    // 2. Convert the first frame into core's heavy-atom analysis `Structure`, tracking the
    //    raw-to-core atom index map for explicit connection translation.
    let (mut structure, raw_to_core) = build_structure(name, &raw)?;

    // 3. Bonds: geometry works for any file; explicit records are authoritative when present.
    let geometric = compute_bonds_geometric(&structure, &BondParams::default());
    let explicit = compute_bonds_explicit(&raw, &raw_to_core);
    structure.bonds = union_bonds(geometric, explicit);

    // 4. Derived per-residue annotations (torsions and secondary structure).
    assign_backbone_torsions(&mut structure);
    assign_secondary_structure(&mut structure, Some(&raw.deposited_sec_struct), dssp.mode);

    Ok(structure)
}

/// Converts the first frame of a parsed [`RawStructure`] into a [`Structure`], dropping solvent,
/// buffer components, and hydrogens, and any residue or chain left with no atoms. Returns the
/// built structure alongside a map from raw [`AtomIdx`] to core [`AtomIdx`].
fn build_structure(
    name: &str,
    raw: &RawStructure,
) -> Result<(Structure, HashMap<AtomIdx, AtomIdx>), String> {
    let frame = raw.first_frame().ok_or_else(|| format!("No models found in {name}"))?;

    let mut chains = Vec::new();
    let mut residues = Vec::new();
    let mut atoms = Vec::new();
    let mut raw_to_core = HashMap::with_capacity(raw.atoms.len());

    // Group raw chains by `auth_asym_id` in order of first appearance so non-polymer ligands/ions
    // (which mmCIF assigns distinct `label_asym_id`s) stay under their author chain in core.
    let mut auth_groups: Vec<(&str, Vec<ChainIdx>)> = Vec::new();
    for chain in &raw.chains {
        let auth = chain.auth_asym_id.as_str();
        if let Some((_, group)) = auth_groups.iter_mut().find(|(id, _)| *id == auth) {
            group.push(chain.idx);
        } else {
            auth_groups.push((auth, vec![chain.idx]));
        }
    }

    for (auth_id, raw_chain_idxs) in auth_groups {
        let chain_idx = ChainIdx(chains.len() as u32);
        let chain_res_start = residues.len() as u32;

        for raw_chain_idx in raw_chain_idxs {
            for res in raw.chain_residues(raw_chain_idx) {
                let res_atoms = raw.residue_atoms(res.idx);
                let has_metal = res_atoms.iter().any(|a| a.element.is_metal_ion());
                let kind = ResidueKind::classify(&res.comp_id, has_metal);
                if kind.is_solvent_or_buffer() {
                    continue;
                }

                let res_idx = ResidueIdx(residues.len() as u32);
                let start_atom = atoms.len() as u32;

                for atom in res_atoms {
                    if atom.element.is_hydrogen_atom() {
                        continue;
                    }

                    let raw_i = atom.idx.0 as usize;
                    let core_idx = AtomIdx(atoms.len() as u32);
                    raw_to_core.insert(atom.idx, core_idx);

                    atoms.push(AtomRecord {
                        idx: core_idx,
                        residue_idx: res_idx,
                        chain_idx,
                        atom_serial: atom.serial,
                        atom_name: padded_name(&atom.name),
                        element: atom.element,
                        vdw_radius_a: atom.element.vdw_radius_a(),
                        pos_3d: frame.coords[raw_i].as_vec3(),
                        b_factor: frame.b_factors[raw_i],
                        occupancy: frame.occupancies[raw_i],
                    });
                }

                let end_atom = atoms.len() as u32;
                if end_atom == start_atom {
                    continue;
                }

                residues.push(ResidueRecord {
                    idx: res_idx,
                    chain_idx,
                    kind,
                    seq_num: res.auth_seq_id,
                    ins_code: res.ins_code.unwrap_or(' '),
                    res_name: padded_name(&res.comp_id),
                    sec_struct: SecStruct::Loop,
                    bb_torsions: BackboneTorsions::default(),
                    sc_torsions: SidechainTorsions::default(),
                    atom_range: (start_atom, end_atom),
                });
            }
        }

        let chain_res_end = residues.len() as u32;
        if chain_res_end > chain_res_start {
            chains.push(ChainRecord {
                idx: chain_idx,
                chain_id: smorgasprot_structure::ChainName::new(auth_id),
                residue_range: (chain_res_start, chain_res_end),
            });
        }
    }

    if residues.is_empty() {
        return Err(format!("No protein or ligand residues found in {name}"));
    }

    Ok((
        Structure {
            name: raw.name.clone(),
            chains,
            residues,
            atoms,
            bonds: Vec::new(),
        },
        raw_to_core,
    ))
}

/// Encodes a name as a fixed-width, space-padded byte array, truncating past `N` bytes.
fn padded_name<const N: usize>(name: &str) -> [u8; N] {
    let mut result = [b' '; N];
    for (dst, src) in result.iter_mut().zip(name.trim().bytes()) {
        *dst = src;
    }
    result
}

/// Translates intra-ASU deposited covalent/disulfide connections from [`RawStructure`] into core
/// [`Bond`]s.
fn compute_bonds_explicit(
    raw: &RawStructure,
    raw_to_core: &HashMap<AtomIdx, AtomIdx>,
) -> Vec<Bond> {
    raw.deposited_connections
        .iter()
        .filter(|conn| conn.sym_a.is_identity() && conn.sym_b.is_identity())
        .filter_map(|conn| {
            let kind = match conn.kind {
                ConnectionKind::Disulfide => BondKind::Disulfide,
                ref k if k.is_covalent() => BondKind::Other,
                _ => return None,
            };
            let a = *raw_to_core.get(&conn.a)?;
            let b = *raw_to_core.get(&conn.b)?;
            Some(Bond { a, b, kind, order: conn.order.unwrap_or(BondOrder::Single) })
        })
        .collect()
}

/// Unions explicit and computed bond lists, deduplicating by atom pair (`geometric`'s entry wins
/// on conflict).
fn union_bonds(geometric: Vec<Bond>, explicit: Vec<Bond>) -> Vec<Bond> {
    let mut seen: HashSet<(AtomIdx, AtomIdx)> =
        geometric.iter().map(|b| (b.a.min(b.b), b.a.max(b.b))).collect();
    let mut bonds = geometric;
    for bond in explicit {
        if seen.insert((bond.a.min(bond.b), bond.a.max(bond.b))) {
            bonds.push(bond);
        }
    }
    bonds
}
