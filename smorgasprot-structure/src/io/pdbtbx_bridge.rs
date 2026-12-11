//! Temporary `pdbtbx` parsing bridge (`feature = "pdbtbx-backend"`).
//!
//! ## Summary
//! Isolates all `pdbtbx` I/O calls into a single internal module so downstream crates
//! (`smorgasprot-core`) can drop `pdbtbx` immediately and this file can be deleted cleanly once
//! the native mmCIF and PDB parsers land.
//!
//! ## Considerations
//! - **Opinion-free**: Unlike `smorgasprot-core`'s historical ingest, this bridge retains *every*
//!   chain, residue, atom (including solvent, buffers, hydrogens, and alternate locations),
//!   deposited unit cell/space group, and explicit `pdbtbx` bonds.
//! - **Multi-model frames**: Model 0 defines the topology and Frame 0; subsequent models with a
//!   matching atom count are appended as additional [`Frame`]s.
//!
//! ## TODO
//! - Delete this module and remove the `pdbtbx-backend` feature once native `io::mmcif` and
//!   `io::pdb` parsers pass differential validation against it.

use std::collections::HashMap;

use glam::DVec3;

use crate::crystal::{CrystalInfo, SpaceGroup, SymmetryCode, UnitCell};
use crate::element::Element;
use crate::error::{Result, StructureError};
use crate::io::{ReadOptions, StructureFormat, structure_name};
use crate::model::{
    Atom, AtomIdx, BfactorKind, BondOrder, Chain, ChainIdx, ChainName, ConnectionKind,
    DepositedConnection, Frame, Residue, ResidueIdx, Structure,
};

/// Converts a `pdbtbx::Element` into our native [`Element`].
fn map_pdbtbx_element(el: pdbtbx::Element) -> Element {
    Element::from_atomic_number(el.atomic_number() as u8)
        .or_else(|| Element::from_symbol(el.symbol()))
        .unwrap_or(Element::Unknown)
}

/// Parses PDB or mmCIF text via `pdbtbx` into a lossless [`Structure`].
pub(crate) fn parse_via_pdbtbx(
    name: &str,
    text: &str,
    format: StructureFormat,
    options: &ReadOptions,
) -> Result<Structure> {
    // 1. Parse raw text using pdbtbx.
    let pdb_format = match format {
        StructureFormat::Pdb => pdbtbx::Format::Pdb,
        StructureFormat::Mmcif => pdbtbx::Format::Mmcif,
    };
    let (pdb, _errors) = pdbtbx::ReadOptions::default()
        .set_format(pdb_format)
        .read_raw(std::io::BufReader::new(text.as_bytes()))
        .map_err(|errs| StructureError::Backend {
            name: name.to_owned(),
            message: summarize_errors(&errs),
        })?;

    // 2. Build topology and frame 0 from the first model (retaining all atoms losslessly).
    let mut models = pdb.models();
    let first_model =
        models.next().ok_or_else(|| StructureError::EmptyStructure { name: name.to_owned() })?;

    let mut chains = Vec::new();
    let mut residues = Vec::new();
    let mut atoms = Vec::new();
    let mut coords = Vec::new();
    let mut b_factors = Vec::new();
    let mut occupancies = Vec::new();

    for chain in first_model.chains() {
        let chain_idx = ChainIdx(chains.len() as u32);
        let chain_res_start = residues.len() as u32;

        for res in chain.residues() {
            let res_idx = ResidueIdx(residues.len() as u32);
            let start_atom = atoms.len() as u32;
            let comp_id = res.name().unwrap_or("").trim().to_owned();

            for conf in res.conformers() {
                let alt_loc = conf
                    .alternative_location()
                    .and_then(|s| s.trim().chars().next());

                for atom in conf.atoms() {
                    let element = atom
                        .element()
                        .copied()
                        .map(map_pdbtbx_element)
                        .or_else(|| Element::from_symbol(atom.name().trim()))
                        .unwrap_or(Element::C);

                    atoms.push(Atom {
                        idx: AtomIdx(atoms.len() as u32),
                        residue_idx: res_idx,
                        chain_idx,
                        serial: atom.serial_number(),
                        name: atom.name().trim().to_owned(),
                        element,
                        alt_loc,
                        formal_charge: atom.charge().clamp(i8::MIN as isize, i8::MAX as isize) as i8,
                        is_hetatm: atom.hetero(),
                    });
                    coords.push(DVec3::new(atom.x(), atom.y(), atom.z()));
                    b_factors.push(atom.b_factor() as f32);
                    occupancies.push(atom.occupancy() as f32);
                }
            }

            let end_atom = atoms.len() as u32;
            if end_atom == start_atom {
                continue;
            }

            residues.push(Residue {
                idx: res_idx,
                chain_idx,
                entity_idx: None,
                auth_seq_id: res.serial_number() as i32,
                label_seq_id: None,
                ins_code: res.insertion_code().and_then(|s| s.trim().chars().next()),
                comp_id,
                atom_range: (start_atom, end_atom),
            });
        }

        let chain_res_end = residues.len() as u32;
        if chain_res_end > chain_res_start {
            chains.push(Chain {
                idx: chain_idx,
                auth_asym_id: ChainName::new(chain.id()),
                label_asym_id: None,
                residue_range: (chain_res_start, chain_res_end),
            });
        }
    }

    // 3. Extract crystallographic unit cell and space group if requested and present.
    let unit_cell = if options.sections.crystal {
        pdb.unit_cell.as_ref().map(|uc| {
            UnitCell::new(uc.a(), uc.b(), uc.c(), uc.alpha(), uc.beta(), uc.gamma())
        })
    } else {
        None
    };
    let space_group = if options.sections.crystal {
        pdb.symmetry.as_ref().map(|sym| SpaceGroup {
            hm_symbol: sym.herman_mauguin_symbol().to_owned(),
            it_number: Some(sym.index() as u16),
            hall_symbol: Some(sym.hall_symbol().to_owned()),
        })
    } else {
        None
    };
    let crystal = (unit_cell.is_some() || space_group.is_some()).then_some(CrystalInfo {
        unit_cell,
        space_group,
        scale: None,
        origx: None,
        ncs_ops: Vec::new(),
    });

    // 4. Assemble frame 0 plus any additional models up to `options.max_models`.
    let mut frames = Vec::new();
    if options.max_models != Some(0) {
        frames.push(Frame {
            model_num: first_model.serial_number() as i32,
            coords,
            b_factors,
            b_factor_kind: BfactorKind::IsotropicB,
            occupancies,
            unit_cell,
            time_ps: None,
        });
    }
    let atom_count = atoms.len();
    for model in models {
        if let Some(limit) = options.max_models
            && frames.len() >= limit
        {
            break;
        }
        let mut m_coords = Vec::with_capacity(atom_count);
        let mut m_bfactors = Vec::with_capacity(atom_count);
        let mut m_occ = Vec::with_capacity(atom_count);
        for atom in model.atoms() {
            m_coords.push(DVec3::new(atom.x(), atom.y(), atom.z()));
            m_bfactors.push(atom.b_factor() as f32);
            m_occ.push(atom.occupancy() as f32);
        }
        if m_coords.len() == atom_count {
            frames.push(Frame {
                model_num: model.serial_number() as i32,
                coords: m_coords,
                b_factors: m_bfactors,
                b_factor_kind: BfactorKind::IsotropicB,
                occupancies: m_occ,
                unit_cell,
                time_ps: None,
            });
        }
    }

    // 5. Translate explicit bonds parsed by pdbtbx into deposited connections if requested.
    let deposited_connections = if options.sections.connections {
        let serial_to_idx: HashMap<usize, AtomIdx> =
            atoms.iter().map(|a| (a.serial, a.idx)).collect();
        pdb.bonds()
            .filter_map(|(atom_a, atom_b, kind)| {
                let a = *serial_to_idx.get(&atom_a.serial_number())?;
                let b = *serial_to_idx.get(&atom_b.serial_number())?;
                let (conn_kind, order) = match kind {
                    pdbtbx::Bond::Disulfide => {
                        (ConnectionKind::Disulfide, Some(BondOrder::Single))
                    }
                    pdbtbx::Bond::Covalent => (ConnectionKind::Covalent, Some(BondOrder::Single)),
                    pdbtbx::Bond::Hydrogen => (ConnectionKind::Hydrogen, None),
                    other => (ConnectionKind::Other(format!("{other:?}")), None),
                };
                Some(DepositedConnection {
                    a,
                    b,
                    kind: conn_kind,
                    sym_a: SymmetryCode::IDENTITY,
                    sym_b: SymmetryCode::IDENTITY,
                    order,
                    dist_a: None,
                })
            })
            .collect()
    } else {
        Vec::new()
    };

    Ok(Structure {
        name: structure_name(name),
        chains,
        residues,
        atoms,
        frames,
        bonds: Vec::new(),
        deposited_connections,
        deposited_sec_struct: Vec::new(),
        entities: Vec::new(),
        crystal,
        assemblies: Vec::new(),
        inline_components: Vec::new(),
    })
}

/// Formats the leading lines of the first `pdbtbx` error plus a count of any remaining errors.
fn summarize_errors(errors: &[pdbtbx::PDBError]) -> String {
    const MAX_LINES: usize = 6;
    let Some(first) = errors.first() else {
        return "unknown parse error".to_owned();
    };
    let first = first.to_string();
    let mut summary: String = first.lines().take(MAX_LINES).collect::<Vec<_>>().join("\n");
    if first.lines().count() > MAX_LINES {
        summary.push_str("\n…");
    }
    if errors.len() > 1 {
        summary.push_str(&format!("\n(and {} more errors)", errors.len() - 1));
    }
    summary
}
