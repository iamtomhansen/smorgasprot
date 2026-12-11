//! Special-position detection, unit-cell expansion, biological assembly reconstruction, and
//! opt-in cross-symmetry partner views.
//!
//! ## Summary
//! Provides the core crystallographic expansion engine on top of [`crate::crystal::symop`] and
//! [`crate::crystal::space_group`]:
//! - [`detect_special_positions`]: identifies atoms sitting on crystallographic symmetry axes or
//!   planes (such as `ZN` on the 3-fold axis of `H 3` in `1TRZ.cif`).
//! - [`expand_assembly`] / [`expand_assembly_with`]: reconstructs biological assemblies from
//!   [`AssemblyDef`] (`_pdbx_struct_assembly_gen` / `REMARK 350`), including full operator
//!   expression parsing (`"1,2,3"`, `"1-60"`, `"(1-60)(61-88)"`), O(1)-per-atom special-position
//!   collapsing, occupancy restoration, and cross-symmetry bond/connection rewriting.
//! - [`expand_unit_cell`] / [`expand_unit_cell_with`]: expands the asymmetric unit through all
//!   space-group symmetry operations.
//! - [`symmetry_partners`]: read-only opt-in helper returning exact 3D Cartesian coordinates of
//!   cross-symmetry bond/connection partners for ASU-only callers without injecting dummy atoms
//!   into [`Structure::atoms`].
//!
//! ## Considerations
//! - **Special-position collapsing**: During assembly or unit-cell expansion, an atom copy `k` of
//!   source atom `i` can only collapse onto an earlier copy of the *same* source atom `i`. Tracking
//!   placed copies per source atom makes collision checks O(N_ops) per atom with zero false
//!   collapses between chemically distinct atoms.
//! - **Cross-symmetry edge rewriting**: Periodic [`Bond`]s (`sym_b != 1_555`) and cross-symmetry
//!   [`DepositedConnection`]s are mapped to concrete real atom pairs in the expanded structure
//!   whenever both endpoints are present in the expansion.
//!
//! ## References
//! - PDBx/mmCIF `_pdbx_struct_assembly_gen.oper_expression` specification:
//!   https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_pdbx_struct_assembly_gen.oper_expression.html

use std::collections::{HashMap, HashSet};

use glam::{DMat4, DVec3};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::crystal::symop::SymmetryCode;
use crate::crystal::{AssemblyDef, SpecialPosition, StructOper, UnitCell};
use crate::error::{Result, StructureError};
use crate::model::{
    Atom, AtomIdx, Bond, Chain, ChainIdx, ChainName, ConnectionKind, DepositedConnection, Frame,
    Residue, ResidueIdx, Structure,
};

/// Default Cartesian distance threshold (Å) below which symmetry copies of the same atom collapse
/// onto a single site during special-position detection and expansion.
pub const DEFAULT_SPECIAL_POSITION_TOLERANCE_A: f64 = 0.5;

/// Options controlling [`expand_assembly_with`] and [`expand_unit_cell_with`].
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct ExpandOptions {
    /// Collapse symmetry copies of the same source atom that land within
    /// `special_position_tolerance_a` (e.g. `ZN` on the 3-fold axis in `1TRZ`). Default: `true`.
    pub collapse_special_positions: bool,
    /// Distance threshold (Å) for collapsing special-position copies and matching rewritten
    /// cross-symmetry bond partners. Default: [`DEFAULT_SPECIAL_POSITION_TOLERANCE_A`] (`0.5` Å).
    pub special_position_tolerance_a: f64,
    /// Sum occupancies of collapsed special-position copies (clamped to `1.0`), restoring e.g.
    /// `0.33 × 3 → 0.99` on a 3-fold axis. Default: `true`.
    pub rescale_collapsed_occupancy: bool,
}

impl Default for ExpandOptions {
    fn default() -> Self {
        Self {
            collapse_special_positions: true,
            special_position_tolerance_a: DEFAULT_SPECIAL_POSITION_TOLERANCE_A,
            rescale_collapsed_occupancy: true,
        }
    }
}

/// Read-only description of a cross-symmetry bond or connection partner computed on an unexpanded
/// ASU [`Structure`], allowing downstream callers to inspect or materialize local symmetry
/// environments without polluting [`Structure::atoms`] with dummy atoms.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq)]
pub struct SymmetryPartner {
    /// Atom in the identity ASU (`1_555`).
    pub anchor: AtomIdx,
    /// Source atom in [`Structure::atoms`] whose symmetry image forms the partner.
    pub partner_source: AtomIdx,
    /// Crystallographic symmetry code applied to `partner_source` relative to `anchor`.
    pub sym: SymmetryCode,
    /// Computed 3D Cartesian position (Å) of the symmetry-mate partner in frame 0.
    pub position: DVec3,
    /// Cartesian distance (Å) between `anchor` and `position` in frame 0.
    pub distance_a: f64,
    /// Connection classification (`Disulfide`, `Covalent`, `MetalCoordination`, etc.).
    pub kind: ConnectionKind,
    /// Stated covalent bond order, if any.
    pub order: Option<crate::model::BondOrder>,
}

// --- Special-Position Detection -----------------------------------------------------------------

/// Detects all atoms in frame 0 of `structure` that sit on crystallographic special positions
/// (multiplicity > 1 under the deposited space group within `tolerance_a` Ångströms).
pub fn detect_special_positions(
    structure: &Structure,
    tolerance_a: f64,
) -> Result<Vec<SpecialPosition>> {
    let (unit_cell, space_group) = require_crystal(structure)?;
    let frame = structure
        .first_frame()
        .ok_or_else(|| StructureError::EmptyStructure { name: structure.name.clone() })?;
    let ops = space_group.operations()?;
    if ops.len() <= 1 {
        return Ok(Vec::new());
    }

    let c2f = unit_cell.cart_to_frac_matrix();
    let f2c = unit_cell.frac_to_cart_matrix();
    let tol_sq = tolerance_a * tolerance_a;

    let mut specials = Vec::new();
    for atom in &structure.atoms {
        let frac = c2f * frame.coords[atom.idx.0 as usize];
        let mut multiplicity = 0u8;
        let mut max_self_dist_sq = 0.0f64;

        for op in &ops {
            let img = op.apply_frac(frac);
            // Nearest periodic image difference in fractional coordinates (`[-0.5, 0.5]`).
            let diff_frac = img - frac;
            let wrapped = diff_frac - diff_frac.round();
            let dist_sq = (f2c * wrapped).length_squared();
            if dist_sq <= tol_sq {
                multiplicity = multiplicity.saturating_add(1);
                max_self_dist_sq = max_self_dist_sq.max(dist_sq);
            }
        }

        if multiplicity > 1 {
            specials.push(SpecialPosition {
                atom: atom.idx,
                multiplicity,
                is_collapsed: max_self_dist_sq <= tol_sq,
            });
        }
    }
    Ok(specials)
}

// --- Opt-In Symmetry Partner View ---------------------------------------------------------------

/// Computes exact 3D Cartesian positions for every cross-symmetry [`DepositedConnection`] (and
/// periodic [`Bond`]) in `structure` without mutating [`Structure::atoms`].
pub fn symmetry_partners(structure: &Structure) -> Result<Vec<SymmetryPartner>> {
    let (unit_cell, space_group) = require_crystal(structure)?;
    let frame = structure
        .first_frame()
        .ok_or_else(|| StructureError::EmptyStructure { name: structure.name.clone() })?;
    let ops = space_group.operations()?;

    let mut partners = Vec::new();
    let mut seen: HashSet<(AtomIdx, AtomIdx, SymmetryCode, ConnectionKind)> = HashSet::new();

    for conn in &structure.deposited_connections {
        if conn.sym_a.is_identity() && conn.sym_b.is_identity() {
            continue;
        }
        let (anchor, source, sym) = if conn.sym_a.is_identity() {
            (conn.a, conn.b, conn.sym_b)
        } else if conn.sym_b.is_identity() {
            (conn.b, conn.a, conn.sym_a)
        } else {
            continue;
        };

        let Some(&op) = sym.op_index.checked_sub(1).and_then(|i| ops.get(i as usize)) else {
            continue;
        };
        if !seen.insert((anchor, source, sym, conn.kind.clone())) {
            continue;
        }
        let anchor_pos = frame.coords[anchor.0 as usize];
        let source_pos = frame.coords[source.0 as usize];
        let position = op.apply_cart_shifted(&unit_cell, source_pos, sym.cell_shift);
        let distance_a = (position - anchor_pos).length();
        partners.push(SymmetryPartner {
            anchor,
            partner_source: source,
            sym,
            position,
            distance_a,
            kind: conn.kind.clone(),
            order: conn.order,
        });
    }

    Ok(partners)
}

// --- Operator Expression Parser -----------------------------------------------------------------

/// Parses a PDBx/mmCIF `_pdbx_struct_assembly_gen.oper_expression` string into a list of operator
/// ID chains to compose left-to-right.
///
/// Supports:
/// - Single IDs: `"1"` → `[["1"]]`
/// - Comma lists: `"1,2,3"` → `[["1"], ["2"], ["3"]]`
/// - Numeric ranges: `"1-4"` → `[["1"], ["2"], ["3"], ["4"]]`
/// - Parenthesized Cartesian products: `"(1-2)(3,4)"` → `[["1","3"], ["1","4"], ["2","3"], ["2","4"]]`
pub fn parse_oper_expression(expr: &str) -> Result<Vec<Vec<String>>> {
    let compact: String = expr.chars().filter(|c| !c.is_ascii_whitespace()).collect();
    if compact.is_empty() {
        return Err(invalid_oper_expr(expr));
    }

    // 1. Split into parenthesized factor groups (or treat the whole string as a single factor).
    let mut factors: Vec<Vec<String>> = Vec::new();
    if compact.contains('(') {
        let mut rest = compact.as_str();
        while !rest.is_empty() {
            let after_open = rest.strip_prefix('(').ok_or_else(|| invalid_oper_expr(expr))?;
            let (inside, after_close) =
                after_open.split_once(')').ok_or_else(|| invalid_oper_expr(expr))?;
            factors.push(parse_oper_list(inside, expr)?);
            rest = after_close;
        }
    } else {
        factors.push(parse_oper_list(&compact, expr)?);
    }

    // 2. Take Cartesian product across all factor groups.
    let mut chains: Vec<Vec<String>> = vec![Vec::new()];
    for factor in factors {
        let mut next = Vec::with_capacity(chains.len() * factor.len());
        for prefix in &chains {
            for op_id in &factor {
                let mut chain = prefix.clone();
                chain.push(op_id.clone());
                next.push(chain);
            }
        }
        chains = next;
    }
    Ok(chains)
}

/// Parses one comma-separated list of operator IDs and/or inclusive numeric ranges (`"1,3-5,X0"`).
fn parse_oper_list(list: &str, full: &str) -> Result<Vec<String>> {
    if list.is_empty() {
        return Err(invalid_oper_expr(full));
    }
    let mut ids = Vec::new();
    for item in list.split(',') {
        if item.is_empty() {
            return Err(invalid_oper_expr(full));
        }
        if let Some((lo_s, hi_s)) = item.split_once('-')
            && let (Ok(lo), Ok(hi)) = (lo_s.parse::<u32>(), hi_s.parse::<u32>())
            && lo <= hi
        {
            for n in lo..=hi {
                ids.push(n.to_string());
            }
        } else {
            ids.push(item.to_owned());
        }
    }
    Ok(ids)
}

fn invalid_oper_expr(expr: &str) -> StructureError {
    StructureError::InvalidValue {
        name: "assembly".to_owned(),
        category: "pdbx_struct_assembly_gen".to_owned(),
        field: "oper_expression".to_owned(),
        value: expr.to_owned(),
        span: None,
    }
}

// --- Biological Assembly & Unit-Cell Expansion --------------------------------------------------

/// Reconstructs the biological assembly identified by `assembly_id` using default [`ExpandOptions`].
pub fn expand_assembly(structure: &Structure, assembly_id: &str) -> Result<Structure> {
    expand_assembly_with(structure, assembly_id, &ExpandOptions::default())
}

/// Reconstructs the biological assembly identified by `assembly_id` according to `options`.
pub fn expand_assembly_with(
    structure: &Structure,
    assembly_id: &str,
    options: &ExpandOptions,
) -> Result<Structure> {
    let assembly = structure
        .assemblies
        .iter()
        .find(|a| a.id == assembly_id)
        .ok_or_else(|| StructureError::InvalidValue {
            name: structure.name.clone(),
            category: "pdbx_struct_assembly".to_owned(),
            field: "id".to_owned(),
            value: assembly_id.to_owned(),
            span: None,
        })?;

    let copies = build_assembly_copies(structure, assembly)?;
    let expanded_name = format!("{}_assembly_{}", structure.name, assembly_id);
    expand_with_copies(structure, &copies, expanded_name, options)
}

/// Expands the asymmetric unit of `structure` into a full unit cell using default [`ExpandOptions`].
pub fn expand_unit_cell(structure: &Structure) -> Result<Structure> {
    expand_unit_cell_with(structure, &ExpandOptions::default())
}

/// Expands the asymmetric unit of `structure` into a full unit cell according to `options`.
pub fn expand_unit_cell_with(
    structure: &Structure,
    options: &ExpandOptions,
) -> Result<Structure> {
    let (unit_cell, space_group) = require_crystal(structure)?;
    let ops = space_group.operations()?;
    let all_chains: Vec<ChainIdx> = structure.chains.iter().map(|c| c.idx).collect();

    let copies: Vec<ExpansionCopy> = ops
        .iter()
        .enumerate()
        .map(|(i, op)| ExpansionCopy {
            copy_id: (i + 1).to_string(),
            matrix: op.to_dmat4(&unit_cell),
            chains: all_chains.clone(),
        })
        .collect();

    let expanded_name = format!("{}_unit_cell", structure.name);
    expand_with_copies(structure, &copies, expanded_name, options)
}

/// One rigid-body transformation copy applied to a subset of source chains.
struct ExpansionCopy {
    copy_id: String,
    matrix: DMat4,
    chains: Vec<ChainIdx>,
}

/// Resolves an [`AssemblyDef`] into concrete `(copy_id, DMat4, chains)` entries.
fn build_assembly_copies(
    structure: &Structure,
    assembly: &AssemblyDef,
) -> Result<Vec<ExpansionCopy>> {
    let op_map: HashMap<&str, &StructOper> =
        assembly.operators.iter().map(|op| (op.id.as_str(), op)).collect();

    let mut copies = Vec::new();
    for rule in &assembly.generators {
        let chains = select_generator_chains(structure, &rule.asym_ids);
        if chains.is_empty() {
            continue;
        }
        let op_chains = parse_oper_expression(&rule.oper_expression)?;
        for op_chain in op_chains {
            let mut matrix = DMat4::IDENTITY;
            for op_id in &op_chain {
                let oper = op_map.get(op_id.as_str()).ok_or_else(|| StructureError::MissingField {
                    name: structure.name.clone(),
                    category: "pdbx_struct_oper_list".to_owned(),
                    field: op_id.clone(),
                    span: None,
                })?;
                matrix *= oper.matrix;
            }
            copies.push(ExpansionCopy {
                copy_id: op_chain.join("x"),
                matrix,
                chains: chains.clone(),
            });
        }
    }
    Ok(copies)
}

/// Selects source chains matching `_pdbx_struct_assembly_gen.asym_id_list` (`label_asym_id` for
/// mmCIF, falling back to `auth_asym_id` for legacy PDB `REMARK 350`).
fn select_generator_chains(structure: &Structure, asym_ids: &[ChainName]) -> Vec<ChainIdx> {
    structure
        .chains
        .iter()
        .filter(|chain| match &chain.label_asym_id {
            Some(label) => asym_ids.contains(label),
            None => asym_ids.contains(&chain.auth_asym_id),
        })
        .map(|chain| chain.idx)
        .collect()
}

/// Core expansion engine shared by [`expand_assembly_with`] and [`expand_unit_cell_with`].
fn expand_with_copies(
    structure: &Structure,
    copies: &[ExpansionCopy],
    name: String,
    options: &ExpandOptions,
) -> Result<Structure> {
    let num_frames = structure.frames.len();
    let num_src_atoms = structure.atoms.len();
    let tol_sq = options.special_position_tolerance_a * options.special_position_tolerance_a;

    let mut new_chains: Vec<Chain> = Vec::new();
    let mut new_residues: Vec<Residue> = Vec::new();
    let mut new_atoms: Vec<Atom> = Vec::new();
    let mut new_frames: Vec<Frame> = structure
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

    // Per source atom: list of `(new_atom_idx, frame0_position)` placed so far (for O(N_ops)
    // special-position collapsing and cross-symmetry partner matching).
    let mut placed_by_src: Vec<Vec<(AtomIdx, DVec3)>> = vec![Vec::new(); num_src_atoms];
    // Per copy index: `src_atom_idx -> new_atom_idx` (including collapsed special positions).
    let mut copy_atom_maps: Vec<HashMap<AtomIdx, AtomIdx>> = Vec::with_capacity(copies.len());

    // Track used chain IDs to assign collision-free names for copies 2..N.
    let mut used_auth: HashSet<String> = HashSet::new();
    let mut used_label: HashSet<String> = HashSet::new();
    let mut next_serial = 1usize;

    // 1. Transform and emit chains, residues, atoms, and frames, collapsing special positions.
    for (copy_idx, copy) in copies.iter().enumerate() {
        let mut atom_map: HashMap<AtomIdx, AtomIdx> = HashMap::new();

        for &src_chain_idx in &copy.chains {
            let src_chain = structure.chain(src_chain_idx);
            let res_start_new = new_residues.len() as u32;
            let chain_idx_new = ChainIdx(new_chains.len() as u32);

            for src_res in structure.chain_residues(src_chain_idx) {
                let atom_start_new = new_atoms.len() as u32;
                let res_idx_new = ResidueIdx(new_residues.len() as u32);

                for src_atom in structure.residue_atoms(src_res.idx) {
                    let src_idx = src_atom.idx.0 as usize;
                    let pos0 = if num_frames > 0 {
                        copy.matrix.transform_point3(structure.frames[0].coords[src_idx])
                    } else {
                        DVec3::ZERO
                    };

                    // Check if this copy collapses onto an already-placed copy of the same atom.
                    let collapsed_to = if options.collapse_special_positions && num_frames > 0 {
                        placed_by_src[src_idx]
                            .iter()
                            .find(|&&(_, existing_pos)| (existing_pos - pos0).length_squared() <= tol_sq)
                            .map(|&(existing_idx, _)| existing_idx)
                    } else {
                        None
                    };

                    if let Some(existing_idx) = collapsed_to {
                        atom_map.insert(src_atom.idx, existing_idx);
                        if options.rescale_collapsed_occupancy {
                            for (f_idx, src_frame) in structure.frames.iter().enumerate() {
                                let dst_occ = &mut new_frames[f_idx].occupancies[existing_idx.0 as usize];
                                *dst_occ = (*dst_occ + src_frame.occupancies[src_idx]).min(1.0);
                            }
                        }
                        continue;
                    }

                    let new_idx = AtomIdx(new_atoms.len() as u32);
                    new_atoms.push(Atom {
                        idx: new_idx,
                        residue_idx: res_idx_new,
                        chain_idx: chain_idx_new,
                        serial: next_serial,
                        name: src_atom.name.clone(),
                        element: src_atom.element,
                        alt_loc: src_atom.alt_loc,
                        formal_charge: src_atom.formal_charge,
                        is_hetatm: src_atom.is_hetatm,
                    });
                    next_serial += 1;

                    for (f_idx, src_frame) in structure.frames.iter().enumerate() {
                        let transformed = if f_idx == 0 {
                            pos0
                        } else {
                            copy.matrix.transform_point3(src_frame.coords[src_idx])
                        };
                        new_frames[f_idx].coords.push(transformed);
                        new_frames[f_idx].b_factors.push(src_frame.b_factors[src_idx]);
                        new_frames[f_idx].occupancies.push(src_frame.occupancies[src_idx]);
                    }

                    placed_by_src[src_idx].push((new_idx, pos0));
                    atom_map.insert(src_atom.idx, new_idx);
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
                let auth_asym_id = allocate_chain_name(
                    src_chain.auth_asym_id.as_str(),
                    copy_idx,
                    &copy.copy_id,
                    &mut used_auth,
                );
                let label_asym_id = src_chain.label_asym_id.as_ref().map(|l| {
                    allocate_chain_name(l.as_str(), copy_idx, &copy.copy_id, &mut used_label)
                });
                new_chains.push(Chain {
                    idx: chain_idx_new,
                    auth_asym_id,
                    label_asym_id,
                    residue_range: (res_start_new, res_end_new),
                });
            }
        }

        copy_atom_maps.push(atom_map);
    }

    // 2. Precompute space-group ops if crystal metadata is available (for rewriting cross-symmetry
    //    bonds and connections into concrete intra-expansion atom pairs).
    let crystal_ops = structure
        .crystal
        .as_ref()
        .and_then(|c| Some((c.unit_cell?, c.space_group.as_ref()?.operations().ok()?)));

    // 3. Rewrite covalent `Bond`s into the expanded structure (deduplicated).
    let mut new_bonds: Vec<Bond> = Vec::new();
    let mut seen_bonds: HashSet<(AtomIdx, AtomIdx)> = HashSet::new();
    for bond in &structure.bonds {
        if bond.is_intra_asu() {
            for atom_map in &copy_atom_maps {
                if let (Some(&na), Some(&nb)) = (atom_map.get(&bond.a), atom_map.get(&bond.b))
                    && na != nb
                {
                    let (lo, hi) = if na < nb { (na, nb) } else { (nb, na) };
                    if seen_bonds.insert((lo, hi)) {
                        new_bonds.push(Bond::new(lo, hi, bond.order, bond.origin));
                    }
                }
            }
        } else if let Some((unit_cell, ops)) = &crystal_ops
            && num_frames > 0
            && let Some(&sym_op) =
                bond.sym_b.op_index.checked_sub(1).and_then(|i| ops.get(i as usize))
        {
            let partner_pos_asu = sym_op.apply_cart_shifted(
                unit_cell,
                structure.frames[0].coords[bond.b.0 as usize],
                bond.sym_b.cell_shift,
            );
            for (copy, atom_map) in copies.iter().zip(&copy_atom_maps) {
                let Some(&na) = atom_map.get(&bond.a) else {
                    continue;
                };
                let target_pos = copy.matrix.transform_point3(partner_pos_asu);
                if let Some(nb) = find_placed_atom(&placed_by_src[bond.b.0 as usize], target_pos, tol_sq)
                    && na != nb
                {
                    let (lo, hi) = if na < nb { (na, nb) } else { (nb, na) };
                    if seen_bonds.insert((lo, hi)) {
                        new_bonds.push(Bond::new(lo, hi, bond.order, bond.origin));
                    }
                }
            }
        }
    }

    // 4. Rewrite `DepositedConnection`s (both intra-ASU and cross-symmetry) into real
    //    `1_555 ↔ 1_555` connections whenever both endpoints are present in the expansion.
    let mut new_conns: Vec<DepositedConnection> = Vec::new();
    let mut seen_conns: HashSet<(AtomIdx, AtomIdx, ConnectionKind)> = HashSet::new();
    for conn in &structure.deposited_connections {
        if conn.sym_a.is_identity() && conn.sym_b.is_identity() {
            for atom_map in &copy_atom_maps {
                if let (Some(&na), Some(&nb)) = (atom_map.get(&conn.a), atom_map.get(&conn.b))
                    && na != nb
                {
                    let (lo, hi) = if na < nb { (na, nb) } else { (nb, na) };
                    if seen_conns.insert((lo, hi, conn.kind.clone())) {
                        new_conns.push(DepositedConnection {
                            a: lo,
                            b: hi,
                            kind: conn.kind.clone(),
                            sym_a: SymmetryCode::IDENTITY,
                            sym_b: SymmetryCode::IDENTITY,
                            order: conn.order,
                            dist_a: conn.dist_a,
                        });
                    }
                }
            }
        } else if let Some((unit_cell, ops)) = &crystal_ops
            && num_frames > 0
        {
            let (anchor, partner, sym) = if conn.sym_a.is_identity() {
                (conn.a, conn.b, conn.sym_b)
            } else if conn.sym_b.is_identity() {
                (conn.b, conn.a, conn.sym_a)
            } else {
                continue;
            };
            let Some(&sym_op) = sym.op_index.checked_sub(1).and_then(|i| ops.get(i as usize))
            else {
                continue;
            };
            let partner_pos_asu = sym_op.apply_cart_shifted(
                unit_cell,
                structure.frames[0].coords[partner.0 as usize],
                sym.cell_shift,
            );
            for (copy, atom_map) in copies.iter().zip(&copy_atom_maps) {
                let Some(&na) = atom_map.get(&anchor) else {
                    continue;
                };
                let target_pos = copy.matrix.transform_point3(partner_pos_asu);
                if let Some(nb) =
                    find_placed_atom(&placed_by_src[partner.0 as usize], target_pos, tol_sq)
                    && na != nb
                {
                    let (lo, hi) = if na < nb { (na, nb) } else { (nb, na) };
                    if seen_conns.insert((lo, hi, conn.kind.clone())) {
                        new_conns.push(DepositedConnection {
                            a: lo,
                            b: hi,
                            kind: conn.kind.clone(),
                            sym_a: SymmetryCode::IDENTITY,
                            sym_b: SymmetryCode::IDENTITY,
                            order: conn.order,
                            dist_a: conn.dist_a,
                        });
                    }
                }
            }
        }
    }

    Ok(Structure {
        name,
        chains: new_chains,
        residues: new_residues,
        atoms: new_atoms,
        frames: new_frames,
        bonds: new_bonds,
        deposited_connections: new_conns,
        deposited_sec_struct: Vec::new(),
        entities: structure.entities.clone(),
        crystal: structure.crystal.clone(),
        assemblies: Vec::new(),
        inline_components: structure.inline_components.clone(),
    })
}

/// Finds a placed copy of a source atom whose frame-0 position is within `tol_sq` of `target`.
fn find_placed_atom(placed: &[(AtomIdx, DVec3)], target: DVec3, tol_sq: f64) -> Option<AtomIdx> {
    placed
        .iter()
        .filter_map(|&(idx, pos)| {
            let d2 = (pos - target).length_squared();
            (d2 <= tol_sq).then_some((idx, d2))
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(idx, _)| idx)
}

/// Allocates a collision-free expanded chain name, keeping the original name on the first copy.
fn allocate_chain_name(
    base: &str,
    copy_idx: usize,
    copy_id: &str,
    used: &mut HashSet<String>,
) -> ChainName {
    if copy_idx == 0 && used.insert(base.to_owned()) {
        return ChainName::new(base);
    }
    let candidate = format!("{base}_{copy_id}");
    if used.insert(candidate.clone()) {
        return ChainName::new(candidate);
    }
    for n in 2usize.. {
        let fallback = format!("{base}_{copy_id}_{n}");
        if used.insert(fallback.clone()) {
            return ChainName::new(fallback);
        }
    }
    unreachable!()
}

/// Extracts `(UnitCell, &SpaceGroup)` from `structure.crystal`, returning a structured error if
/// either is absent.
fn require_crystal(structure: &Structure) -> Result<(UnitCell, &crate::crystal::SpaceGroup)> {
    let crystal = structure.crystal.as_ref().ok_or_else(|| StructureError::MissingField {
        name: structure.name.clone(),
        category: "cell".to_owned(),
        field: "crystal".to_owned(),
        span: None,
    })?;
    let unit_cell = crystal.unit_cell.ok_or_else(|| StructureError::MissingField {
        name: structure.name.clone(),
        category: "cell".to_owned(),
        field: "length_a".to_owned(),
        span: None,
    })?;
    let space_group = crystal.space_group.as_ref().ok_or_else(|| StructureError::MissingField {
        name: structure.name.clone(),
        category: "symmetry".to_owned(),
        field: "space_group_name_H-M".to_owned(),
        span: None,
    })?;
    Ok((unit_cell, space_group))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_all_mmcif_oper_expression_forms() {
        assert_eq!(parse_oper_expression("1").unwrap(), vec![vec!["1"]]);
        assert_eq!(
            parse_oper_expression("1,2,3").unwrap(),
            vec![vec!["1"], vec!["2"], vec!["3"]]
        );
        assert_eq!(
            parse_oper_expression("1-3").unwrap(),
            vec![vec!["1"], vec!["2"], vec!["3"]]
        );
        assert_eq!(
            parse_oper_expression("(1-2)(3,4)").unwrap(),
            vec![
                vec!["1", "3"],
                vec!["1", "4"],
                vec!["2", "3"],
                vec!["2", "4"],
            ]
        );
        assert_eq!(
            parse_oper_expression("(X0)(1-2)").unwrap(),
            vec![vec!["X0", "1"], vec!["X0", "2"]]
        );
        assert!(parse_oper_expression("").is_err());
        assert!(parse_oper_expression("(1-2").is_err());
    }
}
