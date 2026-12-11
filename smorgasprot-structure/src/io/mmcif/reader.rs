//! Native PDBx/mmCIF reader mapping zero-copy [`CifBlock`] tables into [`Structure`].
//!
//! ## Summary
//! Converts a parsed [`CifDocument`] / [`CifBlock`] into an opinion-free, lossless [`Structure`]
//! under caller-specified [`ReadOptions`]:
//! - `_entity` / `_entity_poly_seq` → [`EntityRecord`]s
//! - `_cell`, `_symmetry` / `_space_group`, `_atom_sites`, `_database_PDB_matrix`,
//!   `_struct_ncs_oper` → [`CrystalInfo`]
//! - `_pdbx_struct_assembly`, `_pdbx_struct_assembly_gen`, `_pdbx_struct_oper_list` →
//!   [`AssemblyDef`]s
//! - `_struct_conf`, `_struct_sheet_range` → [`crate::model::DepositedSecStruct`]s
//! - `_atom_site` + `_ma_qa_metric*` → [`Chain`], [`Residue`], [`Atom`], and multi-model [`Frame`]s
//!   with native `BfactorKind` (`IsotropicB` vs. `Plddt`)
//! - `_struct_conn` → [`DepositedConnection`]s with full wwPDB [`ConnectionKind`] and
//!   crystallographic [`SymmetryCode`]s
//!
//! ## Considerations
//! - **Exact mmCIF chain semantics**: Chains are grouped by `(label_asym_id, auth_asym_id)` in
//!   file order so every [`Chain`] maps 1:1 to a single `label_asym_id` (matching
//!   `_pdbx_struct_assembly_gen.asym_id_list`) while preserving `auth_asym_id` losslessly.
//! - **Microheterogeneity**: Residue boundaries key on `(label_seq_id, auth_seq_id, ins_code)`
//!   rather than `comp_id`, so point-mutation conformers at the same sequence position stay inside
//!   one [`Residue`].
//! - **Non-polymer `_struct_conn` resolution**: Non-polymer ligands, ions, and waters carry
//!   `label_seq_id = .` (`None`) in PDBx/mmCIF. Partner lookup therefore checks `(label_asym_id,
//!   auth_seq_id, ins_code, atom_name, alt_loc)` first, with fallbacks to `label_seq_id`,
//!   `auth_asym_id`, and altloc-agnostic matching when `_struct_conn` leaves `alt_id` blank.
//!
//! ## References
//! - Official PDBx/mmCIF dictionary: https://mmcif.wwpdb.org/pdbx-mmcif-home-page.html
//! - ModelCIF extension dictionary (`_ma_qa_metric*`): https://mmcif.wwpdb.org/dictionaries/mmcif_ma.dic/Index/

use std::collections::HashMap;

use glam::{DMat4, DVec3, DVec4};

use crate::crystal::{
    AssemblyDef, AssemblyGen, CrystalInfo, SpaceGroup, StructOper, SymmetryCode, UnitCell,
};
use crate::element::Element;
use crate::error::{Result, Strictness, StructureError};
use crate::io::mmcif::document::{CifBlock, CifCategory, CifDocument, CifRow, CifValue};
use crate::io::mmcif::extract_sec_struct_from_block;
use crate::io::{ReadOptions, structure_name};
use crate::model::{
    Atom, AtomIdx, BfactorKind, BondOrder, Chain, ChainIdx, ChainName, ConnectionKind,
    DepositedConnection, EntityIdx, EntityKind, EntityRecord, Frame, Residue, ResidueIdx,
    Structure,
};

/// Parses PDBx/mmCIF text into a [`Structure`] honoring [`ReadOptions`].
pub fn read(name: &str, text: &str, options: &ReadOptions) -> Result<Structure> {
    // 1. Parse only the CIF categories required by `options.sections` (zero allocation for
    //    skipped categories such as `_atom_site` during metadata-only scans).
    let doc = CifDocument::parse_filtered(name, text, options.strictness, |cat| {
        options.sections.matches_cif_category(cat)
    })?;
    let block = doc
        .first_block()
        .ok_or_else(|| StructureError::EmptyStructure { name: name.to_owned() })?;

    let mut structure = build_structure_from_block(name, block, options)?;

    // 2. Harvest any additional `data_` blocks carrying `_chem_comp_atom` definitions (e.g.
    //    Phenix / AceDRG / ReadySet multi-block restraint mmCIFs).
    if options.sections.inline_components && doc.blocks.len() > 1 {
        for extra in &doc.blocks[1..] {
            merge_inline_components(
                &mut structure.inline_components,
                harvest_inline_components_from_block(extra),
            );
        }
    }

    Ok(structure)
}

/// Converts a single parsed [`CifBlock`] into a [`Structure`] under `options`.
pub fn build_structure_from_block(
    name: &str,
    block: &CifBlock<'_>,
    options: &ReadOptions,
) -> Result<Structure> {
    // 1. Entities (`_entity` + `_entity_poly_seq`).
    let (entities, entity_map) = if options.sections.entities {
        parse_entities(block)
    } else {
        (Vec::new(), HashMap::new())
    };

    // 2. Crystallographic unit cell, space group, SCALE, ORIGX, and NCS.
    let crystal = if options.sections.crystal { parse_crystal(block) } else { None };
    let unit_cell = crystal.as_ref().and_then(|c| c.unit_cell);

    // 3. Biological assembly definitions (`_pdbx_struct_assembly*` + `_pdbx_struct_oper_list`).
    let assemblies = if options.sections.assemblies { parse_assemblies(block) } else { Vec::new() };

    // 4. Deposited secondary structure (`_struct_conf` + `_struct_sheet_range`).
    let deposited_sec_struct = if options.sections.secondary_structure {
        extract_sec_struct_from_block(block)
    } else {
        Vec::new()
    };

    // 5. Atomic topology and coordinate frames (`_atom_site`).
    let mut chains = Vec::new();
    let mut residues = Vec::new();
    let mut atoms = Vec::new();
    let mut frames = Vec::new();
    let mut lookup = AtomLookup::default();

    if options.sections.atoms {
        let b_factor_kind = detect_bfactor_kind(block);
        let atom_site = block
            .category("atom_site")
            .ok_or_else(|| StructureError::EmptyStructure { name: name.to_owned() })?;
        parse_atom_site(
            name,
            atom_site,
            options,
            &entity_map,
            unit_cell,
            b_factor_kind,
            &mut chains,
            &mut residues,
            &mut atoms,
            &mut frames,
            &mut lookup,
        )?;
    }

    // 6. Explicit deposited connections (`_struct_conn`) with symmetry codes.
    let deposited_connections = if options.sections.connections && options.sections.atoms {
        block
            .category("struct_conn")
            .map(|cat| parse_struct_conn(cat, &lookup))
            .unwrap_or_default()
    } else {
        Vec::new()
    };

    // 7. Inline CCD component definitions embedded inside the primary block (e.g. AF3/Boltz/Chai).
    let inline_components = if options.sections.inline_components {
        harvest_inline_components_from_block(block)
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
        deposited_sec_struct,
        entities,
        crystal,
        assemblies,
        inline_components,
    })
}

// --- Entities -----------------------------------------------------------------------------------

/// Parses `_entity` and `_entity_poly_seq` into [`EntityRecord`]s plus an `entity_id → EntityIdx`
/// lookup table.
fn parse_entities<'a>(block: &CifBlock<'a>) -> (Vec<EntityRecord>, HashMap<&'a str, EntityIdx>) {
    let Some(cat) = block.category("entity") else {
        return (Vec::new(), HashMap::new());
    };
    let Some(id_col) = cat.col_index("id") else {
        return (Vec::new(), HashMap::new());
    };
    let type_col = cat.col_index("type");
    let desc_col = cat.col_index("pdbx_description");

    let mut entities = Vec::with_capacity(cat.row_count());
    let mut index = HashMap::with_capacity(cat.row_count());

    for row in cat.rows() {
        let Some(id) = row.str(id_col) else {
            continue;
        };
        let kind = type_col
            .and_then(|c| row.str(c))
            .map(parse_entity_kind)
            .unwrap_or(EntityKind::Unknown);
        let description = desc_col.and_then(|c| row.str(c)).map(str::to_owned);

        let idx = EntityIdx(entities.len() as u32);
        index.insert(id, idx);
        entities.push(EntityRecord {
            id: id.to_owned(),
            kind,
            description,
            polymer_seq: Vec::new(),
        });
    }

    // Populate canonical polymer sequences from `_entity_poly_seq` when present.
    if let Some(seq_cat) = block.category("entity_poly_seq")
        && let (Some(ent_col), Some(mon_col)) =
            (seq_cat.col_index("entity_id"), seq_cat.col_index("mon_id"))
    {
        for row in seq_cat.rows() {
            if let (Some(ent_id), Some(mon_id)) = (row.str(ent_col), row.str(mon_col))
                && let Some(&idx) = index.get(ent_id)
            {
                entities[idx.0 as usize].polymer_seq.push(mon_id.to_owned());
            }
        }
    }

    (entities, index)
}

/// Maps `_entity.type` (case-insensitive) to [`EntityKind`].
fn parse_entity_kind(raw: &str) -> EntityKind {
    if raw.eq_ignore_ascii_case("polymer") {
        EntityKind::Polymer
    } else if raw.eq_ignore_ascii_case("non-polymer") {
        EntityKind::NonPolymer
    } else if raw.eq_ignore_ascii_case("branched") {
        EntityKind::Branched
    } else if raw.eq_ignore_ascii_case("water") {
        EntityKind::Water
    } else if raw.eq_ignore_ascii_case("macrolide") {
        EntityKind::Macrolide
    } else {
        EntityKind::Unknown
    }
}

// --- Crystallography & Assemblies ---------------------------------------------------------------

/// Parses `_cell`, `_symmetry`/`_space_group`, `_atom_sites`, `_database_PDB_matrix`, and
/// `_struct_ncs_oper` into [`CrystalInfo`].
fn parse_crystal(block: &CifBlock<'_>) -> Option<CrystalInfo> {
    let unit_cell = block.category("cell").and_then(|cat| {
        let f = |item: &str| cat.value(item)?.parse::<f64>()?.ok();
        Some(UnitCell::new(
            f("length_a")?,
            f("length_b")?,
            f("length_c")?,
            f("angle_alpha")?,
            f("angle_beta")?,
            f("angle_gamma")?,
        ))
    });

    let space_group = block
        .category("symmetry")
        .or_else(|| block.category("space_group"))
        .and_then(|cat| {
            let hm = cat
                .str_value("space_group_name_H-M")
                .or_else(|| cat.str_value("name_H-M_alt"))?;
            let it_number = cat
                .value("Int_Tables_number")
                .or_else(|| cat.value("IT_number"))
                .and_then(|v| v.parse::<u16>()?.ok());
            let hall = cat
                .str_value("space_group_name_Hall")
                .or_else(|| cat.str_value("name_Hall"))
                .map(str::to_owned);
            Some(SpaceGroup { hm_symbol: hm.to_owned(), it_number, hall_symbol: hall })
        });

    let scale = block
        .category("atom_sites")
        .and_then(|cat| parse_single_row_mat4(cat, "fract_transf_matrix", "fract_transf_vector"));

    let origx = block
        .category("database_PDB_matrix")
        .and_then(|cat| parse_single_row_mat4(cat, "origx", "origx_vector"));

    let ncs_ops = block
        .category("struct_ncs_oper")
        .map(parse_oper_category)
        .unwrap_or_default();

    let any = unit_cell.is_some()
        || space_group.is_some()
        || scale.is_some()
        || origx.is_some()
        || !ncs_ops.is_empty();
    any.then_some(CrystalInfo { unit_cell, space_group, scale, origx, ncs_ops })
}

/// Parses `_pdbx_struct_assembly`, `_pdbx_struct_assembly_gen`, and `_pdbx_struct_oper_list`.
fn parse_assemblies(block: &CifBlock<'_>) -> Vec<AssemblyDef> {
    let operators = block
        .category("pdbx_struct_oper_list")
        .map(parse_oper_category)
        .unwrap_or_default();

    // Collect assembly generators grouped by `assembly_id`.
    let mut gens_by_id: HashMap<&str, Vec<AssemblyGen>> = HashMap::new();
    if let Some(gen_cat) = block.category("pdbx_struct_assembly_gen")
        && let (Some(id_col), Some(expr_col), Some(asym_col)) = (
            gen_cat.col_index("assembly_id"),
            gen_cat.col_index("oper_expression"),
            gen_cat.col_index("asym_id_list"),
        )
    {
        for row in gen_cat.rows() {
            if let (Some(id), Some(expr), Some(asyms)) =
                (row.str(id_col), row.str(expr_col), row.str(asym_col))
            {
                let asym_ids = asyms
                    .split(',')
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(ChainName::new)
                    .collect();
                gens_by_id.entry(id).or_default().push(AssemblyGen {
                    oper_expression: expr.to_owned(),
                    asym_ids,
                });
            }
        }
    }

    let Some(asm_cat) = block.category("pdbx_struct_assembly") else {
        return Vec::new();
    };
    let Some(id_col) = asm_cat.col_index("id") else {
        return Vec::new();
    };
    let details_col = asm_cat
        .col_index("oligomeric_details")
        .or_else(|| asm_cat.col_index("details"));

    let mut assemblies = Vec::with_capacity(asm_cat.row_count());
    for row in asm_cat.rows() {
        let Some(id) = row.str(id_col) else {
            continue;
        };
        let details = details_col.and_then(|c| row.str(c)).map(str::to_owned);
        let generators = gens_by_id.remove(id).unwrap_or_default();
        assemblies.push(AssemblyDef {
            id: id.to_owned(),
            details,
            generators,
            operators: operators.clone(),
        });
    }
    assemblies
}

/// Parses a 3×3 matrix + 3D translation vector from row 0 of a category (`prefix[i][j]`,
/// `vec_prefix[i]`) into a column-major affine [`DMat4`].
fn parse_single_row_mat4(cat: &CifCategory<'_>, mat_prefix: &str, vec_prefix: &str) -> Option<DMat4> {
    if cat.is_empty() {
        return None;
    }
    let row = cat.row(0);
    parse_row_mat4(cat, row, mat_prefix, vec_prefix)
}

/// Parses a loop of named rigid-body operators (`_pdbx_struct_oper_list` or `_struct_ncs_oper`).
fn parse_oper_category(cat: &CifCategory<'_>) -> Vec<StructOper> {
    let Some(id_col) = cat.col_index("id") else {
        return Vec::new();
    };
    let code_col = cat.col_index("code");
    let mut ops = Vec::with_capacity(cat.row_count());
    for row in cat.rows() {
        let Some(id) = row.str(id_col) else {
            continue;
        };
        let Some(matrix) = parse_row_mat4(cat, row, "matrix", "vector") else {
            continue;
        };
        let is_given = code_col
            .and_then(|c| row.str(c))
            .is_some_and(|s| s.eq_ignore_ascii_case("given"));
        ops.push(StructOper { id: id.to_owned(), matrix, is_given });
    }
    ops
}

/// Reads a 3×3 matrix (`{mat_prefix}[1..3][1..3]`) and translation vector (`{vec_prefix}[1..3]`)
/// from a single [`CifRow`] into an affine [`DMat4`].
fn parse_row_mat4(
    cat: &CifCategory<'_>,
    row: CifRow<'_, '_>,
    mat_prefix: &str,
    vec_prefix: &str,
) -> Option<DMat4> {
    let mut m = [[0.0_f64; 3]; 3];
    let mut t = [0.0_f64; 3];
    for r in 0..3 {
        for c in 0..3 {
            let tag = format!("{mat_prefix}[{}][{}]", r + 1, c + 1);
            let col = cat.col_index(&tag)?;
            m[r][c] = row.parse::<f64>(col)?.ok()?;
        }
        let vtag = format!("{vec_prefix}[{}]", r + 1);
        let vcol = cat.col_index(&vtag)?;
        t[r] = row.parse::<f64>(vcol)?.ok()?;
    }
    Some(DMat4::from_cols(
        DVec4::new(m[0][0], m[1][0], m[2][0], 0.0),
        DVec4::new(m[0][1], m[1][1], m[2][1], 0.0),
        DVec4::new(m[0][2], m[1][2], m[2][2], 0.0),
        DVec4::new(t[0], t[1], t[2], 1.0),
    ))
}

// --- Atoms & Frames (`_atom_site`) --------------------------------------------------------------

/// Detects whether `_atom_site.B_iso_or_equiv` represents pLDDT confidence scores (ModelCIF /
/// AlphaFoldDB / Boltz / ESMFold).
fn detect_bfactor_kind(block: &CifBlock<'_>) -> BfactorKind {
    if let Some(metric) = block.category("ma_qa_metric") {
        let type_col = metric.col_index("type");
        let name_col = metric.col_index("name");
        let mentions_plddt = metric.rows().any(|r| {
            type_col
                .and_then(|c| r.str(c))
                .is_some_and(|s| s.to_ascii_lowercase().contains("plddt"))
                || name_col
                    .and_then(|c| r.str(c))
                    .is_some_and(|s| s.to_ascii_lowercase().contains("plddt"))
        });
        if mentions_plddt {
            return BfactorKind::Plddt;
        }
    }
    if block.category("ma_qa_metric_local").is_some() {
        return BfactorKind::Plddt;
    }
    BfactorKind::IsotropicB
}

/// Multi-key lookup index populated while reading model 0 of `_atom_site` to resolve `_struct_conn`
/// partner specifications (handling both polymers and non-polymers where `label_seq_id` is `.`).
#[derive(Default)]
struct AtomLookup<'a> {
    /// `(label_asym_id, auth_seq_id, ins_code, atom_name, alt_loc)`
    by_label_auth: HashMap<(&'a str, i32, Option<char>, &'a str, Option<char>), AtomIdx>,
    /// `(label_asym_id, label_seq_id, atom_name, alt_loc)`
    by_label_seq: HashMap<(&'a str, i32, &'a str, Option<char>), AtomIdx>,
    /// `(auth_asym_id, auth_seq_id, ins_code, atom_name, alt_loc)`
    by_auth: HashMap<(&'a str, i32, Option<char>, &'a str, Option<char>), AtomIdx>,
    /// Altloc-agnostic fallback for `(label_asym_id, auth_seq_id, ins_code, atom_name)`.
    by_label_auth_any_alt: HashMap<(&'a str, i32, Option<char>, &'a str), AtomIdx>,
    /// Altloc-agnostic fallback for `(label_asym_id, label_seq_id, atom_name)`.
    by_label_seq_any_alt: HashMap<(&'a str, i32, &'a str), AtomIdx>,
    /// Altloc-agnostic fallback for `(auth_asym_id, auth_seq_id, ins_code, atom_name)`.
    by_auth_any_alt: HashMap<(&'a str, i32, Option<char>, &'a str), AtomIdx>,
}

impl<'a> AtomLookup<'a> {
    #[allow(clippy::too_many_arguments)]
    fn insert(
        &mut self,
        label_asym: Option<&'a str>,
        auth_asym: &'a str,
        label_seq: Option<i32>,
        auth_seq: i32,
        ins_code: Option<char>,
        atom_name: &'a str,
        alt_loc: Option<char>,
        idx: AtomIdx,
    ) {
        if let Some(la) = label_asym {
            self.by_label_auth.entry((la, auth_seq, ins_code, atom_name, alt_loc)).or_insert(idx);
            self.by_label_auth_any_alt.entry((la, auth_seq, ins_code, atom_name)).or_insert(idx);
            if let Some(ls) = label_seq {
                self.by_label_seq.entry((la, ls, atom_name, alt_loc)).or_insert(idx);
                self.by_label_seq_any_alt.entry((la, ls, atom_name)).or_insert(idx);
            }
        }
        self.by_auth.entry((auth_asym, auth_seq, ins_code, atom_name, alt_loc)).or_insert(idx);
        self.by_auth_any_alt.entry((auth_asym, auth_seq, ins_code, atom_name)).or_insert(idx);
    }

    #[allow(clippy::too_many_arguments)]
    fn resolve(
        &self,
        label_asym: Option<&str>,
        auth_asym: Option<&str>,
        label_seq: Option<i32>,
        auth_seq: Option<i32>,
        ins_code: Option<char>,
        atom_name: &str,
        alt_loc: Option<char>,
    ) -> Option<AtomIdx> {
        if let (Some(la), Some(aseq)) = (label_asym, auth_seq) {
            if let Some(&idx) = self.by_label_auth.get(&(la, aseq, ins_code, atom_name, alt_loc)) {
                return Some(idx);
            }
            if alt_loc.is_none()
                && let Some(&idx) = self.by_label_auth_any_alt.get(&(la, aseq, ins_code, atom_name))
            {
                return Some(idx);
            }
        }
        if let (Some(la), Some(lseq)) = (label_asym, label_seq) {
            if let Some(&idx) = self.by_label_seq.get(&(la, lseq, atom_name, alt_loc)) {
                return Some(idx);
            }
            if alt_loc.is_none()
                && let Some(&idx) = self.by_label_seq_any_alt.get(&(la, lseq, atom_name))
            {
                return Some(idx);
            }
        }
        if let (Some(aa), Some(aseq)) = (auth_asym, auth_seq) {
            if let Some(&idx) = self.by_auth.get(&(aa, aseq, ins_code, atom_name, alt_loc)) {
                return Some(idx);
            }
            if alt_loc.is_none()
                && let Some(&idx) = self.by_auth_any_alt.get(&(aa, aseq, ins_code, atom_name))
            {
                return Some(idx);
            }
        }
        None
    }
}

/// Parses `_atom_site` into chains, residues, atoms, coordinate frames, and `AtomLookup`.
#[allow(clippy::too_many_arguments)]
fn parse_atom_site<'a>(
    name: &str,
    cat: &CifCategory<'a>,
    options: &ReadOptions,
    entity_map: &HashMap<&'a str, EntityIdx>,
    unit_cell: Option<UnitCell>,
    b_factor_kind: BfactorKind,
    chains: &mut Vec<Chain>,
    residues: &mut Vec<Residue>,
    atoms: &mut Vec<Atom>,
    frames: &mut Vec<Frame>,
    lookup: &mut AtomLookup<'a>,
) -> Result<()> {
    if cat.is_empty() {
        return Err(StructureError::EmptyStructure { name: name.to_owned() });
    }

    // 1. Resolve column indices once outside the row loop.
    let require_col = |field: &str| {
        cat.col_index(field).ok_or_else(|| StructureError::MissingField {
            name: name.to_owned(),
            category: "atom_site".to_owned(),
            field: field.to_owned(),
            span: None,
        })
    };
    let x_col = require_col("Cartn_x")?;
    let y_col = require_col("Cartn_y")?;
    let z_col = require_col("Cartn_z")?;

    let group_col = cat.col_index("group_PDB");
    let id_col = cat.col_index("id");
    let elem_col = cat.col_index("type_symbol");
    let label_atom_col = cat.col_index("label_atom_id");
    let auth_atom_col = cat.col_index("auth_atom_id");
    let alt_col = cat.col_index("label_alt_id");
    let label_comp_col = cat.col_index("label_comp_id");
    let auth_comp_col = cat.col_index("auth_comp_id");
    let label_asym_col = cat.col_index("label_asym_id");
    let auth_asym_col = cat.col_index("auth_asym_id");
    let entity_col = cat.col_index("label_entity_id");
    let label_seq_col = cat.col_index("label_seq_id");
    let auth_seq_col = cat.col_index("auth_seq_id");
    let ins_col = cat.col_index("pdbx_PDB_ins_code");
    let occ_col = cat.col_index("occupancy");
    let b_col = cat.col_index("B_iso_or_equiv");
    let charge_col = cat.col_index("pdbx_formal_charge");
    let model_col = cat.col_index("pdbx_PDB_model_num");

    // 2. Partition rows into model slices (`model_num`, `row_start..row_end`) in file order.
    let mut model_ranges: Vec<(i32, usize, usize)> = Vec::new();
    for r in 0..cat.row_count() {
        let model_num = model_col
            .and_then(|c| cat.row(r).parse::<i32>(c))
            .and_then(std::result::Result::ok)
            .unwrap_or(1);
        match model_ranges.last_mut() {
            Some((m, _, end)) if *m == model_num => *end = r + 1,
            _ => model_ranges.push((model_num, r, r + 1)),
        }
    }
    let Some(&(first_model_num, first_start, first_end)) = model_ranges.first() else {
        return Err(StructureError::EmptyStructure { name: name.to_owned() });
    };

    // 3. Build topology + Frame 0 from the first model.
    let n_first = first_end - first_start;
    atoms.reserve(n_first);
    let mut coords = Vec::with_capacity(n_first);
    let mut b_factors = Vec::with_capacity(n_first);
    let mut occupancies = Vec::with_capacity(n_first);

    let mut cur_chain_key: Option<(Option<&'a str>, &'a str)> = None;
    let mut cur_res_key: Option<(Option<i32>, i32, Option<char>)> = None;

    for r in first_start..first_end {
        let row = cat.row(r);
        let pos = parse_coords(name, row, x_col, y_col, z_col)?;
        let b_fac = b_col
            .and_then(|c| row.parse::<f32>(c))
            .and_then(std::result::Result::ok)
            .unwrap_or(0.0);
        let occ = occ_col
            .and_then(|c| row.parse::<f32>(c))
            .and_then(std::result::Result::ok)
            .unwrap_or(1.0);

        let is_hetatm = group_col
            .and_then(|c| row.str(c))
            .is_some_and(|g| g.eq_ignore_ascii_case("HETATM"));
        let serial = id_col
            .and_then(|c| row.parse::<usize>(c))
            .and_then(std::result::Result::ok)
            .unwrap_or(r + 1);
        let atom_name = label_atom_col
            .and_then(|c| row.str(c))
            .or_else(|| auth_atom_col.and_then(|c| row.str(c)))
            .unwrap_or("");
        let element = elem_col
            .and_then(|c| row.str(c))
            .and_then(Element::from_symbol)
            .or_else(|| Element::from_symbol(atom_name))
            .unwrap_or(Element::Unknown);
        let alt_loc = alt_col.and_then(|c| row.str(c)).and_then(|s| s.chars().next());
        let formal_charge = charge_col
            .and_then(|c| row.str(c))
            .and_then(parse_formal_charge)
            .unwrap_or(0);

        let label_asym = label_asym_col.and_then(|c| row.str(c));
        let auth_asym = auth_asym_col
            .and_then(|c| row.str(c))
            .or(label_asym)
            .unwrap_or("");
        let label_seq = label_seq_col
            .and_then(|c| row.parse::<i32>(c))
            .and_then(std::result::Result::ok);
        let auth_seq = auth_seq_col
            .and_then(|c| row.parse::<i32>(c))
            .and_then(std::result::Result::ok)
            .or(label_seq)
            .unwrap_or(0);
        let ins_code = ins_col.and_then(|c| row.str(c)).and_then(|s| s.chars().next());
        let comp_id = label_comp_col
            .and_then(|c| row.str(c))
            .or_else(|| auth_comp_col.and_then(|c| row.str(c)))
            .unwrap_or("");
        let entity_idx = entity_col
            .and_then(|c| row.str(c))
            .and_then(|id| entity_map.get(id).copied());

        // Start a new chain when `(label_asym_id, auth_asym_id)` changes.
        let chain_key = (label_asym, auth_asym);
        let chain_changed = cur_chain_key != Some(chain_key);
        if chain_changed {
            if let Some(prev_chain) = chains.last_mut() {
                prev_chain.residue_range.1 = residues.len() as u32;
            }
            let chain_idx = ChainIdx(chains.len() as u32);
            let res_start = residues.len() as u32;
            chains.push(Chain {
                idx: chain_idx,
                auth_asym_id: ChainName::new(auth_asym),
                label_asym_id: label_asym.map(ChainName::new),
                residue_range: (res_start, res_start),
            });
            cur_chain_key = Some(chain_key);
            cur_res_key = None;
        }
        let chain_idx = ChainIdx((chains.len() - 1) as u32);

        // Start a new residue when the chain changes or `(label_seq, auth_seq, ins_code)` changes.
        let res_key = (label_seq, auth_seq, ins_code);
        if cur_res_key != Some(res_key) {
            if let Some(prev_res) = residues.last_mut() {
                prev_res.atom_range.1 = atoms.len() as u32;
            }
            let res_idx = ResidueIdx(residues.len() as u32);
            let atom_start = atoms.len() as u32;
            residues.push(Residue {
                idx: res_idx,
                chain_idx,
                entity_idx,
                auth_seq_id: auth_seq,
                label_seq_id: label_seq,
                ins_code,
                comp_id: comp_id.to_owned(),
                atom_range: (atom_start, atom_start),
            });
            cur_res_key = Some(res_key);
        }
        let residue_idx = ResidueIdx((residues.len() - 1) as u32);

        let atom_idx = AtomIdx(atoms.len() as u32);
        lookup.insert(
            label_asym,
            auth_asym,
            label_seq,
            auth_seq,
            ins_code,
            atom_name,
            alt_loc,
            atom_idx,
        );

        atoms.push(Atom {
            idx: atom_idx,
            residue_idx,
            chain_idx,
            serial,
            name: atom_name.to_owned(),
            element,
            alt_loc,
            formal_charge,
            is_hetatm,
        });
        coords.push(pos);
        b_factors.push(b_fac);
        occupancies.push(occ);
    }

    // Close the final residue and chain ranges.
    if let Some(last_res) = residues.last_mut() {
        last_res.atom_range.1 = atoms.len() as u32;
    }
    if let Some(last_chain) = chains.last_mut() {
        last_chain.residue_range.1 = residues.len() as u32;
    }

    if options.max_models != Some(0) {
        frames.push(Frame {
            model_num: first_model_num,
            coords,
            b_factors,
            b_factor_kind,
            occupancies,
            unit_cell,
            time_ps: None,
        });
    }

    // 4. Parse any additional models into subsequent `Frame`s (respecting `options.max_models`).
    let atom_count = atoms.len();
    for &(model_num, start, end) in model_ranges.iter().skip(1) {
        if let Some(limit) = options.max_models
            && frames.len() >= limit
        {
            break;
        }
        let count = end - start;
        if count != atom_count {
            if options.strictness == Strictness::Strict {
                return Err(StructureError::InvalidValue {
                    name: name.to_owned(),
                    category: "atom_site".to_owned(),
                    field: "pdbx_PDB_model_num".to_owned(),
                    value: format!(
                        "model {model_num} has {count} atoms, expected {atom_count} to match model {first_model_num}"
                    ),
                    span: None,
                });
            }
            continue;
        }

        let mut m_coords = Vec::with_capacity(atom_count);
        let mut m_bfactors = Vec::with_capacity(atom_count);
        let mut m_occ = Vec::with_capacity(atom_count);
        for r in start..end {
            let row = cat.row(r);
            m_coords.push(parse_coords(name, row, x_col, y_col, z_col)?);
            m_bfactors.push(
                b_col
                    .and_then(|c| row.parse::<f32>(c))
                    .and_then(std::result::Result::ok)
                    .unwrap_or(0.0),
            );
            m_occ.push(
                occ_col
                    .and_then(|c| row.parse::<f32>(c))
                    .and_then(std::result::Result::ok)
                    .unwrap_or(1.0),
            );
        }
        frames.push(Frame {
            model_num,
            coords: m_coords,
            b_factors: m_bfactors,
            b_factor_kind,
            occupancies: m_occ,
            unit_cell,
            time_ps: None,
        });
    }

    Ok(())
}

/// Parses `(Cartn_x, Cartn_y, Cartn_z)` from an `_atom_site` row into a [`DVec3`].
#[inline]
fn parse_coords(
    name: &str,
    row: CifRow<'_, '_>,
    x_col: usize,
    y_col: usize,
    z_col: usize,
) -> Result<DVec3> {
    let parse_one = |col: usize, field: &str| -> Result<f64> {
        row.parse::<f64>(col)
            .and_then(std::result::Result::ok)
            .ok_or_else(|| StructureError::InvalidValue {
                name: name.to_owned(),
                category: "atom_site".to_owned(),
                field: field.to_owned(),
                value: row.get(col).raw().to_owned(),
                span: None,
            })
    };
    Ok(DVec3::new(
        parse_one(x_col, "Cartn_x")?,
        parse_one(y_col, "Cartn_y")?,
        parse_one(z_col, "Cartn_z")?,
    ))
}

/// Parses formal charge strings (`"+2"`, `"-1"`, `"2"`, `"2+"`, `"1-"`).
fn parse_formal_charge(raw: &str) -> Option<i8> {
    let s = raw.trim();
    if let Ok(v) = s.parse::<i8>() {
        return Some(v);
    }
    if let Some(mag) = s.strip_suffix('+') {
        return mag.parse::<i8>().ok();
    }
    if let Some(mag) = s.strip_suffix('-') {
        return mag.parse::<i8>().ok().map(|v| -v);
    }
    None
}

// --- Explicit Connections (`_struct_conn`) ------------------------------------------------------

/// Parses `_struct_conn` rows into [`DepositedConnection`]s, preserving exact wwPDB connection
/// kinds, bond orders, distances, and crystallographic symmetry partner codes.
fn parse_struct_conn(cat: &CifCategory<'_>, lookup: &AtomLookup<'_>) -> Vec<DepositedConnection> {
    let Some(type_col) = cat.col_index("conn_type_id") else {
        return Vec::new();
    };

    let p1_label_asym = cat.col_index("ptnr1_label_asym_id");
    let p1_auth_asym = cat.col_index("ptnr1_auth_asym_id");
    let p1_label_seq = cat.col_index("ptnr1_label_seq_id");
    let p1_auth_seq = cat.col_index("ptnr1_auth_seq_id");
    let p1_ins = cat.col_index("pdbx_ptnr1_PDB_ins_code");
    let p1_atom = cat
        .col_index("ptnr1_label_atom_id")
        .or_else(|| cat.col_index("ptnr1_auth_atom_id"));
    let p1_alt = cat.col_index("pdbx_ptnr1_label_alt_id");
    let p1_sym = cat.col_index("ptnr1_symmetry");

    let p2_label_asym = cat.col_index("ptnr2_label_asym_id");
    let p2_auth_asym = cat.col_index("ptnr2_auth_asym_id");
    let p2_label_seq = cat.col_index("ptnr2_label_seq_id");
    let p2_auth_seq = cat.col_index("ptnr2_auth_seq_id");
    let p2_ins = cat.col_index("pdbx_ptnr2_PDB_ins_code");
    let p2_atom = cat
        .col_index("ptnr2_label_atom_id")
        .or_else(|| cat.col_index("ptnr2_auth_atom_id"));
    let p2_alt = cat.col_index("pdbx_ptnr2_label_alt_id");
    let p2_sym = cat.col_index("ptnr2_symmetry");

    let order_col = cat.col_index("pdbx_value_order");
    let dist_col = cat.col_index("pdbx_dist_value");

    let (Some(p1_atom), Some(p2_atom)) = (p1_atom, p2_atom) else {
        return Vec::new();
    };

    let mut connections = Vec::with_capacity(cat.row_count());
    for row in cat.rows() {
        let Some(conn_type) = row.str(type_col) else {
            continue;
        };
        let (Some(a_name), Some(b_name)) = (row.str(p1_atom), row.str(p2_atom)) else {
            continue;
        };

        let a = lookup.resolve(
            p1_label_asym.and_then(|c| row.str(c)),
            p1_auth_asym.and_then(|c| row.str(c)),
            p1_label_seq.and_then(|c| row.parse::<i32>(c)).and_then(std::result::Result::ok),
            p1_auth_seq.and_then(|c| row.parse::<i32>(c)).and_then(std::result::Result::ok),
            p1_ins.and_then(|c| row.str(c)).and_then(|s| s.chars().next()),
            a_name,
            p1_alt.and_then(|c| row.str(c)).and_then(|s| s.chars().next()),
        );
        let b = lookup.resolve(
            p2_label_asym.and_then(|c| row.str(c)),
            p2_auth_asym.and_then(|c| row.str(c)),
            p2_label_seq.and_then(|c| row.parse::<i32>(c)).and_then(std::result::Result::ok),
            p2_auth_seq.and_then(|c| row.parse::<i32>(c)).and_then(std::result::Result::ok),
            p2_ins.and_then(|c| row.str(c)).and_then(|s| s.chars().next()),
            b_name,
            p2_alt.and_then(|c| row.str(c)).and_then(|s| s.chars().next()),
        );
        let (Some(a), Some(b)) = (a, b) else {
            continue;
        };

        let sym_a = p1_sym
            .and_then(|c| row.str(c))
            .and_then(SymmetryCode::parse)
            .unwrap_or(SymmetryCode::IDENTITY);
        let sym_b = p2_sym
            .and_then(|c| row.str(c))
            .and_then(SymmetryCode::parse)
            .unwrap_or(SymmetryCode::IDENTITY);
        let order = order_col.and_then(|c| row.str(c)).and_then(parse_bond_order);
        let dist_a = dist_col
            .and_then(|c| row.parse::<f32>(c))
            .and_then(std::result::Result::ok);

        connections.push(DepositedConnection {
            a,
            b,
            kind: parse_connection_kind(conn_type),
            sym_a,
            sym_b,
            order,
            dist_a,
        });
    }
    connections
}

/// Maps `_struct_conn.conn_type_id` (case-insensitive) to [`ConnectionKind`].
fn parse_connection_kind(raw: &str) -> ConnectionKind {
    match raw.to_ascii_lowercase().as_str() {
        "covale" => ConnectionKind::Covalent,
        "covale_base" => ConnectionKind::CovalentBase,
        "covale_phosphate" => ConnectionKind::CovalentPhosphate,
        "covale_sugar" => ConnectionKind::CovalentSugar,
        "disulf" => ConnectionKind::Disulfide,
        "hydrog" => ConnectionKind::Hydrogen,
        "metalc" => ConnectionKind::MetalCoordination,
        "mismat" => ConnectionKind::Mismatch,
        "modres" => ConnectionKind::ModRes,
        "saltbr" => ConnectionKind::SaltBridge,
        _ => ConnectionKind::Other(raw.to_owned()),
    }
}

/// Maps `_struct_conn.pdbx_value_order` (case-insensitive) to [`BondOrder`].
fn parse_bond_order(raw: &str) -> Option<BondOrder> {
    match raw.to_ascii_lowercase().as_str() {
        "sing" | "single" => Some(BondOrder::Single),
        "doub" | "double" => Some(BondOrder::Double),
        "trip" | "triple" => Some(BondOrder::Triple),
        "arom" | "aromatic" | "delo" => Some(BondOrder::Aromatic),
        _ => None,
    }
}

// --- Inline CCD Component Harvesting ------------------------------------------------------------

/// Harvests standalone `data_<COMP_ID>` CIF blocks from any `_chem_comp_atom` (and matching
/// `_chem_comp` / `_chem_comp_bond`) tables inside `block`.
///
/// Standard PDB mmCIF structure blocks contain only `_chem_comp` summaries without
/// `_chem_comp_atom`; those return an empty vector with zero allocation.
fn harvest_inline_components_from_block(block: &CifBlock<'_>) -> Vec<(String, String)> {
    let Some(atom_cat) = block.category("chem_comp_atom") else {
        return Vec::new();
    };
    if atom_cat.is_empty() {
        return Vec::new();
    }

    // 1. Group `_chem_comp_atom` rows by normalized uppercase `comp_id` in order of appearance.
    let fallback_id = block
        .category("chem_comp")
        .and_then(|c| c.str_value("id"))
        .or_else(|| {
            let stripped = block.name.strip_prefix("comp_").unwrap_or(block.name);
            (!stripped.is_empty()).then_some(stripped)
        });
    let atom_comp_col = atom_cat.col_index("comp_id");

    let mut comp_order: Vec<String> = Vec::new();
    let mut atom_rows: HashMap<String, Vec<usize>> = HashMap::new();
    for (row_idx, row) in atom_cat.rows().enumerate() {
        let raw_id = atom_comp_col.and_then(|c| row.str(c)).or(fallback_id);
        let Some(raw_id) = raw_id else {
            continue;
        };
        let id = raw_id.trim().to_ascii_uppercase();
        if id.is_empty() {
            continue;
        }
        atom_rows
            .entry(id.clone())
            .or_insert_with(|| {
                comp_order.push(id);
                Vec::new()
            })
            .push(row_idx);
    }
    if comp_order.is_empty() {
        return Vec::new();
    }

    // 2. Index optional `_chem_comp` metadata rows by uppercase `id`.
    let meta_cat = block.category("chem_comp");
    let mut meta_rows: HashMap<String, usize> = HashMap::new();
    if let Some(cat) = meta_cat {
        let id_col = cat.col_index("id");
        for (row_idx, row) in cat.rows().enumerate() {
            if let Some(raw_id) = id_col.and_then(|c| row.str(c)).or(fallback_id) {
                let id = raw_id.trim().to_ascii_uppercase();
                if !id.is_empty() {
                    meta_rows.entry(id).or_insert(row_idx);
                }
            }
        }
    }

    // 3. Index optional `_chem_comp_bond` rows by uppercase `comp_id`.
    let bond_cat = block.category("chem_comp_bond");
    let mut bond_rows: HashMap<String, Vec<usize>> = HashMap::new();
    if let Some(cat) = bond_cat {
        let comp_col = cat.col_index("comp_id");
        for (row_idx, row) in cat.rows().enumerate() {
            let raw_id = comp_col.and_then(|c| row.str(c)).or_else(|| {
                (comp_order.len() == 1).then(|| comp_order[0].as_str()).or(fallback_id)
            });
            if let Some(raw_id) = raw_id {
                let id = raw_id.trim().to_ascii_uppercase();
                if !id.is_empty() {
                    bond_rows.entry(id).or_default().push(row_idx);
                }
            }
        }
    }

    // 4. Emit one valid, standalone `data_<COMP_ID>` block per component.
    let mut out = Vec::with_capacity(comp_order.len());
    for comp_id in comp_order {
        let mut text = String::new();
        text.push_str("data_");
        text.push_str(&comp_id);
        text.push('\n');

        if let (Some(cat), Some(&row_idx)) = (meta_cat, meta_rows.get(&comp_id)) {
            let row = cat.row(row_idx);
            for (col_idx, col_name) in cat.columns.iter().enumerate() {
                text.push_str("_chem_comp.");
                text.push_str(col_name);
                text.push(' ');
                write_cif_value(&mut text, row.get(col_idx));
                text.push('\n');
            }
        } else {
            text.push_str("_chem_comp.id ");
            write_cif_value(&mut text, CifValue::Value(&comp_id));
            text.push('\n');
        }

        if let Some(indices) = atom_rows.get(&comp_id) {
            write_cif_loop(&mut text, "chem_comp_atom", atom_cat, indices);
        }
        if let (Some(cat), Some(indices)) = (bond_cat, bond_rows.get(&comp_id))
            && !indices.is_empty()
        {
            write_cif_loop(&mut text, "chem_comp_bond", cat, indices);
        }

        out.push((comp_id, text));
    }
    out
}

/// Merges `incoming` inline components into `dst`, replacing any existing block with the same ID
/// while preserving insertion order.
fn merge_inline_components(dst: &mut Vec<(String, String)>, incoming: Vec<(String, String)>) {
    for (id, text) in incoming {
        if let Some(existing) = dst.iter_mut().find(|(k, _)| *k == id) {
            existing.1 = text;
        } else {
            dst.push((id, text));
        }
    }
}

/// Formats a subset of rows from `cat` as a CIF `loop_` table.
fn write_cif_loop(out: &mut String, category_name: &str, cat: &CifCategory<'_>, rows: &[usize]) {
    out.push_str("loop_\n");
    for col_name in &cat.columns {
        out.push('_');
        out.push_str(category_name);
        out.push('.');
        out.push_str(col_name);
        out.push('\n');
    }
    for &row_idx in rows {
        let row = cat.row(row_idx);
        for col_idx in 0..cat.columns.len() {
            if col_idx > 0 {
                out.push(' ');
            }
            write_cif_value(out, row.get(col_idx));
        }
        out.push('\n');
    }
}

/// Appends `val` to `out` with valid CIF 1.1 quoting when needed.
fn write_cif_value(out: &mut String, val: CifValue<'_>) {
    match val {
        CifValue::Inapplicable => out.push('.'),
        CifValue::Missing => out.push('?'),
        CifValue::Value(s) => {
            if s.is_empty() {
                out.push_str("''");
            } else if s.contains('\n') || s.contains('\r') {
                out.push_str("\n;");
                out.push_str(s);
                out.push_str("\n;");
            } else if needs_cif_quoting(s) {
                if !s.contains('\'') {
                    out.push('\'');
                    out.push_str(s);
                    out.push('\'');
                } else if !s.contains('"') {
                    out.push('"');
                    out.push_str(s);
                    out.push('"');
                } else {
                    out.push_str("\n;");
                    out.push_str(s);
                    out.push_str("\n;");
                }
            } else {
                out.push_str(s);
            }
        }
    }
}

/// Returns true if `s` must be quoted to remain an unambiguous CIF 1.1 data value.
fn needs_cif_quoting(s: &str) -> bool {
    if s == "." || s == "?" {
        return true;
    }
    let first = s.as_bytes()[0];
    if matches!(first, b'_' | b'#' | b'$' | b'\'' | b'"' | b'[' | b']' | b';') {
        return true;
    }
    if s.bytes().any(|b| b.is_ascii_whitespace() || b == b'\'' || b == b'"') {
        return true;
    }
    let lower = s.to_ascii_lowercase();
    lower.starts_with("data_")
        || lower.starts_with("save_")
        || matches!(lower.as_str(), "loop_" | "stop_" | "global_")
}

