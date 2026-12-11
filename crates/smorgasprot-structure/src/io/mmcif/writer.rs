//! Native PDBx/mmCIF (v50) writer serializing [`Structure`] into valid STAR / CIF 1.1 text.
//!
//! ## Summary
//! Serializes every section of a [`Structure`] into lossless PDBx/mmCIF text using the shared
//! STAR/CIF quoting helpers in [`crate::io::mmcif::document`]:
//! - `_entry`, `_entity`, `_entity_poly_seq`
//! - `_cell`, `_symmetry`, `_atom_sites` (`SCALE`), `_database_PDB_matrix` (`ORIGX`),
//!   `_struct_ncs_oper` (`MTRIX`)
//! - `_pdbx_struct_assembly`, `_pdbx_struct_assembly_gen`, `_pdbx_struct_oper_list`
//! - `_struct_conf`, `_struct_sheet_range`
//! - `_struct_conn` (with full wwPDB [`ConnectionKind`], [`crate::crystal::SymmetryCode`], bond
//!   order, and deposited distance)
//! - `_ma_qa_metric` (when [`BfactorKind::Plddt`])
//! - `_atom_site` (multi-model, preserving both `label_*` and `auth_*` identifiers, formal
//!   charges, alternate conformations, and insertion codes)
//! - Embedded `Structure::inline_components` appended as standalone `data_<COMP_ID>` blocks
//!
//! ## Considerations
//! - **Direct streaming into a single `String`**: Writing `_atom_site` directly avoids allocating
//!   an intermediate `CifDocument` for 100k+ atom structures, while reusing
//!   [`crate::io::mmcif::document::write_cif_str`] for strict STAR / CIF 1.1 quoting compliance.
//! - **Lossless identifiers**: Never truncates 5-character CCD IDs, multi-character chain IDs,
//!   or >99,999 atom serials.
//!
//! ## References
//! - Official PDBx/mmCIF dictionary: https://mmcif.wwpdb.org/pdbx-mmcif-home-page.html

use std::collections::HashSet;
use std::fmt::Write as _;

use glam::DMat4;

use crate::crystal::{AssemblyDef, CrystalInfo, StructOper};
use crate::error::Result;
use crate::io::mmcif::document::write_cif_str;
use crate::model::{
    BfactorKind, BondOrder, ConnectionKind, DepositedSecStructKind, EntityKind, HelixClass,
    Structure,
};

/// Serializes `structure` as valid PDBx/mmCIF (STAR / CIF 1.1) text.
pub fn write(structure: &Structure) -> Result<String> {
    // Pre-size buffer roughly (~110 bytes per atom per frame + header overhead).
    let est_bytes = 2048 + structure.atoms.len() * structure.frames.len().max(1) * 110;
    let mut out = String::with_capacity(est_bytes);

    let block_name = sanitize_block_name(&structure.name);
    let _ = writeln!(out, "data_{block_name}");
    out.push_str("#\n");
    out.push_str("_entry.id ");
    write_cif_str(&mut out, &block_name);
    out.push_str("\n#\n");

    // 1. Entities (`_entity` + `_entity_poly_seq`).
    write_entities(&mut out, structure);

    // 2. Crystallography (`_cell`, `_symmetry`, `_atom_sites`, `_database_PDB_matrix`, NCS).
    if let Some(crystal) = &structure.crystal {
        write_crystal(&mut out, &block_name, crystal);
    }

    // 3. Biological assemblies (`_pdbx_struct_assembly*` + `_pdbx_struct_oper_list`).
    if !structure.assemblies.is_empty() {
        write_assemblies(&mut out, &structure.assemblies);
    }

    // 4. Deposited secondary structure (`_struct_conf` + `_struct_sheet_range`).
    if !structure.deposited_sec_struct.is_empty() {
        write_sec_struct(&mut out, structure);
    }

    // 5. Explicit connections (`_struct_conn`).
    if !structure.deposited_connections.is_empty() {
        write_struct_conn(&mut out, structure);
    }

    // 6. ModelCIF pLDDT marker when `BfactorKind::Plddt`.
    if structure.first_frame().is_some_and(|f| f.b_factor_kind == BfactorKind::Plddt) {
        out.push_str(
            "_ma_qa_metric.id 1\n\
             _ma_qa_metric.name pLDDT\n\
             _ma_qa_metric.type pLDDT\n\
             _ma_qa_metric.mode local\n#\n",
        );
    }

    // 7. Atomic coordinates and topology (`_atom_site`) across all frames.
    if !structure.atoms.is_empty() && !structure.frames.is_empty() {
        write_atom_site(&mut out, structure);
    }

    // 8. Append any embedded inline CCD component definitions as additional `data_` blocks.
    for (_, block_text) in &structure.inline_components {
        out.push_str(block_text);
        if !block_text.ends_with('\n') {
            out.push('\n');
        }
    }

    Ok(out)
}

/// Produces a valid CIF `data_<name>` identifier (non-empty, ASCII non-whitespace).
fn sanitize_block_name(raw: &str) -> String {
    let cleaned: String = raw
        .chars()
        .filter(|c| c.is_ascii_graphic())
        .collect();
    if cleaned.is_empty() { "structure".to_owned() } else { cleaned }
}

// --- Entities -----------------------------------------------------------------------------------

fn write_entities(out: &mut String, structure: &Structure) {
    if structure.entities.is_empty() {
        return;
    }
    out.push_str(
        "loop_\n\
         _entity.id\n\
         _entity.type\n\
         _entity.pdbx_description\n",
    );
    for ent in &structure.entities {
        write_cif_str(out, &ent.id);
        out.push(' ');
        out.push_str(entity_kind_str(ent.kind));
        out.push(' ');
        match &ent.description {
            Some(desc) => write_cif_str(out, desc),
            None => out.push('?'),
        }
        out.push('\n');
    }
    out.push_str("#\n");

    let has_poly_seq = structure.entities.iter().any(|e| !e.polymer_seq.is_empty());
    if has_poly_seq {
        out.push_str(
            "loop_\n\
             _entity_poly_seq.entity_id\n\
             _entity_poly_seq.num\n\
             _entity_poly_seq.mon_id\n\
             _entity_poly_seq.hetero\n",
        );
        for ent in &structure.entities {
            for (idx, mon) in ent.polymer_seq.iter().enumerate() {
                write_cif_str(out, &ent.id);
                let _ = write!(out, " {} ", idx + 1);
                write_cif_str(out, mon);
                out.push_str(" n\n");
            }
        }
        out.push_str("#\n");
    }
}

fn entity_kind_str(kind: EntityKind) -> &'static str {
    match kind {
        EntityKind::Polymer => "polymer",
        EntityKind::NonPolymer => "non-polymer",
        EntityKind::Branched => "branched",
        EntityKind::Water => "water",
        EntityKind::Macrolide => "macrolide",
        EntityKind::Unknown => "?",
    }
}

// --- Crystallography ----------------------------------------------------------------------------

fn write_crystal(out: &mut String, entry_id: &str, crystal: &CrystalInfo) {
    if let Some(uc) = &crystal.unit_cell {
        let _ = writeln!(out, "_cell.entry_id {entry_id}");
        let _ = writeln!(out, "_cell.length_a {:.3}", uc.a);
        let _ = writeln!(out, "_cell.length_b {:.3}", uc.b);
        let _ = writeln!(out, "_cell.length_c {:.3}", uc.c);
        let _ = writeln!(out, "_cell.angle_alpha {:.2}", uc.alpha_deg);
        let _ = writeln!(out, "_cell.angle_beta {:.2}", uc.beta_deg);
        let _ = writeln!(out, "_cell.angle_gamma {:.2}", uc.gamma_deg);
        out.push_str("#\n");
    }

    if let Some(sg) = &crystal.space_group {
        let _ = writeln!(out, "_symmetry.entry_id {entry_id}");
        out.push_str("_symmetry.space_group_name_H-M ");
        write_cif_str(out, &sg.hm_symbol);
        out.push('\n');
        if let Some(num) = sg.it_number {
            let _ = writeln!(out, "_symmetry.Int_Tables_number {num}");
        }
        if let Some(hall) = &sg.hall_symbol {
            out.push_str("_symmetry.space_group_name_Hall ");
            write_cif_str(out, hall);
            out.push('\n');
        }
        out.push_str("#\n");
    }

    if let Some(scale) = &crystal.scale {
        write_kv_mat3x4(out, "_atom_sites.fract_transf_matrix", "_atom_sites.fract_transf_vector", scale);
        out.push_str("#\n");
    }

    if let Some(origx) = &crystal.origx {
        write_kv_mat3x4(
            out,
            "_database_PDB_matrix.origx",
            "_database_PDB_matrix.origx_vector",
            origx,
        );
        out.push_str("#\n");
    }

    if !crystal.ncs_ops.is_empty() {
        out.push_str(
            "loop_\n\
             _struct_ncs_oper.id\n\
             _struct_ncs_oper.code\n\
             _struct_ncs_oper.matrix[1][1]\n\
             _struct_ncs_oper.matrix[1][2]\n\
             _struct_ncs_oper.matrix[1][3]\n\
             _struct_ncs_oper.vector[1]\n\
             _struct_ncs_oper.matrix[2][1]\n\
             _struct_ncs_oper.matrix[2][2]\n\
             _struct_ncs_oper.matrix[2][3]\n\
             _struct_ncs_oper.vector[2]\n\
             _struct_ncs_oper.matrix[3][1]\n\
             _struct_ncs_oper.matrix[3][2]\n\
             _struct_ncs_oper.matrix[3][3]\n\
             _struct_ncs_oper.vector[3]\n",
        );
        for op in &crystal.ncs_ops {
            write_cif_str(out, &op.id);
            out.push(' ');
            out.push_str(if op.is_given { "given" } else { "generate" });
            write_inline_mat3x4(out, &op.matrix);
            out.push('\n');
        }
        out.push_str("#\n");
    }
}

fn write_kv_mat3x4(out: &mut String, mat_prefix: &str, vec_prefix: &str, mat: &DMat4) {
    for r in 0..3 {
        let r1 = r + 1;
        let _ = writeln!(out, "{mat_prefix}[{r1}][1] {:.6}", mat.col(0)[r]);
        let _ = writeln!(out, "{mat_prefix}[{r1}][2] {:.6}", mat.col(1)[r]);
        let _ = writeln!(out, "{mat_prefix}[{r1}][3] {:.6}", mat.col(2)[r]);
    }
    for r in 0..3 {
        let _ = writeln!(out, "{vec_prefix}[{}] {:.6}", r + 1, mat.w_axis[r]);
    }
}

fn write_inline_mat3x4(out: &mut String, mat: &DMat4) {
    for r in 0..3 {
        let _ = write!(
            out,
            " {:.10} {:.10} {:.10} {:.10}",
            mat.col(0)[r],
            mat.col(1)[r],
            mat.col(2)[r],
            mat.w_axis[r],
        );
    }
}

// --- Biological Assemblies ----------------------------------------------------------------------

fn write_assemblies(out: &mut String, assemblies: &[AssemblyDef]) {
    // 1. `_pdbx_struct_assembly`
    out.push_str(
        "loop_\n\
         _pdbx_struct_assembly.id\n\
         _pdbx_struct_assembly.details\n",
    );
    for asm in assemblies {
        write_cif_str(out, &asm.id);
        out.push(' ');
        match &asm.details {
            Some(details) => write_cif_str(out, details),
            None => out.push('?'),
        }
        out.push('\n');
    }
    out.push_str("#\n");

    // 2. `_pdbx_struct_assembly_gen`
    let has_gens = assemblies.iter().any(|a| !a.generators.is_empty());
    if has_gens {
        out.push_str(
            "loop_\n\
             _pdbx_struct_assembly_gen.assembly_id\n\
             _pdbx_struct_assembly_gen.oper_expression\n\
             _pdbx_struct_assembly_gen.asym_id_list\n",
        );
        for asm in assemblies {
            for rule in &asm.generators {
                write_cif_str(out, &asm.id);
                out.push(' ');
                write_cif_str(out, &rule.oper_expression);
                out.push(' ');
                let asym_list: String = rule
                    .asym_ids
                    .iter()
                    .map(|c| c.as_str())
                    .collect::<Vec<_>>()
                    .join(",");
                write_cif_str(out, &asym_list);
                out.push('\n');
            }
        }
        out.push_str("#\n");
    }

    // 3. `_pdbx_struct_oper_list` (deduplicated by operator ID across all assemblies).
    let mut seen_ops: HashSet<&str> = HashSet::new();
    let mut unique_ops: Vec<&StructOper> = Vec::new();
    for asm in assemblies {
        for op in &asm.operators {
            if seen_ops.insert(op.id.as_str()) {
                unique_ops.push(op);
            }
        }
    }
    if !unique_ops.is_empty() {
        out.push_str(
            "loop_\n\
             _pdbx_struct_oper_list.id\n\
             _pdbx_struct_oper_list.type\n\
             _pdbx_struct_oper_list.matrix[1][1]\n\
             _pdbx_struct_oper_list.matrix[1][2]\n\
             _pdbx_struct_oper_list.matrix[1][3]\n\
             _pdbx_struct_oper_list.vector[1]\n\
             _pdbx_struct_oper_list.matrix[2][1]\n\
             _pdbx_struct_oper_list.matrix[2][2]\n\
             _pdbx_struct_oper_list.matrix[2][3]\n\
             _pdbx_struct_oper_list.vector[2]\n\
             _pdbx_struct_oper_list.matrix[3][1]\n\
             _pdbx_struct_oper_list.matrix[3][2]\n\
             _pdbx_struct_oper_list.matrix[3][3]\n\
             _pdbx_struct_oper_list.vector[3]\n",
        );
        for op in unique_ops {
            write_cif_str(out, &op.id);
            out.push_str(" 'crystal symmetry operation'");
            write_inline_mat3x4(out, &op.matrix);
            out.push('\n');
        }
        out.push_str("#\n");
    }
}

// --- Secondary Structure ------------------------------------------------------------------------

fn write_sec_struct(out: &mut String, structure: &Structure) {
    let confs: Vec<_> = structure
        .deposited_sec_struct
        .iter()
        .filter(|s| s.kind != DepositedSecStructKind::Sheet)
        .collect();
    if !confs.is_empty() {
        out.push_str(
            "loop_\n\
             _struct_conf.conf_type_id\n\
             _struct_conf.id\n\
             _struct_conf.beg_auth_asym_id\n\
             _struct_conf.beg_auth_seq_id\n\
             _struct_conf.end_auth_asym_id\n\
             _struct_conf.end_auth_seq_id\n",
        );
        for (i, ss) in confs.iter().enumerate() {
            let type_id = match ss.kind {
                DepositedSecStructKind::Helix(HelixClass::Alpha) => "HELX_RH_AL_P",
                DepositedSecStructKind::Helix(HelixClass::ThreeTen) => "HELX_RH_3T_P",
                DepositedSecStructKind::Helix(HelixClass::Pi) => "HELX_RH_PI_P",
                DepositedSecStructKind::Helix(HelixClass::LeftHandedAlpha) => "HELX_LH_AL_P",
                DepositedSecStructKind::Helix(HelixClass::PolyProline) => "HELX_RH_PP_P",
                DepositedSecStructKind::Helix(HelixClass::Other) => "HELX_P",
                DepositedSecStructKind::Turn => "TURN_TY1_P",
                DepositedSecStructKind::Bend => "BEND",
                DepositedSecStructKind::Sheet => unreachable!(),
            };
            let _ = write!(out, "{type_id} CONF{} ", i + 1);
            write_cif_str(out, ss.chain_id.as_str());
            let _ = write!(out, " {} ", ss.start_seq);
            write_cif_str(out, ss.chain_id.as_str());
            let _ = writeln!(out, " {}", ss.end_seq);
        }
        out.push_str("#\n");
    }

    let sheets: Vec<_> = structure
        .deposited_sec_struct
        .iter()
        .filter(|s| s.kind == DepositedSecStructKind::Sheet)
        .collect();
    if !sheets.is_empty() {
        out.push_str(
            "loop_\n\
             _struct_sheet_range.sheet_id\n\
             _struct_sheet_range.id\n\
             _struct_sheet_range.beg_auth_asym_id\n\
             _struct_sheet_range.beg_auth_seq_id\n\
             _struct_sheet_range.end_auth_asym_id\n\
             _struct_sheet_range.end_auth_seq_id\n",
        );
        for (i, ss) in sheets.iter().enumerate() {
            let _ = write!(out, "S1 {} ", i + 1);
            write_cif_str(out, ss.chain_id.as_str());
            let _ = write!(out, " {} ", ss.start_seq);
            write_cif_str(out, ss.chain_id.as_str());
            let _ = writeln!(out, " {}", ss.end_seq);
        }
        out.push_str("#\n");
    }
}

// --- Explicit Connections (`_struct_conn`) ------------------------------------------------------

fn write_struct_conn(out: &mut String, structure: &Structure) {
    out.push_str(
        "loop_\n\
         _struct_conn.id\n\
         _struct_conn.conn_type_id\n\
         _struct_conn.ptnr1_label_asym_id\n\
         _struct_conn.ptnr1_label_comp_id\n\
         _struct_conn.ptnr1_label_seq_id\n\
         _struct_conn.ptnr1_label_atom_id\n\
         _struct_conn.pdbx_ptnr1_label_alt_id\n\
         _struct_conn.ptnr1_auth_asym_id\n\
         _struct_conn.ptnr1_auth_seq_id\n\
         _struct_conn.pdbx_ptnr1_PDB_ins_code\n\
         _struct_conn.ptnr1_symmetry\n\
         _struct_conn.ptnr2_label_asym_id\n\
         _struct_conn.ptnr2_label_comp_id\n\
         _struct_conn.ptnr2_label_seq_id\n\
         _struct_conn.ptnr2_label_atom_id\n\
         _struct_conn.pdbx_ptnr2_label_alt_id\n\
         _struct_conn.ptnr2_auth_asym_id\n\
         _struct_conn.ptnr2_auth_seq_id\n\
         _struct_conn.pdbx_ptnr2_PDB_ins_code\n\
         _struct_conn.ptnr2_symmetry\n\
         _struct_conn.pdbx_value_order\n\
         _struct_conn.pdbx_dist_value\n",
    );

    for (i, conn) in structure.deposited_connections.iter().enumerate() {
        let kind_str = connection_kind_str(&conn.kind);
        let _ = write!(out, "conn{} ", i + 1);
        write_cif_str(out, kind_str);

        for (atom_idx, sym) in [(conn.a, conn.sym_a), (conn.b, conn.sym_b)] {
            let atom = structure.atom(atom_idx);
            let res = structure.residue(atom.residue_idx);
            let chain = structure.chain(atom.chain_idx);
            let label_asym = chain.label_asym_id.as_deref().unwrap_or(chain.auth_asym_id.as_str());

            out.push(' ');
            write_cif_str(out, label_asym);
            out.push(' ');
            write_cif_str(out, &res.comp_id);
            match res.label_seq_id {
                Some(seq) => {
                    let _ = write!(out, " {seq}");
                }
                None => out.push_str(" ."),
            }
            out.push(' ');
            write_cif_str(out, &atom.name);
            match atom.alt_loc {
                Some(ch) => {
                    out.push(' ');
                    out.push(ch);
                }
                None => out.push_str(" ?"),
            }
            out.push(' ');
            write_cif_str(out, chain.auth_asym_id.as_str());
            let _ = write!(out, " {}", res.auth_seq_id);
            match res.ins_code {
                Some(ch) => {
                    out.push(' ');
                    out.push(ch);
                }
                None => out.push_str(" ?"),
            }
            let _ = write!(out, " {sym}");
        }

        out.push(' ');
        match conn.order {
            Some(BondOrder::Single) => out.push_str("SING"),
            Some(BondOrder::Double) => out.push_str("DOUB"),
            Some(BondOrder::Triple) => out.push_str("TRIP"),
            Some(BondOrder::Aromatic) => out.push_str("AROM"),
            None => out.push('?'),
        }
        match conn.dist_a {
            Some(d) => {
                let _ = writeln!(out, " {d:.3}");
            }
            None => out.push_str(" ?\n"),
        }
    }
    out.push_str("#\n");
}

fn connection_kind_str(kind: &ConnectionKind) -> &str {
    match kind {
        ConnectionKind::Covalent => "covale",
        ConnectionKind::CovalentBase => "covale_base",
        ConnectionKind::CovalentPhosphate => "covale_phosphate",
        ConnectionKind::CovalentSugar => "covale_sugar",
        ConnectionKind::Disulfide => "disulf",
        ConnectionKind::Hydrogen => "hydrog",
        ConnectionKind::MetalCoordination => "metalc",
        ConnectionKind::Mismatch => "mismat",
        ConnectionKind::ModRes => "modres",
        ConnectionKind::SaltBridge => "saltbr",
        ConnectionKind::Other(s) => s.as_str(),
    }
}

// --- Atomic Coordinates (`_atom_site`) ----------------------------------------------------------

fn write_atom_site(out: &mut String, structure: &Structure) {
    out.push_str(
        "loop_\n\
         _atom_site.group_PDB\n\
         _atom_site.id\n\
         _atom_site.type_symbol\n\
         _atom_site.label_atom_id\n\
         _atom_site.label_alt_id\n\
         _atom_site.label_comp_id\n\
         _atom_site.label_asym_id\n\
         _atom_site.label_entity_id\n\
         _atom_site.label_seq_id\n\
         _atom_site.pdbx_PDB_ins_code\n\
         _atom_site.Cartn_x\n\
         _atom_site.Cartn_y\n\
         _atom_site.Cartn_z\n\
         _atom_site.occupancy\n\
         _atom_site.B_iso_or_equiv\n\
         _atom_site.pdbx_formal_charge\n\
         _atom_site.auth_seq_id\n\
         _atom_site.auth_comp_id\n\
         _atom_site.auth_asym_id\n\
         _atom_site.auth_atom_id\n\
         _atom_site.pdbx_PDB_model_num\n",
    );

    let mut serial = 1usize;
    for frame in &structure.frames {
        for (i, atom) in structure.atoms.iter().enumerate() {
            let res = structure.residue(atom.residue_idx);
            let chain = structure.chain(atom.chain_idx);
            let pos = frame.coords[i];
            let occ = frame.occupancies[i];
            let bfac = frame.b_factors[i];

            let group = if atom.is_hetatm { "HETATM" } else { "ATOM" };
            let elem = if atom.element.is_known() { atom.element.symbol() } else { "X" };
            let label_asym = chain.label_asym_id.as_deref().unwrap_or(chain.auth_asym_id.as_str());
            let entity_id = res
                .entity_idx
                .and_then(|e| structure.entities.get(e.0 as usize))
                .map(|e| e.id.as_str())
                .unwrap_or("1");

            let _ = write!(out, "{group} {serial} {elem} ");
            write_cif_str(out, &atom.name);
            match atom.alt_loc {
                Some(ch) => {
                    out.push(' ');
                    out.push(ch);
                }
                None => out.push_str(" ."),
            }
            out.push(' ');
            write_cif_str(out, &res.comp_id);
            out.push(' ');
            write_cif_str(out, label_asym);
            out.push(' ');
            write_cif_str(out, entity_id);
            match res.label_seq_id {
                Some(seq) => {
                    let _ = write!(out, " {seq}");
                }
                None => out.push_str(" ."),
            }
            match res.ins_code {
                Some(ch) => {
                    out.push(' ');
                    out.push(ch);
                }
                None => out.push_str(" ?"),
            }
            let _ = write!(
                out,
                " {:.3} {:.3} {:.3} {:.2} {:.2} ",
                pos.x, pos.y, pos.z, occ, bfac
            );
            if atom.formal_charge != 0 {
                let _ = write!(out, "{} ", atom.formal_charge);
            } else {
                out.push_str("? ");
            }
            let _ = write!(out, "{} ", res.auth_seq_id);
            write_cif_str(out, &res.comp_id);
            out.push(' ');
            write_cif_str(out, chain.auth_asym_id.as_str());
            out.push(' ');
            write_cif_str(out, &atom.name);
            let _ = writeln!(out, " {}", frame.model_num);

            serial += 1;
        }
    }
    out.push_str("#\n");
}
