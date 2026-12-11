//! Native fixed-column PDB (v3.30) writer with Hybrid-36 serial/sequence encoding.
//!
//! ## Summary
//! Serializes a [`Structure`] into canonical wwPDB PDB v3.30 fixed-column records in standard
//! specification order:
//! 1. `REMARK 350` (biological assemblies / `BIOMT1–3`)
//! 2. `HELIX` and `SHEET` (deposited helices and strands)
//! 3. `SSBOND` and `LINK` (with compact `nijk` symmetry codes and distances)
//! 4. `CRYST1`, `ORIGX1–3`, `SCALE1–3`, `MTRIX1–3`
//! 5. `MODEL` / `ATOM` / `HETATM` / `TER` / `ENDMDL` (with 4-char PDB atom-name alignment and
//!    Hybrid-36 encoding for `> 99,999` atoms or `> 9,999` residue numbers)
//! 6. `CONECT` (intra-ASU covalent `HETATM` / explicit bonds not already covered by `SSBOND`/`LINK`)
//! 7. `END`
//!
//! ## Considerations
//! - **Inherent PDB v3.30 limits**: Legacy PDB allocates 1 column for `chainID`, 3 columns for
//!   `resName`, and has no `TURN`/`BEND`, `_entity`, `label_asym_id`, pLDDT metric, or inline
//!   `_chem_comp_atom` records. Multi-character chain IDs and 5-character CCD IDs are truncated
//!   to fit fixed columns; use PDBx/mmCIF ([`crate::io::mmcif::write_mmcif`]) for lossless export.
//! - **Atom-name alignment**: 2-letter elements (e.g. `ZN`, `CL`, `HG`, `CA` calcium) start at
//!   column 13 (`"ZN  "`, `"HG  "`); 1-letter elements with 1–3 char names start at column 14
//!   (`" CA "`, `" N  "`, `" SG "`), matching wwPDB v3.30 and [`super::reader`].
//!
//! ## References
//! - wwPDB PDB File Format v3.30: https://www.wwpdb.org/documentation/file-format-content/format33/v3.3.html
//! - Grosse-Kunstleve, R. W. Hybrid-36 encoding for PDB files: http://cci.lbl.gov/hybrid_36/

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;

use glam::DMat4;

use crate::crystal::{AssemblyDef, CrystalInfo, SymmetryCode, parse_oper_expression};
use crate::element::Element;
use crate::error::{Result, Strictness, StructureError, WriteWarning};
use crate::io::{StructureFormat, WriteOptions, WriteOutput, WriteReport};
use crate::model::{
    Atom, AtomIdx, BfactorKind, BondOrigin, ConnectionKind, DepositedSecStructKind, HelixClass,
    Residue, Structure,
};

/// Upper decimal limit for 5-column PDB atom serial numbers before Hybrid-36 kicks in.
const DECIMAL_MAX_W5: i64 = 99_999;
/// Lower decimal limit for 5-column PDB atom serial numbers.
const DECIMAL_MIN_W5: i64 = -9_999;
/// Upper decimal limit for 4-column PDB residue sequence numbers before Hybrid-36 kicks in.
const DECIMAL_MAX_W4: i64 = 9_999;
/// Lower decimal limit for 4-column PDB residue sequence numbers.
const DECIMAL_MIN_W4: i64 = -999;

/// Base-36 digit table (uppercase) for Hybrid-36 encoding.
const BASE36_UPPER: &[u8; 36] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";
/// Base-36 digit table (lowercase) for Hybrid-36 overflow range.
const BASE36_LOWER: &[u8; 36] = b"0123456789abcdefghijklmnopqrstuvwxyz";

/// Inspects `structure` for data that legacy PDB v3.30 cannot represent faithfully without
/// altering semantics or dropping annotations.
pub fn collect_warnings(structure: &Structure) -> Vec<WriteWarning> {
    let mut warnings = Vec::new();

    // 1. Chains where `label_asym_id` differs from `auth_asym_id` (PDB only has 1 chain column).
    let mut seen_mappings: HashSet<(&str, &str)> = HashSet::new();
    let mut mappings: Vec<(String, String)> = Vec::new();
    for chain in &structure.chains {
        if let Some(label) = &chain.label_asym_id {
            let label_s = label.as_str();
            let auth_s = chain.auth_asym_id.as_str();
            if label_s != auth_s && seen_mappings.insert((label_s, auth_s)) {
                mappings.push((label_s.to_owned(), auth_s.to_owned()));
            }
        }
    }
    if !mappings.is_empty() {
        warnings.push(WriteWarning::ChainLabelMismatch { mappings });
    }

    // 2. `Turn` / `Bend` secondary structure annotations (PDB only encodes `HELIX` and `SHEET`).
    let mut turns = 0usize;
    let mut bends = 0usize;
    for ss in &structure.deposited_sec_struct {
        match ss.kind {
            DepositedSecStructKind::Turn => turns += 1,
            DepositedSecStructKind::Bend => bends += 1,
            DepositedSecStructKind::Helix(_) | DepositedSecStructKind::Sheet => {}
        }
    }
    if turns > 0 || bends > 0 {
        warnings.push(WriteWarning::SecStructOmitted { turns, bends });
    }

    // 3. pLDDT confidence scores stored in `b_factors` (PDB has no `_ma_qa_metric` record).
    if structure.frames.iter().any(|f| f.b_factor_kind == BfactorKind::Plddt) {
        warnings.push(WriteWarning::PlddtWrittenAsBfactor);
    }

    warnings
}

/// Serializes `structure` as legacy fixed-column PDB v3.30 text.
pub fn write(structure: &Structure) -> Result<String> {
    write_with(structure, &WriteOptions::default()).map(|out| out.text)
}

/// Serializes `structure` as legacy fixed-column PDB v3.30 text with custom [`WriteOptions`],
/// returning both the formatted text and a [`WriteReport`] of any lossy-conversion warnings.
pub fn write_with(structure: &Structure, options: &WriteOptions) -> Result<WriteOutput> {
    let warnings = collect_warnings(structure);
    if options.strictness == Strictness::Strict && !warnings.is_empty() {
        return Err(StructureError::LossyWrite { format: StructureFormat::Pdb, warnings });
    }

    let est_bytes = 2048 + structure.atoms.len() * structure.frames.len().max(1) * 82;
    let mut out = String::with_capacity(est_bytes);

    // 1. Biological assemblies (`REMARK 350`).
    if !structure.assemblies.is_empty() {
        write_remark_350(&mut out, structure);
    }

    // 2. Deposited secondary structure (`HELIX` / `SHEET`).
    if !structure.deposited_sec_struct.is_empty() {
        write_sec_struct(&mut out, structure);
    }

    // 3. Explicit connections (`SSBOND` and `LINK`).
    let mut covered_pairs: HashSet<(AtomIdx, AtomIdx)> = HashSet::new();
    if !structure.deposited_connections.is_empty() {
        write_ssbond_and_link(&mut out, structure, &mut covered_pairs);
    }

    // 4. Crystallography (`CRYST1`, `ORIGX1–3`, `SCALE1–3`, `MTRIX1–3`).
    if let Some(crystal) = &structure.crystal {
        write_crystal(&mut out, crystal);
    }

    // 5. Coordinate records (`MODEL` / `ATOM` / `HETATM` / `TER` / `ENDMDL`).
    let atom_serials = write_models(&mut out, structure);

    // 6. `CONECT` records for intra-ASU explicit/HETATM covalent edges not covered by SSBOND/LINK.
    write_conect(&mut out, structure, &atom_serials, &covered_pairs);

    // 7. Terminator.
    out.push_str("END\n");
    Ok(WriteOutput { text: out, report: WriteReport { warnings } })
}

// --- REMARK 350 (Biological Assemblies) ---------------------------------------------------------

fn write_remark_350(out: &mut String, structure: &Structure) {
    // Build `label_asym_id -> auth_asym_id` map so mmCIF assembly chain lists translate to PDB
    // 1-char `auth_asym_id`s cleanly.
    let mut label_to_auth: HashMap<&str, char> = HashMap::new();
    for chain in &structure.chains {
        let auth_ch = pdb_chain_char(chain.auth_asym_id.as_str());
        if let Some(label) = &chain.label_asym_id {
            label_to_auth.insert(label.as_str(), auth_ch);
        }
        label_to_auth.entry(chain.auth_asym_id.as_str()).or_insert(auth_ch);
    }

    for asm in &structure.assemblies {
        write_one_assembly(out, asm, &label_to_auth);
    }
}

fn write_one_assembly(
    out: &mut String,
    asm: &AssemblyDef,
    label_to_auth: &HashMap<&str, char>,
) {
    let _ = writeln!(out, "REMARK 350 BIOMOLECULE: {}", asm.id);
    if let Some(details) = &asm.details {
        let _ = writeln!(out, "REMARK 350 AUTHOR DETERMINED BIOLOGICAL UNIT: {details}");
    }

    let op_map: HashMap<&str, DMat4> =
        asm.operators.iter().map(|op| (op.id.as_str(), op.matrix)).collect();
    let mut biomt_serial = 1usize;

    for rule in &asm.generators {
        // Deduplicate mapped 1-char auth chain IDs preserving order.
        let mut seen = HashSet::new();
        let mut auth_chains = Vec::new();
        for asym in &rule.asym_ids {
            let ch = label_to_auth
                .get(asym.as_str())
                .copied()
                .unwrap_or_else(|| pdb_chain_char(asym.as_str()));
            if seen.insert(ch) {
                auth_chains.push(ch.to_string());
            }
        }
        if auth_chains.is_empty() {
            continue;
        }
        let _ = writeln!(
            out,
            "REMARK 350 APPLY THE FOLLOWING TO CHAINS: {}",
            auth_chains.join(", ")
        );

        let Ok(op_chains) = parse_oper_expression(&rule.oper_expression) else {
            continue;
        };
        for chain in op_chains {
            let mut mat = DMat4::IDENTITY;
            let mut valid = true;
            for op_id in &chain {
                if let Some(&m) = op_map.get(op_id.as_str()) {
                    mat *= m;
                } else {
                    valid = false;
                    break;
                }
            }
            if !valid {
                continue;
            }
            for r in 0..3 {
                let _ = writeln!(
                    out,
                    "REMARK 350   BIOMT{} {:>3} {:9.6} {:9.6} {:9.6}       {:8.5}",
                    r + 1,
                    biomt_serial,
                    mat.col(0)[r],
                    mat.col(1)[r],
                    mat.col(2)[r],
                    mat.w_axis[r],
                );
            }
            biomt_serial += 1;
        }
    }
}

// --- Secondary Structure (`HELIX` / `SHEET`) ----------------------------------------------------

fn write_sec_struct(out: &mut String, structure: &Structure) {
    // Helper to look up residue `comp_id` for `(auth_asym_id, auth_seq_id)`.
    let res_name_at = |chain_id: &str, seq: i32| -> &str {
        structure
            .chains
            .iter()
            .filter(|c| c.auth_asym_id.as_str() == chain_id)
            .flat_map(|c| structure.chain_residues(c.idx))
            .find(|r| r.auth_seq_id == seq)
            .map(|r| r.comp_id.as_str())
            .unwrap_or("UNK")
    };

    let mut helix_num = 1usize;
    for ss in &structure.deposited_sec_struct {
        let DepositedSecStructKind::Helix(class) = ss.kind else {
            continue;
        };
        let chain_ch = pdb_chain_char(ss.chain_id.as_str());
        let init_res = pdb_res_name(res_name_at(ss.chain_id.as_str(), ss.start_seq));
        let end_res = pdb_res_name(res_name_at(ss.chain_id.as_str(), ss.end_seq));
        let class_num: u8 = match class {
            HelixClass::Alpha => 1,
            HelixClass::Pi => 3,
            HelixClass::ThreeTen => 5,
            HelixClass::LeftHandedAlpha => 6,
            HelixClass::PolyProline => 9,
            HelixClass::Other => 1,
        };
        let length = (ss.end_seq - ss.start_seq + 1).max(1);
        let start_s = encode_hybrid36(4, ss.start_seq as i64);
        let end_s = encode_hybrid36(4, ss.end_seq as i64);
        let _ = writeln!(
            out,
            "HELIX  {:>3} {:>3} {:>3} {chain_ch} {start_s}  {:>3} {chain_ch} {end_s} {:>2}{:>36}",
            helix_num % 1000,
            helix_num % 1000,
            init_res,
            end_res,
            class_num,
            length,
        );
        helix_num += 1;
    }

    let mut strand_num = 1usize;
    for ss in &structure.deposited_sec_struct {
        if ss.kind != DepositedSecStructKind::Sheet {
            continue;
        }
        let chain_ch = pdb_chain_char(ss.chain_id.as_str());
        let init_res = pdb_res_name(res_name_at(ss.chain_id.as_str(), ss.start_seq));
        let end_res = pdb_res_name(res_name_at(ss.chain_id.as_str(), ss.end_seq));
        let start_s = encode_hybrid36(4, ss.start_seq as i64);
        let end_s = encode_hybrid36(4, ss.end_seq as i64);
        let _ = writeln!(
            out,
            "SHEET  {:>3}  S1 1 {:>3} {chain_ch}{start_s}  {:>3} {chain_ch}{end_s}  0",
            strand_num % 1000,
            init_res,
            end_res,
        );
        strand_num += 1;
    }
}

// --- Connections (`SSBOND` and `LINK`) ----------------------------------------------------------

fn write_ssbond_and_link(
    out: &mut String,
    structure: &Structure,
    covered_pairs: &mut HashSet<(AtomIdx, AtomIdx)>,
) {
    let mut ssbond_num = 1usize;

    // 1. Emit `SSBOND` records first (canonical PDB order).
    for conn in &structure.deposited_connections {
        if conn.kind != ConnectionKind::Disulfide {
            continue;
        }
        let a = structure.atom(conn.a);
        let b = structure.atom(conn.b);
        let ra = structure.residue(a.residue_idx);
        let rb = structure.residue(b.residue_idx);
        let ca = pdb_chain_char(structure.chain(a.chain_idx).auth_asym_id.as_str());
        let cb = pdb_chain_char(structure.chain(b.chain_idx).auth_asym_id.as_str());
        let seq_a = encode_hybrid36(4, ra.auth_seq_id as i64);
        let seq_b = encode_hybrid36(4, rb.auth_seq_id as i64);
        let ins_a = ra.ins_code.unwrap_or(' ');
        let ins_b = rb.ins_code.unwrap_or(' ');
        let sym_a = format_pdb_sym_code(conn.sym_a);
        let sym_b = format_pdb_sym_code(conn.sym_b);
        let dist_str = match conn.dist_a {
            Some(d) => format!("{d:5.2}"),
            None => "     ".to_owned(),
        };

        let _ = writeln!(
            out,
            "SSBOND {:>3} {:>3} {ca} {seq_a}{ins_a}   {:>3} {cb} {seq_b}{ins_b}                       {sym_a:>6} {sym_b:>6} {dist_str}",
            ssbond_num % 1000,
            pdb_res_name(&ra.comp_id),
            pdb_res_name(&rb.comp_id),
        );
        ssbond_num += 1;
        if conn.sym_a.is_identity() && conn.sym_b.is_identity() {
            covered_pairs.insert(canonical_pair(conn.a, conn.b));
        }
    }

    // 2. Emit `LINK` records for all other deposited connections (metal coordination, covalent
    //    modifications, glycosylations, etc.).
    for conn in &structure.deposited_connections {
        if conn.kind == ConnectionKind::Disulfide {
            continue;
        }
        let a = structure.atom(conn.a);
        let b = structure.atom(conn.b);
        let ra = structure.residue(a.residue_idx);
        let rb = structure.residue(b.residue_idx);
        let ca = pdb_chain_char(structure.chain(a.chain_idx).auth_asym_id.as_str());
        let cb = pdb_chain_char(structure.chain(b.chain_idx).auth_asym_id.as_str());
        let name_a = format_pdb_atom_name(&a.name, a.element);
        let name_b = format_pdb_atom_name(&b.name, b.element);
        let alt_a = a.alt_loc.unwrap_or(' ');
        let alt_b = b.alt_loc.unwrap_or(' ');
        let seq_a = encode_hybrid36(4, ra.auth_seq_id as i64);
        let seq_b = encode_hybrid36(4, rb.auth_seq_id as i64);
        let ins_a = ra.ins_code.unwrap_or(' ');
        let ins_b = rb.ins_code.unwrap_or(' ');
        let sym_a = format_pdb_sym_code(conn.sym_a);
        let sym_b = format_pdb_sym_code(conn.sym_b);
        let dist_str = match conn.dist_a {
            Some(d) => format!("{d:5.2}"),
            None => "     ".to_owned(),
        };

        let _ = writeln!(
            out,
            "LINK        {name_a}{alt_a}{:>3} {ca}{seq_a}{ins_a}               {name_b}{alt_b}{:>3} {cb}{seq_b}{ins_b}  {sym_a:>6} {sym_b:>6} {dist_str}",
            pdb_res_name(&ra.comp_id),
            pdb_res_name(&rb.comp_id),
        );
        if conn.sym_a.is_identity() && conn.sym_b.is_identity() {
            covered_pairs.insert(canonical_pair(conn.a, conn.b));
        }
    }
}

/// Formats a [`SymmetryCode`] in compact PDB `nijk` format (e.g. `1555`, `3655`).
fn format_pdb_sym_code(code: SymmetryCode) -> String {
    format!(
        "{}{}{}{}",
        code.op_index,
        code.cell_shift[0] + 5,
        code.cell_shift[1] + 5,
        code.cell_shift[2] + 5,
    )
}

// --- Crystallography (`CRYST1`, `ORIGX`, `SCALE`, `MTRIX`) --------------------------------------

fn write_crystal(out: &mut String, crystal: &CrystalInfo) {
    if let Some(uc) = &crystal.unit_cell {
        let sg_raw = crystal
            .space_group
            .as_ref()
            .map(|sg| sg.hm_symbol.as_str())
            .unwrap_or("P 1");
        let sg_11: String = sg_raw.chars().take(11).collect();
        let _ = writeln!(
            out,
            "CRYST1{:9.3}{:9.3}{:9.3}{:7.2}{:7.2}{:7.2} {:<11}   1",
            uc.a, uc.b, uc.c, uc.alpha_deg, uc.beta_deg, uc.gamma_deg, sg_11,
        );
    }

    if let Some(origx) = &crystal.origx {
        for r in 0..3 {
            let _ = writeln!(
                out,
                "ORIGX{}    {:10.6}{:10.6}{:10.6}     {:10.5}",
                r + 1,
                origx.col(0)[r],
                origx.col(1)[r],
                origx.col(2)[r],
                origx.w_axis[r],
            );
        }
    }

    if let Some(scale) = &crystal.scale {
        for r in 0..3 {
            let _ = writeln!(
                out,
                "SCALE{}    {:10.6}{:10.6}{:10.6}     {:10.5}",
                r + 1,
                scale.col(0)[r],
                scale.col(1)[r],
                scale.col(2)[r],
                scale.w_axis[r],
            );
        }
    }

    for (idx, op) in crystal.ncs_ops.iter().enumerate() {
        let ser: String = if op.id.len() <= 3 {
            format!("{:>3}", op.id)
        } else {
            format!("{:>3}", (idx + 1) % 1000)
        };
        let given = if op.is_given { '1' } else { ' ' };
        for r in 0..3 {
            let _ = writeln!(
                out,
                "MTRIX{} {ser}{:10.6}{:10.6}{:10.6}     {:10.5}    {given}",
                r + 1,
                op.matrix.col(0)[r],
                op.matrix.col(1)[r],
                op.matrix.col(2)[r],
                op.matrix.w_axis[r],
            );
        }
    }
}

// --- Models, `ATOM` / `HETATM`, & `TER` ---------------------------------------------------------

fn write_models(out: &mut String, structure: &Structure) -> Vec<usize> {
    let multi_model = structure.frames.len() > 1;
    let mut first_model_serials = vec![0usize; structure.atoms.len()];

    for (f_idx, frame) in structure.frames.iter().enumerate() {
        if multi_model {
            let _ = writeln!(out, "MODEL     {:>4}", frame.model_num);
        }

        let mut serial = 1usize;
        for chain in &structure.chains {
            let chain_ch = pdb_chain_char(chain.auth_asym_id.as_str());
            let mut last_polymer_res: Option<(&Residue, char)> = None;

            for res in structure.chain_residues(chain.idx) {
                let res_name = pdb_res_name(&res.comp_id);
                let res_seq = encode_hybrid36(4, res.auth_seq_id as i64);
                let ins_ch = res.ins_code.unwrap_or(' ');

                for atom in structure.residue_atoms(res.idx) {
                    let ai = atom.idx.0 as usize;
                    if f_idx == 0 {
                        first_model_serials[ai] = serial;
                    }
                    let pos = frame.coords[ai];
                    let occ = frame.occupancies[ai];
                    let bfac = frame.b_factors[ai];
                    write_atom_line(
                        out, atom, serial, &res_name, chain_ch, &res_seq, ins_ch, pos.x, pos.y,
                        pos.z, occ, bfac,
                    );
                    if !atom.is_hetatm {
                        last_polymer_res = Some((res, ins_ch));
                    }
                    serial += 1;
                }
            }

            // Emit `TER` at the end of every polymeric chain (standard PDB v3.30 convention).
            if let Some((res, ins_ch)) = last_polymer_res {
                let ter_serial = encode_hybrid36(5, serial as i64);
                let res_name = pdb_res_name(&res.comp_id);
                let res_seq = encode_hybrid36(4, res.auth_seq_id as i64);
                let _ = writeln!(out, "TER   {ter_serial}      {res_name:>3} {chain_ch}{res_seq}{ins_ch}");
                serial += 1;
            }
        }

        if multi_model {
            out.push_str("ENDMDL\n");
        }
    }

    first_model_serials
}

#[allow(clippy::too_many_arguments)]
fn write_atom_line(
    out: &mut String,
    atom: &Atom,
    serial: usize,
    res_name: &str,
    chain_ch: char,
    res_seq: &str,
    ins_ch: char,
    x: f64,
    y: f64,
    z: f64,
    occ: f32,
    bfac: f32,
) {
    let rec = if atom.is_hetatm { "HETATM" } else { "ATOM  " };
    let ser_str = encode_hybrid36(5, serial as i64);
    let atom_name = format_pdb_atom_name(&atom.name, atom.element);
    let alt = atom.alt_loc.unwrap_or(' ');
    let elem = if atom.element.is_known() {
        atom.element.symbol().to_ascii_uppercase()
    } else {
        String::new()
    };
    let charge = format_pdb_charge(atom.formal_charge);

    let _ = writeln!(
        out,
        "{rec}{ser_str} {atom_name}{alt}{res_name:>3} {chain_ch}{res_seq}{ins_ch}   {x:8.3}{y:8.3}{z:8.3}{occ:6.2}{bfac:6.2}          {elem:>2}{charge}",
    );
}

// --- `CONECT` Records ---------------------------------------------------------------------------

fn write_conect(
    out: &mut String,
    structure: &Structure,
    atom_serials: &[usize],
    covered_pairs: &HashSet<(AtomIdx, AtomIdx)>,
) {
    // Emit `CONECT` for explicit intra-ASU bonds not already covered by `SSBOND` / `LINK`.
    let mut adj: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for bond in &structure.bonds {
        if !bond.is_intra_asu() || bond.origin != BondOrigin::Explicit {
            continue;
        }
        if covered_pairs.contains(&canonical_pair(bond.a, bond.b)) {
            continue;
        }
        let sa = atom_serials[bond.a.0 as usize];
        let sb = atom_serials[bond.b.0 as usize];
        if sa > 0 && sb > 0 && sa != sb {
            adj.entry(sa).or_default().insert(sb);
            adj.entry(sb).or_default().insert(sa);
        }
    }

    for (src, neighbors) in adj {
        let src_str = encode_hybrid36(5, src as i64);
        let list: Vec<usize> = neighbors.into_iter().collect();
        for chunk in list.chunks(4) {
            let _ = write!(out, "CONECT{src_str}");
            for &nbr in chunk {
                let _ = write!(out, "{}", encode_hybrid36(5, nbr as i64));
            }
            out.push('\n');
        }
    }
}

// --- PDB Formatting & Hybrid-36 Helpers ---------------------------------------------------------

/// Formats an atom name into the 4-character PDB v3.30 alignment (cols 13–16):
/// - 4-char names fill cols 13–16 verbatim (`"1HG1"`).
/// - 2-letter elements start at col 13 (`"ZN  "`, `"CL  "`, `"HG  "`, `"CA  "` calcium).
/// - 1-letter elements with 1–3 char names start at col 14 (`" CA "` alpha-carbon, `" N  "`).
fn format_pdb_atom_name(name: &str, element: Element) -> String {
    let trimmed = name.trim();
    if trimmed.len() >= 4 {
        trimmed.chars().take(4).collect()
    } else if element.is_known() && element.symbol().len() == 2 {
        format!("{trimmed:<4}")
    } else {
        format!(" {trimmed:<3}")
    }
}

/// Formats formal charge for PDB cols 79–80 (e.g. `2 → "2+"`, `-1 → "1-"`, `0 → "  "`).
fn format_pdb_charge(charge: i8) -> String {
    match charge.cmp(&0) {
        std::cmp::Ordering::Greater => format!("{}+", charge.min(9)),
        std::cmp::Ordering::Less => format!("{}-", charge.unsigned_abs().min(9)),
        std::cmp::Ordering::Equal => "  ".to_owned(),
    }
}

/// Extracts the single PDB `chainID` character (col 22), defaulting to `' '`.
#[inline]
fn pdb_chain_char(chain_id: &str) -> char {
    chain_id.chars().next().unwrap_or(' ')
}

/// Right-justifies a component ID to PDB's 3-column `resName` width (truncating >3-char CCD IDs).
fn pdb_res_name(comp_id: &str) -> String {
    let trimmed = comp_id.trim();
    if trimmed.len() <= 3 {
        format!("{trimmed:>3}")
    } else {
        trimmed.chars().take(3).collect()
    }
}

#[inline]
fn canonical_pair(a: AtomIdx, b: AtomIdx) -> (AtomIdx, AtomIdx) {
    if a <= b { (a, b) } else { (b, a) }
}

/// Encodes an integer into a fixed-width (`4` or `5`) PDB decimal or Hybrid-36 field (inverse of
/// [`super::reader`]'s Hybrid-36 decoder).
pub(crate) fn encode_hybrid36(width: usize, value: i64) -> String {
    let (dec_min, dec_max) = match width {
        5 => (DECIMAL_MIN_W5, DECIMAL_MAX_W5),
        4 => (DECIMAL_MIN_W4, DECIMAL_MAX_W4),
        _ => return format!("{value:>width$}"),
    };

    if value >= dec_min && value <= dec_max {
        return format!("{value:>width$}");
    }

    let base_pow = 36i64.pow((width - 1) as u32);
    let upper_span = 26 * base_pow; // Leading digit 'A'..='Z' (10..=35).
    let upper_start = dec_max + 1;
    let upper_end = upper_start + upper_span - 1;

    if value >= upper_start && value <= upper_end {
        let shifted = (value - upper_start) + 10 * base_pow;
        return encode_base36(shifted, width, BASE36_UPPER);
    }

    let lower_start = upper_end + 1;
    let lower_end = lower_start + upper_span - 1;
    if value >= lower_start && value <= lower_end {
        let shifted = (value - lower_start) + 10 * base_pow;
        return encode_base36(shifted, width, BASE36_LOWER);
    }

    // Clamp extreme out-of-range values gracefully rather than overflowing columns.
    format!("{:>width$}", dec_max)
}

fn encode_base36(mut value: i64, width: usize, alphabet: &[u8; 36]) -> String {
    let mut digits = vec![b'0'; width];
    for pos in (0..width).rev() {
        digits[pos] = alphabet[(value % 36) as usize];
        value /= 36;
    }
    String::from_utf8(digits).expect("ASCII base-36 digits")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hybrid36_encodes_width_5_and_width_4_boundaries() {
        assert_eq!(encode_hybrid36(5, 1), "    1");
        assert_eq!(encode_hybrid36(5, 99_999), "99999");
        assert_eq!(encode_hybrid36(5, 100_000), "A0000");
        assert_eq!(encode_hybrid36(5, 100_001), "A0001");
        assert_eq!(encode_hybrid36(5, 43_770_015), "ZZZZZ");
        assert_eq!(encode_hybrid36(5, 43_770_016), "a0000");
        assert_eq!(encode_hybrid36(5, 87_440_031), "zzzzz");

        assert_eq!(encode_hybrid36(4, 9_999), "9999");
        assert_eq!(encode_hybrid36(4, 10_000), "A000");
        assert_eq!(encode_hybrid36(4, 1_223_055), "ZZZZ");
        assert_eq!(encode_hybrid36(4, 1_223_056), "a000");
        assert_eq!(encode_hybrid36(4, 2_436_111), "zzzz");
    }

    #[test]
    fn formats_pdb_atom_names_preserving_element_alignment() {
        assert_eq!(format_pdb_atom_name("CA", Element::C), " CA ");
        assert_eq!(format_pdb_atom_name("CA", Element::Ca), "CA  ");
        assert_eq!(format_pdb_atom_name("HG", Element::H), " HG ");
        assert_eq!(format_pdb_atom_name("HG", Element::Hg), "HG  ");
        assert_eq!(format_pdb_atom_name("ZN", Element::Zn), "ZN  ");
        assert_eq!(format_pdb_atom_name("1HG1", Element::H), "1HG1");
    }
}
