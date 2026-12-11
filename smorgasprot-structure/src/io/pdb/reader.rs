//! Native fixed-column PDB (v3.30) reader populating [`Structure`] directly.
//!
//! ## Summary
//! Parses legacy PDB text into an opinion-free, lossless [`Structure`] honoring [`ReadOptions`]:
//! - `ATOM` / `HETATM` (including Hybrid-36 serials/residue numbers, `altLoc`, `iCode`, formal
//!   charge, and column-aware element fallback) and `MODEL` / `ENDMDL` multi-model frames.
//! - `CRYST1` (arbitrary space-group symbols including `"H 3"`), `SCALE1–3`, `ORIGX1–3`, and
//!   `MTRIX1–3` → [`CrystalInfo`].
//! - `REMARK 350` (`BIOMOLECULE`, `APPLY THE FOLLOWING TO CHAINS`, `BIOMT1–3`) →
//!   [`AssemblyDef`]s.
//! - `SSBOND`, `LINK` (with symmetry partner codes `nijk` and deposited distances), and `CONECT`
//!   → [`DepositedConnection`]s.
//! - `HELIX` / `SHEET` → [`crate::model::DepositedSecStruct`]s.
//!
//! ## Considerations
//! - **Safe PDB element fallback**: When columns 77–78 are blank (common in docking/MD outputs),
//!   column 13–16 alignment disambiguates 2-letter metals on `HETATM` records (`"HG  "` → Hg,
//!   `"CA  "` → Ca) from 1-letter protein atoms (`" CA "` → C, `" HG "` / `"1HG1"` → H).
//! - **`LINK` & `CONECT` classification**: Unlike mmCIF `_struct_conn`, legacy PDB `LINK` and
//!   `CONECT` carry no explicit `conn_type_id`. Links where either endpoint is a metallic element
//!   ([`Element::is_metal`]) are classified as [`ConnectionKind::MetalCoordination`]; all others
//!   are classified as [`ConnectionKind::Covalent`], giving parity with mmCIF `_struct_conn`
//!   (`metalc` vs. `covale`). Symmetric `CONECT` pairs and pairs already covered by `SSBOND` or
//!   `LINK` are deduplicated.
//! - **Hybrid-36**: Atom serials (`> 99999`) and residue sequence numbers (`> 9999`) encoded in
//!   Hybrid-36 (Grosse-Kunstleve) are decoded transparently alongside standard decimal integers.
//!
//! ## References
//! - wwPDB PDB File Format v3.30: https://www.wwpdb.org/documentation/file-format-content/format33/v3.3.html
//! - Grosse-Kunstleve, R. W. Hybrid-36 encoding for PDB files: http://cci.lbl.gov/hybrid_36/

use std::collections::{HashMap, HashSet};
use std::ops::Range;

use glam::{DMat4, DVec3, DVec4};

use crate::crystal::{
    AssemblyDef, AssemblyGen, CrystalInfo, SpaceGroup, StructOper, SymmetryCode, UnitCell,
};
use crate::element::Element;
use crate::error::{DocSpan, Result, Strictness, StructureError};
use crate::io::pdb::{cols, parse_deposited_sec_struct};
use crate::io::{ReadOptions, structure_name};
use crate::model::{
    Atom, AtomIdx, BfactorKind, BondOrder, Chain, ChainIdx, ChainName, ConnectionKind,
    DepositedConnection, Frame, Residue, ResidueIdx, Structure,
};

/// Deferred `SSBOND` record resolved once model 0's atoms are indexed.
struct RawSsbond<'a> {
    chain1: &'a str,
    seq1: i32,
    ins1: Option<char>,
    chain2: &'a str,
    seq2: i32,
    ins2: Option<char>,
    sym1: SymmetryCode,
    sym2: SymmetryCode,
    dist_a: Option<f32>,
}

/// Deferred `LINK` record resolved once model 0's atoms are indexed.
struct RawLink<'a> {
    atom1: &'a str,
    alt1: Option<char>,
    chain1: &'a str,
    seq1: i32,
    ins1: Option<char>,
    atom2: &'a str,
    alt2: Option<char>,
    chain2: &'a str,
    seq2: i32,
    ins2: Option<char>,
    sym1: SymmetryCode,
    sym2: SymmetryCode,
    dist_a: Option<f32>,
}

/// Accumulator for a 3-row 3×4 affine matrix (`SCALE1–3`, `ORIGX1–3`, `MTRIX1–3`, `BIOMT1–3`).
#[derive(Default, Clone)]
struct Mat3x4Builder {
    rows: [Option<[f64; 4]>; 3],
    is_given: bool,
}

impl Mat3x4Builder {
    fn set_row(&mut self, r: usize, vals: [f64; 4]) {
        if r < 3 {
            self.rows[r] = Some(vals);
        }
    }

    fn finish(&self) -> Option<DMat4> {
        let [Some(r0), Some(r1), Some(r2)] = self.rows else {
            return None;
        };
        Some(DMat4::from_cols(
            DVec4::new(r0[0], r1[0], r2[0], 0.0),
            DVec4::new(r0[1], r1[1], r2[1], 0.0),
            DVec4::new(r0[2], r1[2], r2[2], 0.0),
            DVec4::new(r0[3], r1[3], r2[3], 1.0),
        ))
    }
}

/// Parses legacy fixed-column PDB text into a [`Structure`] honoring [`ReadOptions`].
pub fn read(name: &str, text: &str, options: &ReadOptions) -> Result<Structure> {
    let mut unit_cell: Option<UnitCell> = None;
    let mut space_group: Option<SpaceGroup> = None;
    let mut scale_builder = Mat3x4Builder::default();
    let mut origx_builder = Mat3x4Builder::default();
    let mut mtrix_order: Vec<String> = Vec::new();
    let mut mtrix_builders: HashMap<String, Mat3x4Builder> = HashMap::new();
    let mut remark350 = Remark350Parser::default();

    let mut raw_ssbonds: Vec<RawSsbond<'_>> = Vec::new();
    let mut raw_links: Vec<RawLink<'_>> = Vec::new();
    let mut raw_conects: Vec<(usize, usize)> = Vec::new();

    // Topology & multi-model accumulators.
    let mut chains: Vec<Chain> = Vec::new();
    let mut residues: Vec<Residue> = Vec::new();
    let mut atoms: Vec<Atom> = Vec::new();
    let mut frames: Vec<Frame> = Vec::new();

    let mut cur_model_num: i32 = 1;
    let mut in_first_model = true;
    let mut first_model_closed = false;
    let mut seen_any_atom = false;
    let mut skip_remaining_models = false;

    let mut cur_coords: Vec<DVec3> = Vec::new();
    let mut cur_bfactors: Vec<f32> = Vec::new();
    let mut cur_occupancies: Vec<f32> = Vec::new();

    let mut cur_chain_id: Option<&str> = None;
    let mut cur_res_key: Option<(i32, Option<char>)> = None;
    let mut ter_split = false;

    // Lookup maps populated from model 0 for resolving `SSBOND`, `LINK`, and `CONECT`.
    let mut by_res_atom: HashMap<(&str, i32, Option<char>, &str, Option<char>), AtomIdx> =
        HashMap::new();
    let mut by_res_atom_any_alt: HashMap<(&str, i32, Option<char>, &str), AtomIdx> = HashMap::new();
    let mut by_serial: HashMap<usize, AtomIdx> = HashMap::new();

    // 1. Single streaming pass over all lines.
    for (line_idx, raw_line) in text.lines().enumerate() {
        let line = raw_line.trim_end_matches('\r');
        if line.len() < 3 {
            continue;
        }
        let rec = slice_col(line, cols::RECORD);

        match rec {
            "CRYST1" if options.sections.crystal => {
                if let (Some(a), Some(b), Some(c), Some(al), Some(be), Some(ga)) = (
                    parse_f64_col(line, cols::cryst1::A),
                    parse_f64_col(line, cols::cryst1::B),
                    parse_f64_col(line, cols::cryst1::C),
                    parse_f64_col(line, cols::cryst1::ALPHA),
                    parse_f64_col(line, cols::cryst1::BETA),
                    parse_f64_col(line, cols::cryst1::GAMMA),
                ) {
                    unit_cell = Some(UnitCell::new(a, b, c, al, be, ga));
                }
                let sg = slice_col(line, cols::cryst1::SPACE_GROUP).trim();
                if !sg.is_empty() {
                    space_group = Some(SpaceGroup {
                        hm_symbol: sg.to_owned(),
                        it_number: None,
                        hall_symbol: None,
                    });
                }
            }
            "SCALE1" | "SCALE2" | "SCALE3" if options.sections.crystal => {
                let row_i = (rec.as_bytes()[5] - b'1') as usize;
                if let Some(vals) = parse_matrix_row(line) {
                    scale_builder.set_row(row_i, vals);
                }
            }
            "ORIGX1" | "ORIGX2" | "ORIGX3" if options.sections.crystal => {
                let row_i = (rec.as_bytes()[5] - b'1') as usize;
                if let Some(vals) = parse_matrix_row(line) {
                    origx_builder.set_row(row_i, vals);
                }
            }
            "MTRIX1" | "MTRIX2" | "MTRIX3" if options.sections.crystal => {
                let row_i = (rec.as_bytes()[5] - b'1') as usize;
                let id = slice_col(line, cols::matrix::SERIAL).trim();
                if !id.is_empty()
                    && let Some(vals) = parse_matrix_row(line)
                {
                    let entry = mtrix_builders.entry(id.to_owned()).or_insert_with(|| {
                        mtrix_order.push(id.to_owned());
                        Mat3x4Builder::default()
                    });
                    entry.set_row(row_i, vals);
                    if slice_col(line, cols::matrix::I_GIVEN).trim() == "1" {
                        entry.is_given = true;
                    }
                }
            }
            "REMARK"
                if options.sections.assemblies && slice_col(line, cols::remark::NUM).trim() == "350" =>
            {
                remark350.feed_line(line);
            }
            "SSBOND" if options.sections.connections && options.sections.atoms => {
                let chain1 = slice_col(line, cols::ssbond::CHAIN1).trim();
                let seq1 = parse_hybrid36_i32(slice_col(line, cols::ssbond::SEQ1));
                let ins1 = char_col(line, cols::ssbond::INS1);
                let chain2 = slice_col(line, cols::ssbond::CHAIN2).trim();
                let seq2 = parse_hybrid36_i32(slice_col(line, cols::ssbond::SEQ2));
                let ins2 = char_col(line, cols::ssbond::INS2);
                if let (Some(seq1), Some(seq2)) = (seq1, seq2) {
                    let sym1 = SymmetryCode::parse(slice_col(line, cols::ssbond::SYM1))
                        .unwrap_or(SymmetryCode::IDENTITY);
                    let sym2 = SymmetryCode::parse(slice_col(line, cols::ssbond::SYM2))
                        .unwrap_or(SymmetryCode::IDENTITY);
                    let dist_a = parse_f32_col(line, cols::ssbond::LENGTH);
                    raw_ssbonds.push(RawSsbond {
                        chain1,
                        seq1,
                        ins1,
                        chain2,
                        seq2,
                        ins2,
                        sym1,
                        sym2,
                        dist_a,
                    });
                }
            }
            "LINK  " if options.sections.connections && options.sections.atoms => {
                let atom1 = slice_col(line, cols::link::ATOM1).trim();
                let alt1 = char_col(line, cols::link::ALT1);
                let chain1 = slice_col(line, cols::link::CHAIN1).trim();
                let seq1 = parse_hybrid36_i32(slice_col(line, cols::link::SEQ1));
                let ins1 = char_col(line, cols::link::INS1);

                let atom2 = slice_col(line, cols::link::ATOM2).trim();
                let alt2 = char_col(line, cols::link::ALT2);
                let chain2 = slice_col(line, cols::link::CHAIN2).trim();
                let seq2 = parse_hybrid36_i32(slice_col(line, cols::link::SEQ2));
                let ins2 = char_col(line, cols::link::INS2);

                if !atom1.is_empty()
                    && !atom2.is_empty()
                    && let (Some(seq1), Some(seq2)) = (seq1, seq2)
                {
                    let sym1 = SymmetryCode::parse(slice_col(line, cols::link::SYM1))
                        .unwrap_or(SymmetryCode::IDENTITY);
                    let sym2 = SymmetryCode::parse(slice_col(line, cols::link::SYM2))
                        .unwrap_or(SymmetryCode::IDENTITY);
                    let dist_a = parse_f32_col(line, cols::link::LENGTH);
                    raw_links.push(RawLink {
                        atom1,
                        alt1,
                        chain1,
                        seq1,
                        ins1,
                        atom2,
                        alt2,
                        chain2,
                        seq2,
                        ins2,
                        sym1,
                        sym2,
                        dist_a,
                    });
                }
            }
            "CONECT" if options.sections.connections && options.sections.atoms => {
                if let Some(src) = parse_hybrid36_usize(slice_col(line, cols::conect::SRC)) {
                    for range in cols::conect::NEIGHBORS {
                        if let Some(dst) = parse_hybrid36_usize(slice_col(line, range)) {
                            raw_conects.push((src, dst));
                        }
                    }
                }
            }
            "MODEL " if options.sections.atoms => {
                // If an earlier model was still open without ENDMDL, close it first.
                if seen_any_atom && !cur_coords.is_empty() {
                    finish_frame(
                        name,
                        cur_model_num,
                        in_first_model,
                        atoms.len(),
                        unit_cell,
                        options,
                        &mut cur_coords,
                        &mut cur_bfactors,
                        &mut cur_occupancies,
                        &mut frames,
                    )?;
                    if in_first_model {
                        close_topology(&mut chains, &mut residues, atoms.len());
                        in_first_model = false;
                        first_model_closed = true;
                    }
                }
                if let Some(limit) = options.max_models
                    && frames.len() >= limit
                {
                    skip_remaining_models = true;
                    continue;
                }
                cur_model_num = slice_col(line, cols::model::SERIAL)
                    .trim()
                    .parse::<i32>()
                    .unwrap_or_else(|_| (frames.len() as i32) + 1);
            }
            "ENDMDL" if options.sections.atoms => {
                if skip_remaining_models {
                    continue;
                }
                if !cur_coords.is_empty() {
                    finish_frame(
                        name,
                        cur_model_num,
                        in_first_model,
                        atoms.len(),
                        unit_cell,
                        options,
                        &mut cur_coords,
                        &mut cur_bfactors,
                        &mut cur_occupancies,
                        &mut frames,
                    )?;
                    if in_first_model {
                        close_topology(&mut chains, &mut residues, atoms.len());
                        in_first_model = false;
                        first_model_closed = true;
                    }
                }
                if let Some(limit) = options.max_models
                    && frames.len() >= limit
                {
                    skip_remaining_models = true;
                }
            }
            "TER   " | "TER" if options.sections.atoms && in_first_model => {
                ter_split = true;
            }
            "ATOM  " | "HETATM" if options.sections.atoms && !skip_remaining_models => {
                seen_any_atom = true;
                let line_num = line_idx + 1;
                let pos = parse_atom_coords(name, line, line_num)?;
                let occ = parse_f32_col(line, cols::atom::OCCUPANCY).unwrap_or(1.0);
                let b_fac = parse_f32_col(line, cols::atom::B_FACTOR).unwrap_or(0.0);

                if in_first_model {
                    let is_hetatm = rec == "HETATM";
                    let serial = parse_hybrid36_usize(slice_col(line, cols::atom::SERIAL))
                        .unwrap_or(atoms.len() + 1);
                    let raw_atom_name = slice_col(line, cols::atom::NAME);
                    let atom_name = raw_atom_name.trim();
                    let alt_loc = char_col(line, cols::atom::ALT_LOC);
                    let comp_id = slice_col(line, cols::atom::RES_NAME).trim();
                    let chain_id = slice_col(line, cols::atom::CHAIN_ID).trim();
                    let auth_seq =
                        parse_hybrid36_i32(slice_col(line, cols::atom::RES_SEQ)).unwrap_or(0);
                    let ins_code = char_col(line, cols::atom::INS_CODE);
                    let elem_col = slice_col(line, cols::atom::ELEMENT);
                    let element = resolve_pdb_element(elem_col, raw_atom_name, is_hetatm);
                    let formal_charge =
                        parse_pdb_charge(slice_col(line, cols::atom::CHARGE)).unwrap_or(0);

                    // Start a new chain if `chain_id` changed or a `TER` closed the previous chain.
                    let chain_changed = ter_split || cur_chain_id != Some(chain_id);
                    if chain_changed {
                        if let Some(prev_chain) = chains.last_mut() {
                            prev_chain.residue_range.1 = residues.len() as u32;
                        }
                        let chain_idx = ChainIdx(chains.len() as u32);
                        let res_start = residues.len() as u32;
                        chains.push(Chain {
                            idx: chain_idx,
                            auth_asym_id: ChainName::new(chain_id),
                            label_asym_id: None,
                            residue_range: (res_start, res_start),
                        });
                        cur_chain_id = Some(chain_id);
                        cur_res_key = None;
                        ter_split = false;
                    }
                    let chain_idx = ChainIdx((chains.len() - 1) as u32);

                    // Start a new residue if `(auth_seq, ins_code)` changed (microheterogeneity
                    // stays inside one Residue).
                    let res_key = (auth_seq, ins_code);
                    if cur_res_key != Some(res_key) {
                        if let Some(prev_res) = residues.last_mut() {
                            prev_res.atom_range.1 = atoms.len() as u32;
                        }
                        let res_idx = ResidueIdx(residues.len() as u32);
                        let atom_start = atoms.len() as u32;
                        residues.push(Residue {
                            idx: res_idx,
                            chain_idx,
                            entity_idx: None,
                            auth_seq_id: auth_seq,
                            label_seq_id: None,
                            ins_code,
                            comp_id: comp_id.to_owned(),
                            atom_range: (atom_start, atom_start),
                        });
                        cur_res_key = Some(res_key);
                    }
                    let residue_idx = ResidueIdx((residues.len() - 1) as u32);

                    let atom_idx = AtomIdx(atoms.len() as u32);
                    by_res_atom
                        .entry((chain_id, auth_seq, ins_code, atom_name, alt_loc))
                        .or_insert(atom_idx);
                    by_res_atom_any_alt
                        .entry((chain_id, auth_seq, ins_code, atom_name))
                        .or_insert(atom_idx);
                    by_serial.entry(serial).or_insert(atom_idx);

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
                }

                cur_coords.push(pos);
                cur_bfactors.push(b_fac);
                cur_occupancies.push(occ);
            }
            _ => {}
        }
    }

    // 2. Finalize any trailing open frame (single-model PDBs without ENDMDL).
    if options.sections.atoms {
        if !first_model_closed {
            close_topology(&mut chains, &mut residues, atoms.len());
        }
        if !cur_coords.is_empty() && !skip_remaining_models {
            finish_frame(
                name,
                cur_model_num,
                in_first_model,
                atoms.len(),
                unit_cell,
                options,
                &mut cur_coords,
                &mut cur_bfactors,
                &mut cur_occupancies,
                &mut frames,
            )?;
        }
        if atoms.is_empty() {
            return Err(StructureError::EmptyStructure { name: name.to_owned() });
        }
        // Attach unit cell to frames if CRYST1 appeared after atoms (unusual, but safe).
        if unit_cell.is_some() {
            for frame in &mut frames {
                frame.unit_cell = unit_cell;
            }
        }
    }

    // 3. Assemble crystallographic metadata.
    let scale = scale_builder.finish();
    let origx = origx_builder.finish();
    let ncs_ops: Vec<StructOper> = mtrix_order
        .into_iter()
        .filter_map(|id| {
            let b = mtrix_builders.get(&id)?;
            Some(StructOper { id, matrix: b.finish()?, is_given: b.is_given })
        })
        .collect();
    let crystal = if options.sections.crystal
        && (unit_cell.is_some()
            || space_group.is_some()
            || scale.is_some()
            || origx.is_some()
            || !ncs_ops.is_empty())
    {
        Some(CrystalInfo { unit_cell, space_group, scale, origx, ncs_ops })
    } else {
        None
    };

    // 4. Finalize `REMARK 350` biological assemblies.
    let assemblies = if options.sections.assemblies { remark350.finish() } else { Vec::new() };

    // 5. Resolve deposited connections (`SSBOND`, `LINK`, `CONECT`).
    let deposited_connections = if options.sections.connections && options.sections.atoms {
        resolve_pdb_connections(
            &atoms,
            &raw_ssbonds,
            &raw_links,
            &raw_conects,
            &by_res_atom,
            &by_res_atom_any_alt,
            &by_serial,
        )
    } else {
        Vec::new()
    };

    // 6. Deposited secondary structure (`HELIX` / `SHEET`).
    let deposited_sec_struct = if options.sections.secondary_structure {
        parse_deposited_sec_struct(text)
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
        entities: Vec::new(),
        crystal,
        assemblies,
        inline_components: Vec::new(),
    })
}

/// Closes the final residue and chain ranges once model 0 completes.
fn close_topology(chains: &mut [Chain], residues: &mut [Residue], atom_count: usize) {
    if let Some(last_res) = residues.last_mut() {
        last_res.atom_range.1 = atom_count as u32;
    }
    if let Some(last_chain) = chains.last_mut() {
        last_chain.residue_range.1 = residues.len() as u32;
    }
}

/// Commits the accumulated coordinate vectors as a [`Frame`] if within `max_models` and matching
/// `expected_atoms`.
#[allow(clippy::too_many_arguments)]
fn finish_frame(
    name: &str,
    model_num: i32,
    is_first: bool,
    expected_atoms: usize,
    unit_cell: Option<UnitCell>,
    options: &ReadOptions,
    coords: &mut Vec<DVec3>,
    b_factors: &mut Vec<f32>,
    occupancies: &mut Vec<f32>,
    frames: &mut Vec<Frame>,
) -> Result<()> {
    let f_coords = std::mem::take(coords);
    let f_bfac = std::mem::take(b_factors);
    let f_occ = std::mem::take(occupancies);

    if options.max_models == Some(0) {
        return Ok(());
    }
    if !is_first && f_coords.len() != expected_atoms {
        if options.strictness == Strictness::Strict {
            return Err(StructureError::InvalidValue {
                name: name.to_owned(),
                category: "MODEL".to_owned(),
                field: "atom_count".to_owned(),
                value: format!(
                    "model {model_num} has {} atoms, expected {expected_atoms}",
                    f_coords.len()
                ),
                span: None,
            });
        }
        return Ok(());
    }

    frames.push(Frame {
        model_num,
        coords: f_coords,
        b_factors: f_bfac,
        b_factor_kind: BfactorKind::IsotropicB,
        occupancies: f_occ,
        unit_cell,
        time_ps: None,
    });
    Ok(())
}

/// Resolves deferred `SSBOND`, `LINK`, and `CONECT` records into [`DepositedConnection`]s.
fn resolve_pdb_connections(
    atoms: &[Atom],
    ssbonds: &[RawSsbond<'_>],
    links: &[RawLink<'_>],
    conects: &[(usize, usize)],
    by_res_atom: &HashMap<(&str, i32, Option<char>, &str, Option<char>), AtomIdx>,
    by_res_atom_any_alt: &HashMap<(&str, i32, Option<char>, &str), AtomIdx>,
    by_serial: &HashMap<usize, AtomIdx>,
) -> Vec<DepositedConnection> {
    let mut connections = Vec::with_capacity(ssbonds.len() + links.len());
    // Track intra-ASU pairs already added by `SSBOND` / `LINK` so `CONECT` never duplicates them.
    let mut seen_asu_pairs: HashSet<(AtomIdx, AtomIdx)> = HashSet::new();

    let lookup = |chain: &str, seq: i32, ins: Option<char>, atom: &str, alt: Option<char>| {
        by_res_atom
            .get(&(chain, seq, ins, atom, alt))
            .copied()
            .or_else(|| {
                alt.is_none()
                    .then(|| by_res_atom_any_alt.get(&(chain, seq, ins, atom)).copied())
                    .flatten()
            })
    };

    // 1. Disulfide bridges (`SSBOND`).
    for ss in ssbonds {
        let (Some(a), Some(b)) = (
            lookup(ss.chain1, ss.seq1, ss.ins1, "SG", None),
            lookup(ss.chain2, ss.seq2, ss.ins2, "SG", None),
        ) else {
            continue;
        };
        if ss.sym1.is_identity() && ss.sym2.is_identity() {
            seen_asu_pairs.insert((a.min(b), a.max(b)));
        }
        connections.push(DepositedConnection {
            a,
            b,
            kind: ConnectionKind::Disulfide,
            sym_a: ss.sym1,
            sym_b: ss.sym2,
            order: Some(BondOrder::Single),
            dist_a: ss.dist_a,
        });
    }

    // 2. Inter-residue / metal linkages (`LINK`).
    for link in links {
        let (Some(a), Some(b)) = (
            lookup(link.chain1, link.seq1, link.ins1, link.atom1, link.alt1),
            lookup(link.chain2, link.seq2, link.ins2, link.atom2, link.alt2),
        ) else {
            continue;
        };
        let is_metal =
            atoms[a.0 as usize].element.is_metal() || atoms[b.0 as usize].element.is_metal();
        let kind = if is_metal {
            ConnectionKind::MetalCoordination
        } else {
            ConnectionKind::Covalent
        };
        if link.sym1.is_identity() && link.sym2.is_identity() {
            seen_asu_pairs.insert((a.min(b), a.max(b)));
        }
        connections.push(DepositedConnection {
            a,
            b,
            kind,
            sym_a: link.sym1,
            sym_b: link.sym2,
            order: (!is_metal).then_some(BondOrder::Single),
            dist_a: link.dist_a,
        });
    }

    // 3. Explicit `CONECT` records (deduplicated against reverse entries and `SSBOND`/`LINK`).
    for &(src_serial, dst_serial) in conects {
        let (Some(&a), Some(&b)) = (by_serial.get(&src_serial), by_serial.get(&dst_serial)) else {
            continue;
        };
        if a == b || !seen_asu_pairs.insert((a.min(b), a.max(b))) {
            continue;
        }
        let is_metal =
            atoms[a.0 as usize].element.is_metal() || atoms[b.0 as usize].element.is_metal();
        let kind = if is_metal {
            ConnectionKind::MetalCoordination
        } else {
            ConnectionKind::Covalent
        };
        connections.push(DepositedConnection {
            a,
            b,
            kind,
            sym_a: SymmetryCode::IDENTITY,
            sym_b: SymmetryCode::IDENTITY,
            order: (!is_metal).then_some(BondOrder::Single),
            dist_a: None,
        });
    }

    connections
}

// --- `REMARK 350` Biological Assembly Parser ----------------------------------------------------

/// Stateful parser for PDB `REMARK 350` biological assembly records.
#[derive(Default)]
struct Remark350Parser {
    assemblies: Vec<AssemblyDef>,
    cur_id: Option<String>,
    cur_details: Option<String>,
    cur_chains: Vec<ChainName>,
    cur_biomt_order: Vec<String>,
    cur_biomt: HashMap<String, Mat3x4Builder>,
    cur_generators: Vec<AssemblyGen>,
}

impl Remark350Parser {
    fn feed_line(&mut self, line: &str) {
        let body = slice_col(line, cols::remark::BODY_START..line.len());
        let trimmed = body.trim();

        if let Some(id) = trimmed.strip_prefix("BIOMOLECULE:") {
            self.flush_assembly();
            let id = id.trim();
            if !id.is_empty() {
                self.cur_id = Some(id.to_owned());
            }
            return;
        }

        if self.cur_id.is_none() {
            return;
        }

        if let Some(desc) = trimmed
            .strip_prefix("AUTHOR DETERMINED BIOLOGICAL UNIT:")
            .or_else(|| trimmed.strip_prefix("SOFTWARE DETERMINED QUATERNARY STRUCTURE:"))
        {
            if self.cur_details.is_none() {
                let d = desc.trim();
                if !d.is_empty() {
                    self.cur_details = Some(d.to_owned());
                }
            }
            return;
        }

        if let Some(chains_str) = trimmed.strip_prefix("APPLY THE FOLLOWING TO CHAINS:") {
            // Starting a new chain group inside the same BIOMOLECULE flushes any prior BIOMT group.
            if !self.cur_biomt_order.is_empty() {
                self.flush_generator_group();
            }
            self.cur_chains.clear();
            push_chain_list(&mut self.cur_chains, chains_str);
            return;
        }

        if let Some(chains_str) = trimmed.strip_prefix("AND CHAINS:") {
            push_chain_list(&mut self.cur_chains, chains_str);
            return;
        }

        // `REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000`
        if let Some(rest) = trimmed.strip_prefix("BIOMT") {
            let bytes = rest.as_bytes();
            if bytes.is_empty() || !(b'1'..=b'3').contains(&bytes[0]) {
                return;
            }
            let row_i = (bytes[0] - b'1') as usize;
            let tokens: Vec<&str> = rest[1..].split_whitespace().collect();
            if tokens.len() >= 5 {
                let op_id = tokens[0].to_owned();
                if let (Ok(m0), Ok(m1), Ok(m2), Ok(t)) = (
                    tokens[1].parse::<f64>(),
                    tokens[2].parse::<f64>(),
                    tokens[3].parse::<f64>(),
                    tokens[4].parse::<f64>(),
                ) {
                    let entry = self.cur_biomt.entry(op_id.clone()).or_insert_with(|| {
                        self.cur_biomt_order.push(op_id);
                        Mat3x4Builder::default()
                    });
                    entry.set_row(row_i, [m0, m1, m2, t]);
                }
            }
        }
    }

    fn flush_generator_group(&mut self) {
        if !self.cur_chains.is_empty() && !self.cur_biomt_order.is_empty() {
            let expr = self.cur_biomt_order.join(",");
            self.cur_generators.push(AssemblyGen {
                oper_expression: expr,
                asym_ids: std::mem::take(&mut self.cur_chains),
            });
        }
    }

    fn flush_assembly(&mut self) {
        let Some(id) = self.cur_id.take() else {
            return;
        };
        self.flush_generator_group();
        let operators: Vec<StructOper> = std::mem::take(&mut self.cur_biomt_order)
            .into_iter()
            .filter_map(|op_id| {
                let matrix = self.cur_biomt.remove(&op_id)?.finish()?;
                Some(StructOper { id: op_id, matrix, is_given: false })
            })
            .collect();
        self.cur_biomt.clear();
        self.cur_chains.clear();

        self.assemblies.push(AssemblyDef {
            id,
            details: self.cur_details.take(),
            generators: std::mem::take(&mut self.cur_generators),
            operators,
        });
    }

    fn finish(mut self) -> Vec<AssemblyDef> {
        self.flush_assembly();
        self.assemblies
    }
}

fn push_chain_list(out: &mut Vec<ChainName>, s: &str) {
    for part in s.split(',') {
        let c = part.trim();
        if !c.is_empty() {
            out.push(ChainName::new(c));
        }
    }
}

// --- Fixed-Column Helpers, Element Fallback, & Hybrid-36 ----------------------------------------

/// Safely slices `line[range]` clamped to `line.len()`, returning `""` if out of bounds or on a
/// non-UTF-8 boundary.
#[inline]
fn slice_col(line: &str, range: Range<usize>) -> &str {
    if range.start >= line.len() {
        return "";
    }
    let clamped_end = range.end.min(line.len());
    line.get(range.start..clamped_end).unwrap_or("")
}

/// Reads a single non-space character at 0-based column `col`.
#[inline]
fn char_col(line: &str, col: usize) -> Option<char> {
    slice_col(line, col..col + 1).chars().next().filter(|&c| c != ' ')
}

#[inline]
fn parse_f64_col(line: &str, range: Range<usize>) -> Option<f64> {
    slice_col(line, range).trim().parse::<f64>().ok()
}

#[inline]
fn parse_f32_col(line: &str, range: Range<usize>) -> Option<f32> {
    slice_col(line, range).trim().parse::<f32>().ok()
}

/// Parses `(x, y, z)` coordinates from PDB `ATOM`/`HETATM` columns 31–54.
fn parse_atom_coords(name: &str, line: &str, line_num: usize) -> Result<DVec3> {
    let parse_one = |range: Range<usize>, field: &str| -> Result<f64> {
        let col = range.start + 1;
        let raw = slice_col(line, range);
        raw.trim().parse::<f64>().map_err(|_| StructureError::InvalidValue {
            name: name.to_owned(),
            category: "ATOM".to_owned(),
            field: field.to_owned(),
            value: raw.trim().to_owned(),
            span: Some(DocSpan::new(line_num, col, 0)),
        })
    };
    Ok(DVec3::new(
        parse_one(cols::atom::X, "x")?,
        parse_one(cols::atom::Y, "y")?,
        parse_one(cols::atom::Z, "z")?,
    ))
}

/// Parses a `SCALE`/`ORIGX`/`MTRIX` matrix row.
fn parse_matrix_row(line: &str) -> Option<[f64; 4]> {
    Some([
        parse_f64_col(line, cols::matrix::M0)?,
        parse_f64_col(line, cols::matrix::M1)?,
        parse_f64_col(line, cols::matrix::M2)?,
        parse_f64_col(line, cols::matrix::T)?,
    ])
}

/// Resolves an atom's [`Element`] from PDB columns 77–78 (`elem_col`), falling back safely to
/// PDB column 13–16 alignment (`raw_atom_name`) when columns 77–78 are blank.
fn resolve_pdb_element(elem_col: &str, raw_atom_name: &str, is_hetatm: bool) -> Element {
    // 1. Authoritative element column (cols 77–78).
    let trimmed_elem = elem_col.trim();
    if !trimmed_elem.is_empty()
        && let Some(el) = Element::from_symbol(trimmed_elem)
    {
        return el;
    }

    // 2. Column-aware fallback using PDB 4-char atom name alignment (cols 13–16).
    let bytes = raw_atom_name.as_bytes();
    if bytes.len() >= 2 {
        let b0 = bytes[0];
        // Leading digit (e.g. "1HG1", "2HB ") denotes a numbered hydrogen.
        if b0.is_ascii_digit() {
            return Element::H;
        }
        // Space in col 13 (e.g. " CA ", " CD ", " HG ", " NE ", " N  "): col 14 is a 1-letter
        // element (never misreads protein CA as Calcium or HG as Mercury).
        if b0 == b' ' {
            if let Ok(sym) = std::str::from_utf8(&bytes[1..2])
                && let Some(el) = Element::from_symbol(sym)
            {
                return el;
            }
        } else if is_hetatm && b0.is_ascii_alphabetic() {
            // Non-space in col 13 on HETATM (e.g. "HG  ", "CA  ", "ZN  ", "CL  "): cols 13–14
            // hold a right-justified 2-letter element symbol.
            if let Ok(sym) = std::str::from_utf8(&bytes[0..2])
                && let Some(el) = Element::from_symbol(sym.trim())
            {
                return el;
            }
        } else if b0.is_ascii_alphabetic() {
            // 4-char protein atom name starting with H (e.g. "HD21", "HG11") or non-H element.
            if b0.eq_ignore_ascii_case(&b'H') {
                return Element::H;
            }
            if let Ok(sym) = std::str::from_utf8(&bytes[0..2])
                && let Some(el) = Element::from_symbol(sym.trim())
            {
                return el;
            }
        }
    }

    // 3. Last-resort fallback on trimmed name.
    Element::from_symbol(raw_atom_name.trim()).unwrap_or(Element::Unknown)
}

/// Parses PDB formal charge strings in columns 79–80 (`"2+"`, `"1-"`, `"+2"`, `"-1"`).
fn parse_pdb_charge(raw: &str) -> Option<i8> {
    let s = raw.trim();
    if s.is_empty() {
        return None;
    }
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

/// Decodes a 5-character PDB atom serial field (standard decimal or Hybrid-36).
fn parse_hybrid36_usize(field: &str) -> Option<usize> {
    let s = field.trim();
    if s.is_empty() {
        return None;
    }
    if let Ok(v) = s.parse::<usize>() {
        return Some(v);
    }
    decode_hybrid36(s, 5).and_then(|v| usize::try_from(v).ok())
}

/// Decodes a 4-character PDB residue sequence number field (standard signed decimal or Hybrid-36).
fn parse_hybrid36_i32(field: &str) -> Option<i32> {
    let s = field.trim();
    if s.is_empty() {
        return None;
    }
    if let Ok(v) = s.parse::<i32>() {
        return Some(v);
    }
    decode_hybrid36(s, 4).and_then(|v| i32::try_from(v).ok())
}

/// Decodes an unsigned Hybrid-36 integer of exact field width `width` (`4` or `5`).
fn decode_hybrid36(s: &str, width: u32) -> Option<i64> {
    let bytes = s.as_bytes();
    if bytes.len() != width as usize {
        return None;
    }
    let first = bytes[0];
    let (is_upper, base_offset) = if first.is_ascii_uppercase() {
        (true, 10_i64.pow(width) - 10 * 36_i64.pow(width - 1))
    } else if first.is_ascii_lowercase() {
        (false, 10_i64.pow(width) + 16 * 36_i64.pow(width - 1))
    } else {
        return None;
    };

    let mut acc: i64 = 0;
    for &b in bytes {
        let digit = match b {
            b'0'..=b'9' => (b - b'0') as i64,
            b'A'..=b'Z' if is_upper => (b - b'A' + 10) as i64,
            b'a'..=b'z' if !is_upper => (b - b'a' + 10) as i64,
            _ => return None,
        };
        acc = acc * 36 + digit;
    }
    Some(acc + base_offset)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hybrid36_decodes_width_5_and_width_4() {
        // Width 5 (atom serials): 99999 -> A0000 = 100000, A0001 = 100001, a0000 = 43770016
        assert_eq!(parse_hybrid36_usize("99999"), Some(99_999));
        assert_eq!(parse_hybrid36_usize("A0000"), Some(100_000));
        assert_eq!(parse_hybrid36_usize("A0001"), Some(100_001));
        assert_eq!(parse_hybrid36_usize("A000A"), Some(100_010));
        assert_eq!(parse_hybrid36_usize("a0000"), Some(43_770_016));

        // Width 4 (resSeq): 9999 -> A000 = 10000, A001 = 10001
        assert_eq!(parse_hybrid36_i32(" -12"), Some(-12));
        assert_eq!(parse_hybrid36_i32("9999"), Some(9_999));
        assert_eq!(parse_hybrid36_i32("A000"), Some(10_000));
        assert_eq!(parse_hybrid36_i32("A001"), Some(10_001));
    }

    #[test]
    fn pdb_element_fallback_never_confuses_ca_or_hg() {
        // Authoritative cols 77-78 win whenever present.
        assert_eq!(resolve_pdb_element("HG", "HG  ", true), Element::Hg);
        assert_eq!(resolve_pdb_element(" C", " CA ", false), Element::C);

        // Blank cols 77-78: alignment disambiguates ATOM vs HETATM.
        assert_eq!(resolve_pdb_element("  ", " CA ", false), Element::C);
        assert_eq!(resolve_pdb_element("  ", " CD ", false), Element::C);
        assert_eq!(resolve_pdb_element("  ", " NE ", false), Element::N);
        assert_eq!(resolve_pdb_element("  ", " HG ", false), Element::H);
        assert_eq!(resolve_pdb_element("  ", "1HG1", false), Element::H);
        assert_eq!(resolve_pdb_element("  ", "HD21", false), Element::H);
        assert_eq!(resolve_pdb_element("  ", "CA  ", true), Element::Ca);
        assert_eq!(resolve_pdb_element("  ", "HG  ", true), Element::Hg);
        assert_eq!(resolve_pdb_element("  ", "ZN  ", true), Element::Zn);
    }
}
