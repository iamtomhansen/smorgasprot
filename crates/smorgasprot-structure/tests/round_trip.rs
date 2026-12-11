//! Round-trip serialization tests:
//! - Lossless `mmCIF → mmCIF` (`1TRZ.cif`, pLDDT, inline CCD, multi-model, `CifDocument`)
//! - Cross-format `1TRZ.cif → PDB → mmCIF` (verifying everything preserved + documenting inherent
//!   PDB v3.30 format limits)
//! - Cross-format `7XE6.cif.gz → PDB → mmCIF` (preserving inter-ASU disulfide symmetry codes)
//! - Cross-format `3ERZ.cif → PDB → mmCIF` (preserving Hg/Ca/Zn metals & dual assemblies)
//! - Transparent gzip `write_file` / `read_file` for `.cif.gz` and `.pdb.gz`

use std::path::Path;

use smorgasprot_structure::io::mmcif::CifDocument;
use smorgasprot_structure::{
    BfactorKind, ChainName, ConnectionKind, DepositedSecStruct, DepositedSecStructKind, Element,
    Structure, StructureError, StructureFormat, WriteOptions, WriteWarning, read_bytes, read_file,
    read_str, symmetry_partners, write_bytes, write_bytes_with, write_file, write_file_with,
    write_string, write_string_with, write_warnings,
};

fn crate_example(rel: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("examples").join(rel)
}

fn assert_atoms_match(a: &Structure, b: &Structure, label: &str) {
    assert_eq!(a.atoms.len(), b.atoms.len(), "{label}: atom count mismatch");
    assert_eq!(a.residues.len(), b.residues.len(), "{label}: residue count mismatch");
    assert_eq!(a.frames.len(), b.frames.len(), "{label}: frame count mismatch");

    for (i, (aa, ab)) in a.atoms.iter().zip(&b.atoms).enumerate() {
        assert_eq!(aa.name, ab.name, "{label}: atom {i} name");
        assert_eq!(aa.element, ab.element, "{label}: atom {i} element ({})", aa.name);
        assert_eq!(aa.alt_loc, ab.alt_loc, "{label}: atom {i} alt_loc");
        assert_eq!(aa.formal_charge, ab.formal_charge, "{label}: atom {i} formal_charge");
        assert_eq!(aa.is_hetatm, ab.is_hetatm, "{label}: atom {i} is_hetatm");

        let ra = a.residue(aa.residue_idx);
        let rb = b.residue(ab.residue_idx);
        assert_eq!(ra.comp_id, rb.comp_id, "{label}: atom {i} comp_id");
        assert_eq!(ra.auth_seq_id, rb.auth_seq_id, "{label}: atom {i} auth_seq_id");
        assert_eq!(ra.ins_code, rb.ins_code, "{label}: atom {i} ins_code");

        let ca = a.chain(aa.chain_idx);
        let cb = b.chain(ab.chain_idx);
        assert_eq!(ca.auth_asym_id, cb.auth_asym_id, "{label}: atom {i} auth_asym_id");
    }

    for (fi, (fa, fb)) in a.frames.iter().zip(&b.frames).enumerate() {
        assert_eq!(fa.model_num, fb.model_num, "{label}: frame {fi} model_num");
        for i in 0..a.atoms.len() {
            let d = (fa.coords[i] - fb.coords[i]).length();
            assert!(d < 1.5e-3, "{label}: frame {fi} atom {i} coord drift {d:.6} Å");
            assert!(
                (fa.occupancies[i] - fb.occupancies[i]).abs() < 1.5e-2,
                "{label}: frame {fi} atom {i} occupancy drift"
            );
            assert!(
                (fa.b_factors[i] - fb.b_factors[i]).abs() < 1.5e-2,
                "{label}: frame {fi} atom {i} b_factor drift"
            );
        }
    }
}

#[test]
fn lossless_mmcif_round_trip_on_1trz() {
    let orig = read_file(crate_example("1TRZ.cif")).expect("1TRZ.cif reads");
    let cif_out = write_string(&orig, StructureFormat::Mmcif).expect("write_mmcif succeeds");
    let rt = read_str("1TRZ_rt.cif", &cif_out, StructureFormat::Mmcif).expect("rt mmCIF reads");

    assert_atoms_match(&orig, &rt, "1TRZ cif->cif");
    assert_eq!(orig.chains.len(), rt.chains.len());
    for (ca, cb) in orig.chains.iter().zip(&rt.chains) {
        assert_eq!(ca.label_asym_id, cb.label_asym_id);
    }
    for (ra, rb) in orig.residues.iter().zip(&rt.residues) {
        assert_eq!(ra.label_seq_id, rb.label_seq_id);
        assert_eq!(ra.entity_idx, rb.entity_idx);
    }
    assert_eq!(orig.entities, rt.entities);
    assert_eq!(orig.deposited_sec_struct, rt.deposited_sec_struct);
    assert_eq!(orig.deposited_connections.len(), rt.deposited_connections.len());
    for (ca, cb) in orig.deposited_connections.iter().zip(&rt.deposited_connections) {
        assert_eq!(ca.a, cb.a);
        assert_eq!(ca.b, cb.b);
        assert_eq!(ca.kind, cb.kind);
        assert_eq!(ca.sym_a, cb.sym_a);
        assert_eq!(ca.sym_b, cb.sym_b);
        assert_eq!(ca.order, cb.order);
    }

    // Crystal info & all 9 assemblies preserved.
    let ca = orig.crystal.as_ref().unwrap();
    let cb = rt.crystal.as_ref().unwrap();
    assert_eq!(ca.unit_cell, cb.unit_cell);
    assert_eq!(ca.space_group, cb.space_group);
    assert!(ca.scale.is_some() && cb.scale.is_some());
    assert!(ca.origx.is_some() && cb.origx.is_some());
    assert_eq!(orig.assemblies.len(), rt.assemblies.len());
}

#[test]
fn cross_format_round_trip_1trz_cif_to_pdb_to_cif() {
    let orig = read_file(crate_example("1TRZ.cif")).expect("1TRZ.cif reads");

    // 1. mmCIF → PDB → Structure
    let pdb_text = write_string(&orig, StructureFormat::Pdb).expect("write_pdb succeeds");
    let via_pdb = read_str("1TRZ.pdb", &pdb_text, StructureFormat::Pdb).expect("PDB reads back");

    // 2. PDB-loaded Structure → mmCIF → Structure
    let cif_text = write_string(&via_pdb, StructureFormat::Mmcif).expect("write_mmcif succeeds");
    let final_cif = read_str("1TRZ_final.cif", &cif_text, StructureFormat::Mmcif)
        .expect("final mmCIF reads back");

    // All atoms, residues, coordinates, elements, charges, altlocs, B-factors, occupancies match!
    assert_atoms_match(&orig, &via_pdb, "1TRZ cif->pdb");
    assert_atoms_match(&orig, &final_cif, "1TRZ cif->pdb->cif");

    // Crystallographic unit cell, space group ("H 3"), SCALE, and ORIGX all survive!
    let c_orig = orig.crystal.as_ref().unwrap();
    let c_final = final_cif.crystal.as_ref().unwrap();
    assert_eq!(c_orig.unit_cell, c_final.unit_cell);
    assert_eq!(
        c_orig.space_group.as_ref().unwrap().hm_symbol,
        c_final.space_group.as_ref().unwrap().hm_symbol
    );
    assert!(c_final.scale.is_some());
    assert!(c_final.origx.is_some());

    // All 6 disulfides and all 20 metal coordinations (including 2_555 / 3_555 symmetry codes!)
    // survive CIF → PDB → CIF!
    let disulf_orig = orig
        .deposited_connections
        .iter()
        .filter(|c| c.kind == ConnectionKind::Disulfide)
        .count();
    let disulf_final = final_cif
        .deposited_connections
        .iter()
        .filter(|c| c.kind == ConnectionKind::Disulfide)
        .count();
    assert_eq!(disulf_orig, 6);
    assert_eq!(disulf_final, 6);

    let metal_orig = orig
        .deposited_connections
        .iter()
        .filter(|c| c.kind == ConnectionKind::MetalCoordination)
        .count();
    let metal_final = final_cif
        .deposited_connections
        .iter()
        .filter(|c| c.kind == ConnectionKind::MetalCoordination)
        .count();
    assert_eq!(metal_orig, 20);
    assert_eq!(metal_final, 20);

    // Every HELIX and SHEET survives; PDB inherently omits Turn/Bend annotations.
    let expected_hs: Vec<_> = orig
        .deposited_sec_struct
        .iter()
        .filter(|s| {
            matches!(s.kind, DepositedSecStructKind::Helix(_) | DepositedSecStructKind::Sheet)
        })
        .cloned()
        .collect();
    assert_eq!(final_cif.deposited_sec_struct, expected_hs);

    // All 9 biological assemblies survive REMARK 350 round-trip.
    assert_eq!(final_cif.assemblies.len(), orig.assemblies.len());

    // Inherent legacy PDB v3.30 losses verified explicitly:
    assert!(final_cif.entities.is_empty(), "PDB v3.30 carries no _entity table");
}

#[test]
fn cross_format_round_trip_7xe6_preserves_inter_asu_disulfides() {
    let orig = read_file(crate_example("7XE6.cif.gz")).expect("7XE6 reads");
    let pdb_text = write_string(&orig, StructureFormat::Pdb).expect("7XE6 writes PDB");
    let via_pdb = read_str("7XE6.pdb", &pdb_text, StructureFormat::Pdb).expect("7XE6 PDB reads");
    let cif_text = write_string(&via_pdb, StructureFormat::Mmcif).expect("7XE6 writes CIF");
    let final_cif = read_str("7XE6_rt.cif", &cif_text, StructureFormat::Mmcif).unwrap();

    assert_atoms_match(&orig, &final_cif, "7XE6 cif->pdb->cif");

    // Both inter-ASU disulfides (3_655 @ 2.048 Å and 5_555 @ 2.017 Å) survive CIF → PDB → CIF!
    let partners = symmetry_partners(&final_cif).expect("symmetry_partners works after round-trip");
    let mut dists: Vec<f64> = partners
        .iter()
        .filter(|p| p.kind == ConnectionKind::Disulfide)
        .map(|p| p.distance_a)
        .collect();
    dists.sort_by(f64::total_cmp);
    assert_eq!(dists.len(), 2);
    assert!((dists[0] - 2.017).abs() < 0.005);
    assert!((dists[1] - 2.048).abs() < 0.005);
}

#[test]
fn cross_format_round_trip_3erz_preserves_hg_ca_zn_and_assemblies() {
    let orig = read_file(crate_example("3ERZ.cif")).expect("3ERZ.cif reads");
    let pdb_text = write_string(&orig, StructureFormat::Pdb).expect("3ERZ writes PDB");
    let via_pdb = read_str("3ERZ.pdb", &pdb_text, StructureFormat::Pdb).expect("3ERZ PDB reads");
    let cif_text = write_string(&via_pdb, StructureFormat::Mmcif).expect("3ERZ writes CIF");
    let final_cif = read_str("3ERZ_rt.cif", &cif_text, StructureFormat::Mmcif).unwrap();

    assert_atoms_match(&orig, &final_cif, "3ERZ cif->pdb->cif");
    assert!(final_cif.atoms.iter().any(|a| a.element == Element::Hg));
    assert!(final_cif.atoms.iter().any(|a| a.element == Element::Ca));
    assert!(final_cif.atoms.iter().any(|a| a.element == Element::Zn));
    assert_eq!(final_cif.assemblies.len(), 2);
}

#[test]
fn round_trips_plddt_inline_ccd_multimodel_and_gzip_files() {
    let cif = "\
data_af3
_ma_qa_metric.id 1
_ma_qa_metric.name pLDDT
_ma_qa_metric.type pLDDT
_ma_qa_metric.mode local
loop_
_chem_comp.id
_chem_comp.name
LIG 'CUSTOM LIGAND'
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
LIG C1 C 0
LIG O1 O 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
LIG C1 O1 DOUB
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
HETATM 1 C C1 . LIG A 1 . ? 0.0 0.0 0.0 1.0 92.5 1 A 1
HETATM 2 O O1 . LIG A 1 . ? 1.2 0.0 0.0 1.0 91.0 1 A 1
HETATM 3 C C1 . LIG A 1 . ? 0.1 0.0 0.0 1.0 92.5 1 A 2
HETATM 4 O O1 . LIG A 1 . ? 1.3 0.0 0.0 1.0 91.0 1 A 2
";
    let orig = read_str("af3.cif", cif, StructureFormat::Mmcif).unwrap();
    assert_eq!(orig.frames.len(), 2);
    assert_eq!(orig.first_frame().unwrap().b_factor_kind, BfactorKind::Plddt);
    assert_eq!(orig.inline_components.len(), 1);

    // Round-trip through gzipped files via `write_file` / `read_file`.
    let dir = std::env::temp_dir().join(format!("smorgasprot-rt-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let gz_cif = dir.join("af3.cif.gz");
    let cif_report = write_file(&orig, &gz_cif).unwrap();
    assert!(cif_report.is_clean(), "mmCIF export should have no warnings");
    let rt_cif = read_file(&gz_cif).unwrap();
    assert_atoms_match(&orig, &rt_cif, "af3.cif.gz");
    assert_eq!(rt_cif.first_frame().unwrap().b_factor_kind, BfactorKind::Plddt);
    assert_eq!(rt_cif.inline_components.len(), 1);

    let gz_pdb = dir.join("af3.pdb.gz");
    let pdb_report = write_file(&orig, &gz_pdb).unwrap();
    assert_eq!(pdb_report.warnings, vec![WriteWarning::PlddtWrittenAsBfactor]);
    let rt_pdb = read_file(&gz_pdb).unwrap();
    assert_atoms_match(&orig, &rt_pdb, "af3.pdb.gz");

    // Raw CifDocument lossless round-trip.
    let doc = CifDocument::parse("af3.cif", cif).unwrap();
    let serialized = doc.to_cif_string();
    let doc2 = CifDocument::parse("af3_2.cif", &serialized).unwrap();
    assert_eq!(doc.blocks.len(), doc2.blocks.len());
    assert_eq!(doc.blocks[0].categories.len(), doc2.blocks[0].categories.len());

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn pdb_write_warnings_and_strict_mode() {
    // 1. Real 1TRZ.cif -> PDB warns about label_asym_id != auth_asym_id (chains E..M -> A..D),
    //    and does NOT warn about Turn/Bend or pLDDT (or _entity tables).
    let trz_cif = read_file(crate_example("1TRZ.cif")).unwrap();
    let out = write_string_with(&trz_cif, StructureFormat::Pdb, &WriteOptions::lenient()).unwrap();
    assert_eq!(out.report.warnings.len(), 1);
    match &out.report.warnings[0] {
        WriteWarning::ChainLabelMismatch { mappings } => {
            assert_eq!(mappings.len(), 9);
            assert!(mappings.iter().all(|(label, auth)| label != auth));
            assert!(mappings.iter().any(|(label, auth)| label == "E" && auth == "B"));
            assert!(mappings.iter().any(|(label, auth)| label == "J" && auth == "A"));
        }
        other => panic!("expected ChainLabelMismatch, got {other:?}"),
    }
    assert!(out.report.to_string().contains("label_asym_id"));

    // 1TRZ.cif -> mmCIF is completely clean even under strict mode.
    let cif_out =
        write_string_with(&trz_cif, StructureFormat::Mmcif, &WriteOptions::strict()).unwrap();
    assert!(cif_out.report.is_clean());

    // 2. Real 1TRZ.pdb -> PDB has no label_asym_id, no turns/bends, no pLDDT -> clean & strict OK.
    let trz_pdb = read_file(crate_example("1TRZ.pdb")).unwrap();
    assert!(write_warnings(&trz_pdb, StructureFormat::Pdb).is_empty());
    let strict_pdb =
        write_string_with(&trz_pdb, StructureFormat::Pdb, &WriteOptions::strict()).unwrap();
    assert!(strict_pdb.report.is_clean());

    // 3. Structure with all three warning triggers: mismatched label_asym_id, Turn + Bend, pLDDT.
    let mut mixed = trz_cif.clone();
    mixed.deposited_sec_struct.push(DepositedSecStruct {
        chain_id: ChainName::new("A"),
        start_seq: 1,
        end_seq: 4,
        kind: DepositedSecStructKind::Turn,
    });
    mixed.deposited_sec_struct.push(DepositedSecStruct {
        chain_id: ChainName::new("B"),
        start_seq: 5,
        end_seq: 8,
        kind: DepositedSecStructKind::Turn,
    });
    mixed.deposited_sec_struct.push(DepositedSecStruct {
        chain_id: ChainName::new("B"),
        start_seq: 10,
        end_seq: 12,
        kind: DepositedSecStructKind::Bend,
    });
    mixed.frames[0].b_factor_kind = BfactorKind::Plddt;

    let preflight = write_warnings(&mixed, StructureFormat::Pdb);
    assert_eq!(preflight.len(), 3);
    assert!(matches!(preflight[0], WriteWarning::ChainLabelMismatch { .. }));
    assert_eq!(preflight[1], WriteWarning::SecStructOmitted { turns: 2, bends: 1 });
    assert_eq!(preflight[2], WriteWarning::PlddtWrittenAsBfactor);

    // Strict mode rejects lossy PDB export BEFORE touching disk.
    let dir = std::env::temp_dir().join(format!("smorgasprot-strict-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let strict_path = dir.join("should_not_exist.pdb");
    let err = write_file_with(&mixed, &strict_path, &WriteOptions::strict()).unwrap_err();
    assert!(!strict_path.exists(), "strict mode must fail before creating output file");
    match err {
        StructureError::LossyWrite { format, warnings } => {
            assert_eq!(format, StructureFormat::Pdb);
            assert_eq!(warnings, preflight);
        }
        other => panic!("expected LossyWrite error, got {other:?}"),
    }

    // Same structure exports cleanly to mmCIF under strict mode.
    let cif_path = dir.join("lossless.cif");
    let cif_report = write_file_with(&mixed, &cif_path, &WriteOptions::strict()).unwrap();
    assert!(cif_report.is_clean());
    assert!(cif_path.exists());

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn in_memory_write_bytes_and_pdb_polymer_links() {
    let trz_cif = read_file(crate_example("1TRZ.cif")).unwrap();

    // 1. Plain and gzipped in-memory mmCIF bytes.
    let plain_cif = write_bytes(&trz_cif, "1TRZ.cif").unwrap();
    assert!(plain_cif.report.is_clean());
    assert!(plain_cif.bytes.starts_with(b"data_"));
    let rt_plain = read_bytes("1TRZ.cif", &plain_cif.bytes).unwrap();
    assert_atoms_match(&trz_cif, &rt_plain, "write_bytes plain cif");

    let gz_cif = write_bytes(&trz_cif, "1TRZ.cif.gz").unwrap();
    assert!(gz_cif.report.is_clean());
    assert_eq!(&gz_cif.bytes[..2], &[0x1f, 0x8b], "expected RFC 1952 gzip header");
    assert!(gz_cif.bytes.len() < plain_cif.bytes.len(), "gzip output should be smaller");
    let rt_gz = read_bytes("1TRZ.cif.gz", &gz_cif.bytes).unwrap();
    assert_atoms_match(&trz_cif, &rt_gz, "write_bytes gz cif");

    // 2. Gzipped in-memory PDB bytes preserve warnings and honor WriteOptions::strict().
    let gz_pdb = write_bytes(&trz_cif, "1TRZ.pdb.gz").unwrap();
    assert!(gz_pdb.report.has_warnings());
    assert_eq!(&gz_pdb.bytes[..2], &[0x1f, 0x8b]);
    let mut rt_pdb = read_bytes("1TRZ.pdb.gz", &gz_pdb.bytes).unwrap();
    assert_atoms_match(&trz_cif, &rt_pdb, "write_bytes gz pdb");

    let strict_err = write_bytes_with(&trz_cif, "1TRZ.pdb.gz", &WriteOptions::strict()).unwrap_err();
    assert!(matches!(strict_err, StructureError::LossyWrite { format: StructureFormat::Pdb, .. }));

    // 3. Standalone polymer backbone linking works on PDB files even without CCD loaded.
    let added = rt_pdb.resolve_polymer_bonds();
    assert_eq!(added, 98, "expected 98 polypeptide C-N bonds on 1TRZ.pdb");
}
