//! End-to-end PDB ↔ mmCIF parity integration tests on `1TRZ` (insulin hexamer, H 3) and `3ERZ`
//! (dual 24-meric assemblies with Hg²⁺ and Ca²⁺ ions).

use std::collections::HashMap;
use std::path::Path;

use smorgasprot_structure::{
    ConnectionKind, Element, ReadOptions, Structure, StructureFormat, SymmetryCode, read_file,
    read_file_with, read_str, read_str_with,
};

fn examples_dir() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("examples")
}

/// Verifies coordinate, element, occupancy, B-factor, crystal, assembly, and secondary-structure
/// parity between a PDB and mmCIF parse of the same PDB entry.
fn assert_pdb_mmcif_parity(entry: &str, pdb: &Structure, cif: &Structure) {
    assert_eq!(pdb.name, entry);
    assert_eq!(cif.name, entry);

    // 1. Exact atom count parity.
    assert_eq!(
        pdb.atoms.len(),
        cif.atoms.len(),
        "{entry}: atom count mismatch (pdb={}, cif={})",
        pdb.atoms.len(),
        cif.atoms.len()
    );
    assert_eq!(pdb.frames.len(), cif.frames.len(), "{entry}: frame count mismatch");

    // 2. Per-atom parity keyed by `(auth_asym_id, auth_seq_id, ins_code, atom_name, alt_loc)`.
    let key_of = |s: &Structure, i: usize| {
        let a = &s.atoms[i];
        let r = s.residue(a.residue_idx);
        let c = s.chain(a.chain_idx);
        (c.auth_asym_id.as_str().to_owned(), r.auth_seq_id, r.ins_code, a.name.clone(), a.alt_loc)
    };
    let cif_map: HashMap<_, usize> = (0..cif.atoms.len()).map(|i| (key_of(cif, i), i)).collect();
    assert_eq!(cif_map.len(), cif.atoms.len(), "{entry}: duplicate atom keys in cif");

    for i in 0..pdb.atoms.len() {
        let key = key_of(pdb, i);
        let &j = cif_map
            .get(&key)
            .unwrap_or_else(|| panic!("{entry}: PDB atom {key:?} missing in mmCIF"));
        assert_eq!(pdb.atoms[i].element, cif.atoms[j].element, "{entry}: element mismatch at {key:?}");
        let dist = pdb.frames[0].coords[i].distance(cif.frames[0].coords[j]);
        assert!(dist < 1e-2, "{entry}: coordinate mismatch {dist} Å at {key:?}");
        assert!(
            (pdb.frames[0].occupancies[i] - cif.frames[0].occupancies[j]).abs() < 1e-2,
            "{entry}: occupancy mismatch at {key:?}"
        );
        assert!(
            (pdb.frames[0].b_factors[i] - cif.frames[0].b_factors[j]).abs() < 1e-2,
            "{entry}: B-factor mismatch at {key:?}"
        );
    }

    // 3. Crystallographic unit cell, space group, SCALE, and ORIGX parity.
    let pc = pdb.crystal.as_ref().expect("pdb crystal");
    let cc = cif.crystal.as_ref().expect("cif crystal");
    let puc = pc.unit_cell.expect("pdb unit cell");
    let cuc = cc.unit_cell.expect("cif unit cell");
    assert!((puc.a - cuc.a).abs() < 1e-2, "{entry}: cell a");
    assert!((puc.b - cuc.b).abs() < 1e-2, "{entry}: cell b");
    assert!((puc.c - cuc.c).abs() < 1e-2, "{entry}: cell c");
    assert!((puc.alpha_deg - cuc.alpha_deg).abs() < 1e-2, "{entry}: alpha");
    assert!((puc.beta_deg - cuc.beta_deg).abs() < 1e-2, "{entry}: beta");
    assert!((puc.gamma_deg - cuc.gamma_deg).abs() < 1e-2, "{entry}: gamma");
    assert_eq!(
        pc.space_group.as_ref().map(|s| s.hm_symbol.as_str()),
        cc.space_group.as_ref().map(|s| s.hm_symbol.as_str()),
        "{entry}: space group symbol"
    );
    assert!(pc.scale.is_some() && cc.scale.is_some(), "{entry}: SCALE matrix");
    assert!(pc.origx.is_some() && cc.origx.is_some(), "{entry}: ORIGX matrix");

    // 4. Biological assemblies count parity.
    assert_eq!(
        pdb.assemblies.len(),
        cif.assemblies.len(),
        "{entry}: assembly count mismatch (pdb={}, cif={})",
        pdb.assemblies.len(),
        cif.assemblies.len()
    );

    // 5. Deposited secondary structure parity (helices and sheets only: legacy PDB v3.30 does not
    //    annotate turns or bends the way mmCIF `_struct_conf` can).
    let helix_or_sheet_count = |s: &Structure| {
        s.deposited_sec_struct
            .iter()
            .filter(|ss| {
                matches!(
                    ss.kind,
                    smorgasprot_structure::DepositedSecStructKind::Helix(_)
                        | smorgasprot_structure::DepositedSecStructKind::Sheet
                )
            })
            .count()
    };
    assert_eq!(
        helix_or_sheet_count(pdb),
        helix_or_sheet_count(cif),
        "{entry}: deposited helix/sheet SS count mismatch"
    );
}

#[test]
fn parity_1trz_pdb_vs_mmcif() {
    let pdb = read_file(examples_dir().join("1TRZ.pdb")).expect("1TRZ.pdb");
    let cif = read_file(examples_dir().join("1TRZ.cif")).expect("1TRZ.cif");
    assert_pdb_mmcif_parity("1TRZ", &pdb, &cif);

    // Disulfides: exact 6 in both formats.
    let pdb_ss = pdb
        .deposited_connections
        .iter()
        .filter(|c| c.kind == ConnectionKind::Disulfide)
        .count();
    let cif_ss = cif
        .deposited_connections
        .iter()
        .filter(|c| c.kind == ConnectionKind::Disulfide)
        .count();
    assert_eq!(pdb_ss, 6);
    assert_eq!(cif_ss, 6);

    // 3-fold symmetry Zn-His coordination present in BOTH PDB (`LINK 3555 1555`) and mmCIF (`3_555`).
    let has_3fold_zn = |s: &Structure| {
        s.deposited_connections.iter().any(|c| {
            c.kind == ConnectionKind::MetalCoordination
                && c.sym_a == SymmetryCode { op_index: 3, cell_shift: [0, 0, 0] }
                && s.atom(c.b).element == Element::Zn
                && s.atom(c.a).name == "NE2"
        })
    };
    assert!(has_3fold_zn(&pdb), "1TRZ.pdb missing 3_555 HIS NE2 -> ZN LINK");
    assert!(has_3fold_zn(&cif), "1TRZ.cif missing 3_555 HIS NE2 -> ZN metalc");
}

#[test]
fn parity_3erz_pdb_vs_mmcif_and_gz() {
    let pdb = read_file(examples_dir().join("3ERZ.pdb")).expect("3ERZ.pdb");
    let cif = read_file(examples_dir().join("3ERZ.cif")).expect("3ERZ.cif");
    let cif_gz = read_file(examples_dir().join("3ERZ.cif.gz")).expect("3ERZ.cif.gz");

    assert_pdb_mmcif_parity("3ERZ", &pdb, &cif);
    assert_eq!(cif.atoms.len(), cif_gz.atoms.len());

    // Unusual elements: Hg2+ and Ca2+ ions must match identically in PDB and mmCIF.
    let count_el = |s: &Structure, el: Element| s.atoms.iter().filter(|a| a.element == el).count();
    let pdb_hg = count_el(&pdb, Element::Hg);
    let cif_hg = count_el(&cif, Element::Hg);
    assert!(pdb_hg >= 12, "3ERZ should contain at least 12 Hg ions, got {pdb_hg}");
    assert_eq!(pdb_hg, cif_hg, "3ERZ Hg count mismatch");

    let pdb_ca = count_el(&pdb, Element::Ca);
    let cif_ca = count_el(&cif, Element::Ca);
    assert!(pdb_ca > 0, "3ERZ should contain Ca ions");
    assert_eq!(pdb_ca, cif_ca, "3ERZ Ca count mismatch");

    // Dual 24-meric biological assemblies (BIOMOLECULE 1 = chains A-F, BIOMOLECULE 2 = chains G-L).
    assert_eq!(pdb.assemblies.len(), 2);
    assert_eq!(pdb.assemblies[0].operators.len(), 4);
    assert_eq!(pdb.assemblies[1].operators.len(), 4);
    assert_eq!(pdb.assemblies[0].generators[0].asym_ids.len(), 6);
    assert_eq!(pdb.assemblies[1].generators[0].asym_ids.len(), 6);

    // Metal coordinations (`LINK` vs `_struct_conn` `metalc`) present in both formats.
    let pdb_metal = pdb
        .deposited_connections
        .iter()
        .filter(|c| c.kind == ConnectionKind::MetalCoordination)
        .count();
    let cif_metal = cif
        .deposited_connections
        .iter()
        .filter(|c| c.kind == ConnectionKind::MetalCoordination)
        .count();
    assert!(pdb_metal >= 12, "3ERZ.pdb metal LINKs: {pdb_metal}");
    assert!(cif_metal >= 12, "3ERZ.cif metalc rows: {cif_metal}");

    // ReadOptions metadata-only works identically on PDB.
    let meta = read_file_with(examples_dir().join("3ERZ.pdb"), &ReadOptions::metadata_only())
        .expect("metadata_only 3ERZ.pdb");
    assert!(meta.atoms.is_empty());
    assert!(meta.crystal.is_some());
    assert_eq!(meta.assemblies.len(), 2);
    assert!(!meta.deposited_sec_struct.is_empty());
}

#[test]
fn pdb_multi_model_and_conect_deduplication() {
    let pdb = "\
MODEL        1
ATOM      1  N   GLY A   1       1.000   2.000   3.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       2.000   2.000   3.000  1.00 10.00           C
ENDMDL
MODEL        2
ATOM      1  N   GLY A   1       1.500   2.500   3.500  1.00 12.00           N
ATOM      2  CA  GLY A   1       2.500   2.500   3.500  1.00 12.00           C
ENDMDL
CONECT    1    2
CONECT    2    1
END
";
    let s = read_str("mini.pdb", pdb, StructureFormat::Pdb).unwrap();
    assert_eq!(s.atoms.len(), 2);
    assert_eq!(s.frames.len(), 2);
    assert_eq!(s.frames[0].model_num, 1);
    assert_eq!(s.frames[1].model_num, 2);
    assert!((s.frames[1].coords[0].x - 1.5).abs() < 1e-12);
    assert_eq!(s.deposited_connections.len(), 1, "symmetric CONECT deduplicated to 1 bond");
    assert_eq!(s.deposited_connections[0].kind, ConnectionKind::Covalent);

    let first_only = read_str_with(
        "mini.pdb",
        pdb,
        StructureFormat::Pdb,
        &ReadOptions::default().with_max_models(1),
    )
    .unwrap();
    assert_eq!(first_only.frames.len(), 1);
}
