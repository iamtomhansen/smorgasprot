//! Integration tests for the native PDBx/mmCIF reader, `ReadOptions`, and real PDB fixtures.

use std::path::Path;

use smorgasprot_structure::{
    BfactorKind, ConnectionKind, Element, EntityKind, ReadOptions, ReadSections, Structure,
    StructureFormat, SymmetryCode, read_file, read_file_with, read_str, read_str_with,
};

fn examples_dir() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("examples")
}

fn assert_1trz_core_invariants(file: &str, s: &Structure) {
    assert_eq!(s.name, "1TRZ");
    assert_eq!(s.frames.len(), 1, "{file}");
    assert!(!s.atoms.is_empty(), "{file}");
    assert_eq!(s.frames[0].coords.len(), s.atoms.len(), "{file}");
    assert_eq!(s.frames[0].b_factors.len(), s.atoms.len(), "{file}");
    assert_eq!(s.frames[0].occupancies.len(), s.atoms.len(), "{file}");
    assert_eq!(s.frames[0].b_factor_kind, BfactorKind::IsotropicB, "{file}");

    // 1TRZ contains Zn2+ ions on the crystallographic 3-fold axis with ~0.33 occupancy.
    let zn_occupancies: Vec<f32> = s
        .atoms
        .iter()
        .filter(|a| a.element == Element::Zn)
        .map(|a| s.frames[0].occupancies[a.idx.0 as usize])
        .collect();
    assert_eq!(zn_occupancies.len(), 2, "{file}: expected 2 Zn ions in ASU");
    assert!(
        zn_occupancies.iter().all(|&occ| (occ - 0.33).abs() < 0.05),
        "{file}: expected ~0.33 occupancy on 3-fold axis, got {zn_occupancies:?}"
    );

    // Crystallographic unit cell for H 3 insulin hexamer (a = b = 80.638 Å, c = 37.782 Å, γ = 120°).
    let crystal = s.crystal.as_ref().expect("1TRZ should carry crystal metadata");
    let uc = crystal.unit_cell.expect("1TRZ unit cell");
    assert!((uc.a - 80.638).abs() < 0.01, "{file}: a={}", uc.a);
    assert!((uc.c - 37.782).abs() < 0.01, "{file}: c={}", uc.c);
    assert!((uc.gamma_deg - 120.0).abs() < 0.01, "{file}: gamma={}", uc.gamma_deg);

    let sg = crystal.space_group.as_ref().expect("1TRZ space group");
    assert_eq!(sg.hm_symbol, "H 3");
    if file.ends_with(".cif") {
        assert_eq!(sg.it_number, Some(146));
    }

    // Deposited secondary structure should be populated natively.
    assert!(!s.deposited_sec_struct.is_empty(), "{file}: expected deposited SS");
}

#[test]
fn mmcif_reads_1trz_losslessly() {
    let s = read_file(examples_dir().join("1TRZ.cif")).expect("1TRZ.cif");
    assert_1trz_core_invariants("1TRZ.cif", &s);

    // 1. Both `label_asym_id` and `auth_asym_id` are preserved (e.g., Zn has label E, auth B).
    let zn_chain = s
        .chains
        .iter()
        .find(|c| c.label_asym_id.as_deref() == Some("E"))
        .expect("label_asym_id E for Zn");
    assert_eq!(zn_chain.auth_asym_id.as_str(), "B");

    // 2. Entities parsed from `_entity` and `_entity_poly_seq`.
    assert!(s.entities.iter().any(|e| e.kind == EntityKind::Polymer && !e.polymer_seq.is_empty()));
    assert!(s.entities.iter().any(|e| e.kind == EntityKind::NonPolymer));
    assert!(s.entities.iter().any(|e| e.kind == EntityKind::Water));

    // 3. Explicit `_struct_conn`: 6 disulfides + metal coordinations including 3-fold symmetry.
    let disulfs: Vec<_> = s
        .deposited_connections
        .iter()
        .filter(|c| c.kind == ConnectionKind::Disulfide)
        .collect();
    assert_eq!(disulfs.len(), 6, "1TRZ insulin dimer has 6 disulfide bonds");

    let metal_3fold = s.deposited_connections.iter().find(|c| {
        c.kind == ConnectionKind::MetalCoordination
            && c.sym_a == SymmetryCode { op_index: 3, cell_shift: [0, 0, 0] }
            && s.atom(c.b).element == Element::Zn
    });
    let conn = metal_3fold.expect("expected 3_555 HIS NE2 -> ZN metalc connection");
    assert_eq!(s.atom(conn.a).name, "NE2");
    assert!(conn.dist_a.is_some_and(|d| (d - 2.02).abs() < 0.1));

    // 4. Biological assemblies (`_pdbx_struct_assembly*` + `_pdbx_struct_oper_list`).
    assert!(!s.assemblies.is_empty(), "1TRZ should define biological assemblies");
    let asm1 = &s.assemblies[0];
    assert!(!asm1.generators.is_empty());
    assert!(asm1.operators.len() >= 3, "hexamer assembly needs at least 3-fold operators");
}

#[test]
fn read_options_customize_sections_on_1trz_cif() {
    let path = examples_dir().join("1TRZ.cif");

    // Metadata-only skips `_atom_site` completely while keeping crystal, entities, assemblies, SS.
    let meta = read_file_with(&path, &ReadOptions::metadata_only()).expect("metadata_only");
    assert!(meta.atoms.is_empty());
    assert!(meta.frames.is_empty());
    assert!(meta.crystal.is_some());
    assert!(!meta.entities.is_empty());
    assert!(!meta.assemblies.is_empty());
    assert!(!meta.deposited_sec_struct.is_empty());

    // Coordinates-only populates atoms & frames while skipping metadata sections.
    let coords = read_file_with(&path, &ReadOptions::coordinates_only()).expect("coordinates_only");
    assert!(!coords.atoms.is_empty());
    assert_eq!(coords.frames.len(), 1);
    assert!(coords.crystal.is_none());
    assert!(coords.entities.is_empty());
    assert!(coords.assemblies.is_empty());
    assert!(coords.deposited_connections.is_empty());
    assert!(coords.deposited_sec_struct.is_empty());

    // Crystal-only skips atoms, entities, and SS.
    let crystal_only =
        read_file_with(&path, &ReadOptions::default().with_sections(ReadSections::CRYSTAL_ONLY))
            .expect("crystal_only");
    assert!(crystal_only.atoms.is_empty());
    assert!(crystal_only.crystal.is_some());
    assert!(!crystal_only.assemblies.is_empty());
    assert!(crystal_only.entities.is_empty());
}

#[test]
fn loads_all_workspace_gzipped_mmcif_examples() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    for file in [
        "13AJ.cif.gz",
        "3HS4.cif.gz",
        "3OTJ.cif.gz",
        "3SGJ.cif.gz",
        "4KE2.cif.gz",
        "4MLI.cif.gz",
    ] {
        let path = root.join(file);
        if !path.exists() {
            continue;
        }
        let s = read_file(&path).unwrap_or_else(|e| panic!("failed to read {file}: {e}"));
        assert!(!s.atoms.is_empty(), "{file}");
        assert_eq!(s.frames[0].coords.len(), s.atoms.len(), "{file}");
    }
}

#[test]
fn parses_multi_model_and_respects_max_models() {
    let cif = "\
data_NMR
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N  . GLY A 1 1.0 2.0 3.0 1.0 10.0 1 A 1
ATOM 2 C CA . GLY A 1 2.0 2.0 3.0 1.0 10.0 1 A 1
ATOM 1 N N  . GLY A 1 1.5 2.5 3.5 1.0 12.0 1 A 2
ATOM 2 C CA . GLY A 1 2.5 2.5 3.5 1.0 12.0 1 A 2
";
    let full = read_str("nmr.cif", cif, StructureFormat::Mmcif).unwrap();
    assert_eq!(full.atoms.len(), 2);
    assert_eq!(full.frames.len(), 2);
    assert_eq!(full.frames[0].model_num, 1);
    assert_eq!(full.frames[1].model_num, 2);
    assert!((full.frames[1].coords[0].x - 1.5).abs() < 1e-12);

    let first_only = read_str_with(
        "nmr.cif",
        cif,
        StructureFormat::Mmcif,
        &ReadOptions::default().with_max_models(1),
    )
    .unwrap();
    assert_eq!(first_only.frames.len(), 1);
}

#[test]
fn detects_plddt_and_preserves_microheterogeneity_in_one_residue() {
    let cif = "\
data_AF
_ma_qa_metric.id 1
_ma_qa_metric.name pLDDT
_ma_qa_metric.type pLDDT
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
ATOM 1 C CA . SER A 42 0.0 0.0 0.0 1.0 95.4 42 A
ATOM 2 O OG A SER A 42 1.0 0.0 0.0 0.5 92.1 42 A
ATOM 3 C CB B ALA A 42 1.1 0.1 0.0 0.5 91.0 42 A
";
    let s = read_str("af.cif", cif, StructureFormat::Mmcif).unwrap();
    assert_eq!(s.frames[0].b_factor_kind, BfactorKind::Plddt);
    assert_eq!(s.residues.len(), 1, "microheterogeneous SER/ALA at seq 42 stays in one residue");
    assert_eq!(s.atoms.len(), 3);
    assert_eq!(s.atoms[0].alt_loc, None);
    assert_eq!(s.atoms[1].alt_loc, Some('A'));
    assert_eq!(s.atoms[2].alt_loc, Some('B'));
}

#[test]
fn loads_1trz_pdb_example() {
    let s = read_file(examples_dir().join("1TRZ.pdb")).expect("1TRZ.pdb");
    assert_1trz_core_invariants("1TRZ.pdb", &s);
}
