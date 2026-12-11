//! Integration tests for inline CCD harvesting and intra-CCD covalent bond resolution.

#![cfg(feature = "ccd")]

use std::path::Path;

use smorgasprot_structure::{
    BondOrder, BondOrigin, BondResolveOptions, CcdLibrary, ComponentId, ReadOptions,
    StructureFormat, read_file, read_str, read_str_with,
};

fn workspace_file(rel: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join(rel)
}

#[test]
fn harvests_inline_components_single_block_and_respects_toggle() {
    let cif = "\
data_af3_model
loop_
_chem_comp.id
_chem_comp.type
_chem_comp.name
GLY 'L-PEPTIDE LINKING' GLYCINE
LIG NON-POLYMER 'CUSTOM BENZENE RING'
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_aromatic_flag
LIG C1 C 0 Y
LIG C2 C 0 Y
LIG O1 O 0 N
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
LIG C1 C2 DOUB Y
LIG C2 O1 SING N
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
ATOM   1 N N  . GLY A 1 1 ? 0.0 0.0 0.0 1.0 90.0 1 A 1
HETATM 2 C C1 . LIG B 2 . ? 5.0 0.0 0.0 1.0 85.0 1 B 1
HETATM 3 C C2 . LIG B 2 . ? 6.4 0.0 0.0 1.0 85.0 1 B 1
HETATM 4 O O1 . LIG B 2 . ? 7.1 1.2 0.0 1.0 85.0 1 B 1
";

    // Default (ReadOptions::full) harvests LIG but NOT GLY (which has no `_chem_comp_atom`).
    let mut structure = read_str("af3.cif", cif, StructureFormat::Mmcif).unwrap();
    assert_eq!(structure.inline_components.len(), 1);
    assert_eq!(structure.inline_components[0].0, "LIG");

    // Inline component loads cleanly into a CcdLibrary via `add_inline_components`.
    let mut lib = CcdLibrary::new();
    assert_eq!(lib.add_inline_components(&structure), 1);
    let lig = lib.component(&ComponentId::new("LIG")).unwrap();
    assert_eq!(lig.name.as_deref(), Some("CUSTOM BENZENE RING"));
    assert_eq!(lig.atoms.len(), 3);
    assert_eq!(lig.bonds.len(), 2);
    assert_eq!(lig.bonds[0].order, BondOrder::Double);
    assert!(lig.bonds[0].aromatic);

    // Resolving bonds against an EMPTY CcdLibrary still resolves LIG via inline_components,
    // while reporting GLY as missing.
    let empty_lib = CcdLibrary::new();
    let report = structure.resolve_ccd_bonds(&empty_lib);
    assert_eq!(report.ccd_bonds_added, 2);
    assert_eq!(report.explicit_bonds_added, 0);
    assert_eq!(report.missing_components.len(), 1);
    assert!(report.missing_components.contains(&ComponentId::new("GLY")));
    assert_eq!(structure.bonds.len(), 2);

    // Toggling `with_inline_components(false)` skips harvesting completely.
    let no_inline = read_str_with(
        "af3.cif",
        cif,
        StructureFormat::Mmcif,
        &ReadOptions::full().with_inline_components(false),
    )
    .unwrap();
    assert!(no_inline.inline_components.is_empty());
}

#[test]
fn harvests_multi_block_phenix_style_restraint_mmcif() {
    let cif = "\
data_refined_model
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
HETATM 1 C \"C1'\" . DRG A 1 . ? 0.0 0.0 0.0 1.0 20.0 1 A 1
HETATM 2 O \"O4'\" . DRG A 1 . ? 1.4 0.0 0.0 1.0 20.0 1 A 1
data_comp_DRG
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
DRG \"C1'\" C 0
DRG \"O4'\" O 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
DRG \"C1'\" \"O4'\" single
";

    let mut structure = read_str("phenix.cif", cif, StructureFormat::Mmcif).unwrap();
    assert_eq!(structure.inline_components.len(), 1);
    assert_eq!(structure.inline_components[0].0, "DRG");

    let report = structure.resolve_ccd_bonds(&CcdLibrary::new());
    assert_eq!(report.ccd_bonds_added, 1);
    assert!(report.missing_components.is_empty());
    assert_eq!(structure.bonds.len(), 1);
    assert_eq!(structure.bonds[0].order, BondOrder::Single);
    assert_eq!(structure.bonds[0].origin, BondOrigin::CcdTemplate);
}

#[test]
fn resolves_altloc_safe_bonds_and_deduplicates_explicit_connections() {
    let cif = "\
data_altloc_test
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
ATOM 1 C CA . CYS A 1 1 ? 0.0 0.0 0.0 1.0 15.0 1 A 1
ATOM 2 C CB A CYS A 1 1 ? 1.5 0.0 0.0 0.5 15.0 1 A 1
ATOM 3 S SG A CYS A 1 1 ? 3.0 0.0 0.0 0.5 15.0 1 A 1
ATOM 4 C CB B CYS A 1 1 ? 1.5 1.0 0.0 0.5 15.0 1 A 1
ATOM 5 S SG B CYS A 1 1 ? 3.0 1.0 0.0 0.5 15.0 1 A 1
ATOM 6 S SG . CYS A 1 2 ? 5.0 0.0 0.0 1.0 15.0 2 A 1
HETATM 7 ZN ZN . ZN B 2 . ? 7.0 0.0 0.0 1.0 15.0 10 B 1
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_label_alt_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_label_alt_id
_struct_conn.ptnr2_symmetry
_struct_conn.pdbx_value_order
dis1 disulf A 1 SG A 1_555 A 2 SG . 1_555 SING
dup1 covale A 1 CA . 1_555 A 1 CB A 1_555 ?
sym1 disulf A 2 SG . 1_555 A 2 SG . 2_555 SING
met1 metalc A 2 SG . 1_555 B . ZN . 1_555 ?
";
    let ccd = "\
data_CYS
_chem_comp.id CYS
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
CYS CA C 0
CYS CB C 0
CYS SG S 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
CYS CA CB SING
CYS CB SG SING
data_ZN
_chem_comp.id ZN
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
ZN ZN ZN 2
";
    let mut lib = CcdLibrary::new();
    lib.add_bytes("mini.cif", ccd.as_bytes()).unwrap();

    let mut structure = read_str("altloc.cif", cif, StructureFormat::Mmcif).unwrap();
    let report = structure.resolve_ccd_bonds(&lib);

    // Intra-residue CCD bonds in CYS 1:
    //   CA(0)-CB_A(1), CA(0)-CB_B(3), CB_A(1)-SG_A(2), CB_B(3)-SG_B(4) => 4 bonds.
    //   NEVER CB_A(1)-SG_B(4) or CB_B(3)-SG_A(2)!
    // Explicit connections:
    //   dis1: SG_A(2)-SG2(5) => 1 new intra-ASU explicit bond
    //   dup1: CA(0)-CB_A(1) => deduplicated against CCD template (0 new)
    //   sym1: SG2(5)-SG2(5) [2_555] => 1 new periodic cross-symmetry bond
    //   met1: metal coordination => non-covalent, excluded
    assert_eq!(report.ccd_bonds_added, 4);
    assert_eq!(report.explicit_bonds_added, 1);
    assert_eq!(report.cross_symmetry_bonds_added, 1);
    assert!(report.missing_components.is_empty());
    assert_eq!(structure.bonds.len(), 6);

    let has_intra = |a: u32, b: u32| {
        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
        structure.bonds.iter().any(|bond| bond.is_intra_asu() && bond.a.0 == lo && bond.b.0 == hi)
    };
    assert!(has_intra(0, 1)); // CA - CB(A)
    assert!(has_intra(0, 3)); // CA - CB(B)
    assert!(has_intra(1, 2)); // CB(A) - SG(A)
    assert!(has_intra(3, 4)); // CB(B) - SG(B)
    assert!(!has_intra(1, 4)); // cross-altloc forbidden
    assert!(!has_intra(3, 2)); // cross-altloc forbidden
    assert!(has_intra(2, 5)); // explicit disulfide
    assert!(structure.bonds.iter().any(|bond| {
        !bond.is_intra_asu()
            && bond.a.0 == 5
            && bond.b.0 == 5
            && bond.sym_b == smorgasprot_structure::SymmetryCode::parse("2_555").unwrap()
    }));

    // Intra-ASU explicit only mode skips cross-symmetry connections.
    let intra_only = structure.resolve_ccd_bonds_with(
        &lib,
        &BondResolveOptions::default().with_cross_symmetry_connections(false),
    );
    assert_eq!(intra_only.ccd_bonds_added, 4);
    assert_eq!(intra_only.explicit_bonds_added, 1);
    assert_eq!(intra_only.cross_symmetry_bonds_added, 0);
    assert_eq!(structure.bonds.len(), 5);

    // CCD-only mode skips all explicit connections.
    let ccd_only_report = structure.resolve_ccd_bonds_with(&lib, &BondResolveOptions::ccd_only());
    assert_eq!(ccd_only_report.ccd_bonds_added, 4);
    assert_eq!(ccd_only_report.explicit_bonds_added, 0);
    assert_eq!(ccd_only_report.cross_symmetry_bonds_added, 0);
    assert_eq!(structure.bonds.len(), 4);
}

#[test]
fn resolves_1trz_bonds_with_bundled_ccd_subset() {
    let cif_path = workspace_file("examples/1TRZ.cif");
    let subset_path = workspace_file("assets/ccd/subset.cif.gz");
    if !cif_path.exists() || !subset_path.exists() {
        return;
    }

    let mut structure = read_file(&cif_path).expect("1TRZ.cif reads");
    // Standard PDB mmCIF has only `_chem_comp` summaries, so no inline components are harvested.
    assert!(structure.inline_components.is_empty());

    let mut lib = CcdLibrary::new();
    lib.add_file(&subset_path).expect("bundled CCD subset loads");

    let report = structure.resolve_ccd_bonds(&lib);
    // 1TRZ has 102 amino acids (~780+ intra-residue heavy-atom bonds) + 6 intra-ASU disulfides.
    assert!(
        report.ccd_bonds_added > 700,
        "expected >700 intra-residue CCD bonds in 1TRZ, got {}",
        report.ccd_bonds_added
    );
    assert!(
        report.explicit_bonds_added >= 6,
        "expected >=6 explicit disulfide bonds in 1TRZ, got {}",
        report.explicit_bonds_added
    );
    assert_eq!(structure.bonds.len(), report.ccd_bonds_added + report.explicit_bonds_added);
    // Every standard amino acid, HOH, ZN, and CL is in the bundled subset; only phenol (`IPH`)
    // might be absent from the small bundled subset.
    for missing in &report.missing_components {
        assert_eq!(missing.as_str(), "IPH", "unexpected missing component in 1TRZ: {missing}");
    }
}
