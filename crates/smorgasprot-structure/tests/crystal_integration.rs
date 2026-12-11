//! Real-world crystallographic integration tests against `1TRZ.cif` (`H 3`), `7XE6.cif.gz`
//! (`P 32 2 1`), `3ERZ.cif` (`P 4 21 2`), and workspace mmCIF examples.

use std::path::Path;

use smorgasprot_structure::crystal::DEFAULT_SPECIAL_POSITION_TOLERANCE_A;
use smorgasprot_structure::{
    ConnectionKind, CrystalSystem, Element, detect_special_positions, expand_assembly,
    expand_unit_cell, read_file, symmetry_partners,
};

fn crate_example(rel: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("examples").join(rel)
}

fn workspace_file(rel: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..").join(rel)
}

#[test]
fn special_positions_and_hexamer_assembly_on_1trz() {
    let structure = read_file(crate_example("1TRZ.cif")).expect("1TRZ.cif reads");
    let sg = structure.crystal.as_ref().unwrap().space_group.as_ref().unwrap();
    assert_eq!(sg.crystal_system(), Some(CrystalSystem::Trigonal));
    assert!(sg.is_sohncke().unwrap());
    assert_eq!(sg.operations().unwrap().len(), 9);

    // 1. Both Zn²⁺ ions sit directly on the 3-fold axis of `H 3` (multiplicity == 3).
    let specials =
        detect_special_positions(&structure, DEFAULT_SPECIAL_POSITION_TOLERANCE_A).unwrap();
    let special_zns: Vec<_> = specials
        .iter()
        .filter(|sp| structure.atom(sp.atom).element == Element::Zn)
        .collect();
    assert_eq!(special_zns.len(), 2, "1TRZ has 2 Zn ions on the 3-fold axis");
    for zn in &special_zns {
        assert_eq!(zn.multiplicity, 3);
        assert!(zn.is_collapsed);
    }

    // 2. Opt-in symmetry_partners reports the 2_555 and 3_555 HIS NE2 ↔ ZN contacts at ~2.022 Å.
    let partners = symmetry_partners(&structure).unwrap();
    let his_zn_partners: Vec<_> = partners
        .iter()
        .filter(|p| {
            p.kind == ConnectionKind::MetalCoordination
                && structure.atom(p.anchor).element == Element::Zn
                && structure.atom(p.partner_source).name == "NE2"
        })
        .collect();
    assert_eq!(his_zn_partners.len(), 4, "2 Zn ions × 2 symmetry-mate His NE2 ligands each");
    for p in &his_zn_partners {
        assert!(
            (p.distance_a - 2.03).abs() < 0.03,
            "unexpected Zn–His NE2 distance: {:.3} Å",
            p.distance_a
        );
    }

    // 3. Expanding Assembly 3 (insulin hexamer) collapses each 3-fold Zn ion to 1 real atom
    //    (2 Zn total, NOT 6!), restores occupancy from 0.33 → ~0.99, and rewrites all 3
    //    His NE2 ↔ Zn coordination links per Zn into concrete intra-assembly `1_555 ↔ 1_555` links!
    let hexamer = expand_assembly(&structure, "3").expect("1TRZ assembly 3 expands");
    let hex_zns: Vec<_> =
        hexamer.atoms.iter().filter(|a| a.element == Element::Zn).collect();
    assert_eq!(hex_zns.len(), 2, "special-position Zn ions must collapse to 2 in hexamer");
    let frame0 = hexamer.first_frame().unwrap();
    for zn in &hex_zns {
        let occ = frame0.occupancies[zn.idx.0 as usize];
        assert!(occ > 0.95, "collapsed Zn occupancy should restore to ~1.0, got {occ}");

        // Each collapsed Zn must now be coordinated by 3 distinct real HIS NE2 atoms at ~2.02–2.05 Å.
        let ne2_links: Vec<_> = hexamer
            .deposited_connections
            .iter()
            .filter(|c| {
                c.kind == ConnectionKind::MetalCoordination
                    && c.sym_a.is_identity()
                    && c.sym_b.is_identity()
                    && ((c.a == zn.idx && hexamer.atom(c.b).name == "NE2")
                        || (c.b == zn.idx && hexamer.atom(c.a).name == "NE2"))
            })
            .collect();
        assert_eq!(ne2_links.len(), 3, "each Zn in hexamer must coordinate 3 real His NE2 atoms");
        for link in ne2_links {
            let d = (frame0.coords[link.a.0 as usize] - frame0.coords[link.b.0 as usize]).length();
            assert!((d - 2.03).abs() < 0.03, "rewritten Zn–His distance = {d:.3} Å");
        }
    }

    // 4. Full unit-cell expansion (9 ops of H 3): 2 Zn × (9 / 3) = 6 collapsed Zn atoms.
    let cell = expand_unit_cell(&structure).expect("1TRZ unit cell expands");
    let cell_zn_count = cell.atoms.iter().filter(|a| a.element == Element::Zn).count();
    assert_eq!(cell_zn_count, 6);
}

#[test]
fn inter_asu_disulfides_and_unit_cell_expansion_on_7xe6() {
    #[cfg_attr(not(feature = "ccd"), allow(unused_mut))]
    let mut structure = read_file(crate_example("7XE6.cif.gz")).expect("7XE6.cif.gz reads");
    let sg = structure.crystal.as_ref().unwrap().space_group.as_ref().unwrap();
    assert_eq!(sg.it_number, Some(154));
    assert_eq!(sg.operations().unwrap().len(), 6);

    // 1. Opt-in symmetry_partners reproduces BOTH inter-ASU disulfide distances to 0.005 Å!
    let partners = symmetry_partners(&structure).unwrap();
    let disulfides: Vec<_> =
        partners.iter().filter(|p| p.kind == ConnectionKind::Disulfide).collect();
    assert_eq!(disulfides.len(), 2, "7XE6 has 2 inter-ASU disulfide bridges");

    let mut dists: Vec<f64> = disulfides.iter().map(|p| p.distance_a).collect();
    dists.sort_by(f64::total_cmp);
    assert!((dists[0] - 2.017).abs() < 0.005, "expected 2.017 Å, got {:.3} Å", dists[0]);
    assert!((dists[1] - 2.048).abs() < 0.005, "expected 2.048 Å, got {:.3} Å", dists[1]);

    // 2. Resolving CCD bonds promotes both inter-ASU disulfides as periodic bonds on `Bond::sym_b`
    //    WITHOUT injecting any dummy atoms into `structure.atoms`.
    #[cfg(feature = "ccd")]
    {
        let subset_path = workspace_file("assets/ccd/subset.cif.gz");
        if subset_path.exists() {
            let orig_atom_count = structure.atoms.len();
            let mut lib = smorgasprot_structure::CcdLibrary::new();
            lib.add_file(&subset_path).unwrap();
            let report = structure.resolve_ccd_bonds(&lib);
            assert_eq!(structure.atoms.len(), orig_atom_count, "no dummy atoms injected");
            assert_eq!(report.cross_symmetry_bonds_added, 2);
            let periodic_bonds: Vec<_> =
                structure.bonds.iter().filter(|b| !b.is_intra_asu()).collect();
            assert_eq!(periodic_bonds.len(), 2);
        }
    }

    // 3. Expanding the P 32 2 1 unit cell produces 6 monomers and rewrites the intra-unit-cell
    //    5_555 disulfide (CYS 68 SG ↔ CYS 93 SG) into real 1_555 ↔ 1_555 bonds at 2.017 Å!
    let unit_cell = expand_unit_cell(&structure).expect("7XE6 unit cell expands");
    assert_eq!(unit_cell.atoms.len(), structure.atoms.len() * 6);
    let frame0 = unit_cell.first_frame().unwrap();
    let rewritten_disulf: Vec<_> = unit_cell
        .deposited_connections
        .iter()
        .filter(|c| c.kind == ConnectionKind::Disulfide && c.sym_a.is_identity() && c.sym_b.is_identity())
        .collect();
    assert!(
        !rewritten_disulf.is_empty(),
        "expected 5_555 inter-ASU disulfides to rewrite into real intra-unit-cell connections"
    );
    for conn in rewritten_disulf {
        let d = (frame0.coords[conn.a.0 as usize] - frame0.coords[conn.b.0 as usize]).length();
        assert!((d - 2.017).abs() < 0.005, "rewritten disulfide distance = {d:.3} Å");
    }
}

#[test]
fn dual_24mer_assemblies_on_3erz() {
    let structure = read_file(crate_example("3ERZ.cif")).expect("3ERZ.cif reads");
    assert_eq!(structure.assemblies.len(), 2);

    let asm1 = expand_assembly(&structure, "1").expect("3ERZ assembly 1 expands");
    let asm2 = expand_assembly(&structure, "2").expect("3ERZ assembly 2 expands");

    // Each assembly takes 6 protein chains × 4 symmetry ops = 24 protein chains (each with >100 residues).
    let protein_chains = |s: &smorgasprot_structure::Structure| {
        s.chains.iter().filter(|c| (c.residue_range.1 - c.residue_range.0) > 100).count()
    };
    assert_eq!(protein_chains(&asm1), 24);
    assert_eq!(protein_chains(&asm2), 24);
}

#[test]
fn resolves_space_groups_of_all_workspace_examples() {
    for rel in [
        "examples/3HS4.cif.gz",
        "examples/3OTJ.cif.gz",
        "examples/3SGJ.cif.gz",
        "examples/4KE2.cif.gz",
        "examples/4MLI.cif.gz",
    ] {
        let path = workspace_file(rel);
        if !path.exists() {
            continue;
        }
        let s = read_file(&path).expect(rel);
        let sg = s.crystal.as_ref().unwrap().space_group.as_ref().unwrap();
        let ops = sg.operations().expect(rel);
        assert!(!ops.is_empty(), "{rel}");
        assert!(sg.is_sohncke().unwrap(), "{rel} should be a chiral protein space group");
    }
}
