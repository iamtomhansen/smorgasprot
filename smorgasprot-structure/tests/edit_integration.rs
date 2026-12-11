//! Integration tests for structure modification, scene composition, Kabsch superimposition, and
//! ring/plane orientation on `1TRZ.cif`.

use std::path::Path;

use glam::{DQuat, DVec3};
use smorgasprot_structure::{AtomIdx, FrameIdx, Structure, edit, read_file};

fn crate_example(rel: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("examples").join(rel)
}

fn verify_structure_invariants(s: &Structure) {
    for (ci, chain) in s.chains.iter().enumerate() {
        assert_eq!(chain.idx.0 as usize, ci);
        assert!(chain.residue_range.0 < chain.residue_range.1);
        for ri in chain.residue_range.0..chain.residue_range.1 {
            let res = &s.residues[ri as usize];
            assert_eq!(res.idx.0, ri);
            assert_eq!(res.chain_idx, chain.idx);
            assert!(res.atom_range.0 < res.atom_range.1);
            for ai in res.atom_range.0..res.atom_range.1 {
                let atom = &s.atoms[ai as usize];
                assert_eq!(atom.idx.0, ai);
                assert_eq!(atom.residue_idx, res.idx);
                assert_eq!(atom.chain_idx, chain.idx);
            }
        }
    }
    for frame in &s.frames {
        assert_eq!(frame.coords.len(), s.atoms.len());
        assert_eq!(frame.b_factors.len(), s.atoms.len());
        assert_eq!(frame.occupancies.len(), s.atoms.len());
    }
    for bond in &s.bonds {
        assert!((bond.a.0 as usize) < s.atoms.len());
        assert!((bond.b.0 as usize) < s.atoms.len());
    }
    for conn in &s.deposited_connections {
        assert!((conn.a.0 as usize) < s.atoms.len());
        assert!((conn.b.0 as usize) < s.atoms.len());
    }
}

#[test]
fn strip_solvent_superimpose_and_compose_docking_scene_on_1trz() {
    let mut full = read_file(crate_example("1TRZ.cif")).expect("1TRZ.cif reads");

    // 1. Strip solvent (HOH) in-place and verify all indices & connections remain valid.
    let before = full.atoms.len();
    edit::retain_atoms(&mut full, |_a, res, _c| res.comp_id != "HOH");
    verify_structure_invariants(&full);
    assert!(full.atoms.len() < before);
    assert!(full.residues.iter().all(|r| r.comp_id != "HOH"));

    // 2. Extract insulin chain A and verify exact Kabsch superimposition after an arbitrary pose.
    let chain_a = edit::extract_atoms(&full, |_a, _r, c| {
        c.label_asym_id.as_deref() == Some("A")
    });
    verify_structure_invariants(&chain_a);

    let mut moved_a = chain_a.clone();
    let pivot = edit::center_of_geometry(&moved_a, FrameIdx(0), moved_a.atoms.iter().map(|a| a.idx))
        .unwrap();
    edit::rotate(
        &mut moved_a,
        FrameIdx(0),
        pivot,
        DQuat::from_euler(glam::EulerRot::XYZ, 1.3, -0.8, 2.4),
    );
    edit::translate(&mut moved_a, FrameIdx(0), DVec3::new(45.0, -20.0, 12.0));

    let ca_indices: Vec<AtomIdx> =
        chain_a.atoms.iter().filter(|a| a.name == "CA").map(|a| a.idx).collect();
    assert_eq!(ca_indices.len(), 21);

    let alignment = edit::superimpose_atoms(
        &mut moved_a,
        FrameIdx(0),
        &ca_indices,
        &chain_a,
        FrameIdx(0),
        &ca_indices,
        None,
    )
    .unwrap();
    assert!(alignment.rmsd_a < 1e-11, "exact self-superposition RMSD = {}", alignment.rmsd_a);

    // 3. Superimpose biological insulin chain C onto chain A (real structural alignment).
    let mut chain_c = edit::extract_atoms(&full, |_a, _r, c| {
        c.label_asym_id.as_deref() == Some("C")
    });
    let ca_c: Vec<AtomIdx> =
        chain_c.atoms.iter().filter(|a| a.name == "CA").map(|a| a.idx).collect();
    assert_eq!(ca_c.len(), 21);
    let cross_align = edit::superimpose_atoms(
        &mut chain_c,
        FrameIdx(0),
        &ca_c,
        &chain_a,
        FrameIdx(0),
        &ca_indices,
        None,
    )
    .unwrap();
    assert!(
        cross_align.rmsd_a < 2.0,
        "insulin A vs C chain Cα RMSD should be < 2.0 Å, got {:.3} Å",
        cross_align.rmsd_a
    );

    // 4. Docking scene setup: extract a real PHE aromatic ring from chain B, merge it into a
    //    scene with chain A, orient the PHE ring coplanar with Tyr A:14's aromatic ring
    //    (`CG`, `CD1`, `CE1`), then offset +3.5 Å along the ring normal for a π–π stacking pose!
    let phe_b = edit::extract_atoms(&full, |_a, res, c| {
        c.label_asym_id.as_deref() == Some("B") && res.comp_id == "PHE" && res.auth_seq_id == 24
    });
    assert_eq!(phe_b.residues.len(), 1);
    verify_structure_invariants(&phe_b);

    let mut scene = chain_a.clone();
    let merged = edit::merge(&mut scene, &phe_b).unwrap();
    verify_structure_invariants(&scene);

    let find_atom = |comp: &str, name: &str| -> AtomIdx {
        scene
            .atoms
            .iter()
            .find(|a| scene.residue(a.residue_idx).comp_id == comp && a.name == name)
            .unwrap()
            .idx
    };
    let tyr_ring = [
        scene.position(FrameIdx(0), find_atom("TYR", "CG")),
        scene.position(FrameIdx(0), find_atom("TYR", "CD1")),
        scene.position(FrameIdx(0), find_atom("TYR", "CE1")),
    ];
    let phe_cg = find_atom("PHE", "CG");
    let phe_cd1 = find_atom("PHE", "CD1");
    let phe_ce1 = find_atom("PHE", "CE1");
    let phe_ring = [
        scene.position(FrameIdx(0), phe_cg),
        scene.position(FrameIdx(0), phe_cd1),
        scene.position(FrameIdx(0), phe_ce1),
    ];

    // Snap PHE ring coplanar with Tyr ring using PHE CG as pivot, then offset 3.5 Å along normal.
    let coplanar = edit::make_coplanar_transform(phe_ring, tyr_ring, phe_ring[0], true).unwrap();
    let lig_atoms: Vec<AtomIdx> = merged.atom_indices().collect();
    edit::transform_atoms(&mut scene, FrameIdx(0), lig_atoms.iter().copied(), coplanar);

    let tyr_normal = edit::plane_normal(tyr_ring[0], tyr_ring[1], tyr_ring[2]).unwrap();
    for idx in [phe_cg, phe_cd1, phe_ce1] {
        let p = scene.position(FrameIdx(0), idx);
        assert!((p - tyr_ring[0]).dot(tyr_normal).abs() < 1e-11, "PHE ring must be coplanar");
    }

    // Offset PHE 3.5 Å along Tyr ring normal without disturbing chain A.
    edit::translate_atoms(&mut scene, FrameIdx(0), lig_atoms, tyr_normal * 3.5);
    for idx in [phe_cg, phe_cd1, phe_ce1] {
        let p = scene.position(FrameIdx(0), idx);
        assert!(((p - tyr_ring[0]).dot(tyr_normal) - 3.5).abs() < 1e-11);
    }
}
