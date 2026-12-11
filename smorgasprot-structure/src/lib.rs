//! Opinion-free, high-performance 3D chemical and macromolecular structure I/O, data model, and
//! crystallography.
//!
//! ## Summary
//! Provides a dense-indexed, multi-frame [`Structure`] representation ([`model`]), multi-format
//! readers and writers ([`io`]), crystallographic unit cells, symmetry operators, and assembly
//! metadata ([`crystal`]), pure geometric/topological editing ([`edit`]), and optional wwPDB
//! Chemical Component Dictionary structures ([`ccd`], behind `feature = "ccd"`).
//!
//! ## Considerations
//! See `DESIGN.md` for the full architectural boundary between objective structural data (owned by
//! this crate) and opinionated chemical/biophysical interpretation (owned by downstream crates
//! such as `smorgasprot-core`).

#[cfg(feature = "ccd")]
pub mod ccd;
pub mod crystal;
pub mod edit;
pub mod element;
pub mod io;
pub mod model;

pub use crystal::{
    AssemblyDef, AssemblyGen, CrystalInfo, SpaceGroup, SpecialPosition, StructOper, SymOp,
    SymmetryCode, UnitCell,
};
pub use element::Element;
pub use io::{StructureFormat, decode_text, read_bytes, read_file, read_str};
pub use model::{
    Atom, AtomIdx, BfactorKind, Bond, BondOrder, BondOrigin, Chain, ChainIdx, ChainName,
    ConnectionKind, DepositedConnection, DepositedSecStruct, DepositedSecStructKind, EntityIdx,
    EntityKind, EntityRecord, Frame, FrameIdx, HelixClass, Residue, ResidueIdx, Structure,
};

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;

    fn assert_1trz_invariants(file: &str, s: &Structure) {
        assert_eq!(s.name, "1TRZ");
        assert_eq!(s.frames.len(), 1, "{file}");
        assert!(!s.atoms.is_empty(), "{file}");
        assert_eq!(s.frames[0].coords.len(), s.atoms.len(), "{file}");
        assert_eq!(s.frames[0].b_factors.len(), s.atoms.len(), "{file}");
        assert_eq!(s.frames[0].occupancies.len(), s.atoms.len(), "{file}");

        // 1TRZ contains Zn2+ ions on the crystallographic 3-fold axis with ~0.33 occupancy.
        let zn_occupancies: Vec<f32> = s
            .atoms
            .iter()
            .filter(|a| a.element == Element::Zn)
            .map(|a| s.frames[0].occupancies[a.idx.0 as usize])
            .collect();
        assert!(!zn_occupancies.is_empty(), "{file}: expected Zn ions");
        assert!(
            zn_occupancies.iter().all(|&occ| (occ - 0.33).abs() < 0.05),
            "{file}: expected ~0.33 occupancy on 3-fold axis, got {zn_occupancies:?}"
        );

        // Crystallographic unit cell for H 3 insulin hexamer (a = b ≈ 80.5 Å, c ≈ 37.7 Å, γ = 120°).
        let uc = s
            .crystal
            .as_ref()
            .and_then(|c| c.unit_cell)
            .expect("1TRZ should carry a unit cell");
        assert!((uc.a - 80.5).abs() < 1.0, "{file}: a={}", uc.a);
        assert!((uc.c - 37.7).abs() < 1.0, "{file}: c={}", uc.c);
        assert!((uc.gamma_deg - 120.0).abs() < 0.1, "{file}: gamma={}", uc.gamma_deg);

        // Deposited secondary structure should be populated natively.
        assert!(!s.deposited_sec_struct.is_empty(), "{file}: expected deposited SS");
    }

    #[test]
    fn loads_1trz_cif_example() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
        let s = read_file(root.join("1TRZ.cif")).expect("1TRZ.cif");
        assert_1trz_invariants("1TRZ.cif", &s);
    }

    #[test]
    #[ignore = "temporary pdbtbx-backend panics on PDB CRYST1 space group \"H 3\"; enable once native PDB parser lands"]
    fn loads_1trz_pdb_example() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
        let s = read_file(root.join("1TRZ.pdb")).expect("1TRZ.pdb");
        assert_1trz_invariants("1TRZ.pdb", &s);
    }

    #[test]
    fn unit_cell_orth_round_trip() {
        // Hexagonal H 3 cell (1TRZ).
        let uc = UnitCell::new(80.5, 80.5, 37.7, 90.0, 90.0, 120.0);
        let f2c = uc.frac_to_cart_matrix();
        let c2f = uc.cart_to_frac_matrix();
        let frac = glam::DVec3::new(0.25, 0.5, 0.125);
        let round_trip = c2f * (f2c * frac);
        assert!((round_trip - frac).length() < 1e-12);
    }
}
