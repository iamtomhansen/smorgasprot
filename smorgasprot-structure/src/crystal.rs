//! Crystallographic unit cells, space-group symmetry algebra, and biological assemblies.
//!
//! ## Summary
//! Provides the full crystallographic engine across three submodules:
//! - [`symop`]: exact rational [`SymOp`] algebra (`rot: [[i8; 3]; 3]` + `trans_twelfths: [i8; 3]`),
//!   crystallographic triplet parsing/formatting, Cartesian `DMat4` conversion, and PDB/mmCIF
//!   [`SymmetryCode`]s (`1_555`, `3_655`).
//! - [`space_group`]: generative Hall symbol parser ([`parse_hall_symbol`]) plus a compact table
//!   covering all 230 International Tables space groups and common Hermann–Mauguin / PDB settings
//!   ([`SpaceGroup`], [`SpaceGroupEntry`], [`CrystalSystem`]).
//! - [`expand`]: special-position detection ([`detect_special_positions`]), biological assembly
//!   reconstruction ([`expand_assembly`] / [`expand_assembly_with`]), unit-cell expansion
//!   ([`expand_unit_cell`] / [`expand_unit_cell_with`]), and an opt-in read-only view of
//!   cross-symmetry bond/connection partners ([`symmetry_partners`], [`SymmetryPartner`]).
//!
//! ## Considerations
//! - **Exact rational symmetry operators**: Storing rotations as integer `i8` 3 × 3 matrices and
//!   translations in twelfths (`[i8; 3] / 12`) handles all crystallographic 2-, 3-, 4-, and 6-fold
//!   screw/glide translations (`1/2`, `1/3`, `1/4`, `1/6`, `2/3`, `3/4`, `5/6`) with zero
//!   floating-point drift under composition and inversion.
//! - **Generative space groups**: Hall notation generates the exact closed group of operators
//!   algorithmically in ~200 lines of code, keeping the crate free of multi-megabyte hardcoded
//!   matrix tables while supporting both Hermann–Mauguin and arbitrary Hall settings.
//! - **No dummy atoms in `Structure::atoms`**: Symmetry-crossing covalent bonds live directly on
//!   [`crate::model::Bond::sym_b`] (keeping ASU stoichiometry lossless), rewrite into concrete
//!   real-atom bonds on expansion, and can be inspected in ASU-only mode via [`symmetry_partners`].
//!
//! ## References
//! - Hahn, T. (Ed.) (2005). International Tables for Crystallography, Volume A: Space-Group
//!   Symmetry. https://doi.org/10.1107/97809553602060000100
//! - Hall, S. R. (1981). Space-group notation with an explicit origin. *Acta Cryst.* A37, 517–525.
//!   https://doi.org/10.1107/S0567739481001228
//! - Wojdyr, M. (2022). GEMMI: A library for structural biology.
//!   https://doi.org/10.21105/joss.04200
//!
//! ## TODO
//! - Add periodic/symmetry-aware spatial `NeighborSearch` for crystal contact analysis.

pub mod expand;
pub mod space_group;
pub mod symop;

use glam::{DMat3, DMat4, DVec3};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::model::{AtomIdx, ChainName};

pub use expand::{
    DEFAULT_SPECIAL_POSITION_TOLERANCE_A, ExpandOptions, SymmetryPartner, detect_special_positions,
    expand_assembly, expand_assembly_with, expand_unit_cell, expand_unit_cell_with,
    parse_oper_expression, symmetry_partners,
};
pub use space_group::{
    CrystalSystem, SPACE_GROUP_TABLE, SpaceGroup, SpaceGroupEntry, parse_hall_symbol,
};
pub use symop::{SymOp, SymmetryCode};

/// Crystallographic unit cell parameters in Ångströms and degrees.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct UnitCell {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub alpha_deg: f64,
    pub beta_deg: f64,
    pub gamma_deg: f64,
}

impl UnitCell {
    /// Creates a new unit cell from lengths (Å) and angles (degrees).
    pub const fn new(a: f64, b: f64, c: f64, alpha_deg: f64, beta_deg: f64, gamma_deg: f64) -> Self {
        Self { a, b, c, alpha_deg, beta_deg, gamma_deg }
    }

    /// Unit cell volume in Å³.
    pub fn volume_a3(&self) -> f64 {
        let (ca, cb, cg) = (
            self.alpha_deg.to_radians().cos(),
            self.beta_deg.to_radians().cos(),
            self.gamma_deg.to_radians().cos(),
        );
        let radicand = (1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg).max(0.0);
        self.a * self.b * self.c * radicand.sqrt()
    }

    /// Standard PDB/mmCIF fractional-to-Cartesian orthogonalization matrix (**a** along +X, **b** in
    /// the XY plane).
    pub fn frac_to_cart_matrix(&self) -> DMat3 {
        let alpha = self.alpha_deg.to_radians();
        let beta = self.beta_deg.to_radians();
        let gamma = self.gamma_deg.to_radians();
        let (ca, cb, cg, sg) = (alpha.cos(), beta.cos(), gamma.cos(), gamma.sin());
        let vol_factor = (1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg).max(0.0).sqrt();

        // Columns are the Cartesian images of unit basis vectors a, b, c.
        let col_a = DVec3::new(self.a, 0.0, 0.0);
        let col_b = DVec3::new(self.b * cg, self.b * sg, 0.0);
        let col_c = DVec3::new(
            self.c * cb,
            self.c * (ca - cb * cg) / sg,
            self.c * vol_factor / sg,
        );
        DMat3::from_cols(col_a, col_b, col_c)
    }

    /// Inverse of [`Self::frac_to_cart_matrix`]: Cartesian (Å) → fractional coordinates.
    pub fn cart_to_frac_matrix(&self) -> DMat3 {
        self.frac_to_cart_matrix().inverse()
    }

    /// Converts Cartesian coordinates `cart` (Å) into fractional coordinates.
    #[inline]
    pub fn to_fractional(&self, cart: DVec3) -> DVec3 {
        self.cart_to_frac_matrix() * cart
    }

    /// Converts fractional coordinates `frac` into Cartesian coordinates (Å).
    #[inline]
    pub fn to_cartesian(&self, frac: DVec3) -> DVec3 {
        self.frac_to_cart_matrix() * frac
    }
}

/// Crystallographic metadata attached to a [`crate::model::Structure`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq)]
pub struct CrystalInfo {
    pub unit_cell: Option<UnitCell>,
    pub space_group: Option<SpaceGroup>,
    /// Optional deposited `SCALE` transform (Cartesian → fractional override).
    pub scale: Option<DMat4>,
    /// Optional deposited `ORIGX` transform.
    pub origx: Option<DMat4>,
    /// Non-crystallographic symmetry operations (`_struct_ncs_oper` / `MTRIX`).
    pub ncs_ops: Vec<StructOper>,
}

/// A named Cartesian rigid-body operator from `_pdbx_struct_oper_list` or `REMARK 350` / `MTRIX`.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq)]
pub struct StructOper {
    pub id: String,
    pub matrix: DMat4,
    pub is_given: bool,
}

/// One generation rule inside an [`AssemblyDef`] (`_pdbx_struct_assembly_gen`).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AssemblyGen {
    /// Raw operator expression (e.g. `"1,2,3"` or `"(1-60)(61-88)"`).
    pub oper_expression: String,
    /// Chain IDs (`label_asym_id` in mmCIF, `auth_asym_id` in PDB `REMARK 350`).
    pub asym_ids: Vec<ChainName>,
}

/// Biological assembly definition (`_pdbx_struct_assembly` + `_pdbx_struct_assembly_gen`).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq)]
pub struct AssemblyDef {
    pub id: String,
    pub details: Option<String>,
    pub generators: Vec<AssemblyGen>,
    pub operators: Vec<StructOper>,
}

/// Site-symmetry summary for an atom lying on (or clashing across) a crystallographic symmetry
/// element.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq)]
pub struct SpecialPosition {
    pub atom: AtomIdx,
    /// Number of symmetry operations mapping this atom onto itself (`1` = general position).
    pub multiplicity: u8,
    /// True if the atom sits on the symmetry element (should collapse on expansion); false if it
    /// clashes with its symmetry mate as partial-occupancy symmetry disorder.
    pub is_collapsed: bool,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unit_cell_orth_round_trip() {
        // Hexagonal H 3 cell (1TRZ).
        let uc = UnitCell::new(80.638, 80.638, 37.782, 90.0, 90.0, 120.0);
        let frac = DVec3::new(0.25, 0.5, 0.125);
        let round_trip = uc.to_fractional(uc.to_cartesian(frac));
        assert!((round_trip - frac).length() < 1e-12);
    }
}
