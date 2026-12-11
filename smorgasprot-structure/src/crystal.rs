//! Crystallographic unit cells, space-group symmetry algebra, and biological assemblies.
//!
//! ## Summary
//! Defines the foundational mathematical types for crystallographic structures: [`UnitCell`]
//! (with orthogonalization/fractionalization matrices), exact rational [`SymOp`]s, PDB
//! [`SymmetryCode`]s (e.g. `1_555`, `3_655`), [`SpaceGroup`], [`CrystalInfo`], and biological
//! assembly metadata ([`AssemblyDef`], [`AssemblyGen`], [`StructOper`]).
//!
//! ## Considerations
//! - **Exact rational symmetry operators**: Storing rotations as integer `i8` $3 \times 3$
//!   matrices and translations in twelfths (`[i8; 3] / 12`) handles all crystallographic 2-, 3-,
//!   4-, and 6-fold screw/glide translations (1/2, 1/3, 1/4, 1/6, 2/3, 3/4, 5/6) with zero
//!   floating-point drift under operator composition.
//! - **Special positions**: Atoms lying on crystallographic rotation axes (such as the Zn²⁺ ions
//!   in `examples/1TRZ.cif` on the 3-fold axis of `H 3` with `occupancy = 0.33`) must be
//!   collapsed by site symmetry during expansion rather than duplicated as clashing atoms, while
//!   partially occupied asymmetric ligands straddling an axis must be flagged as symmetry-related
//!   disorder.
//!
//! ## References
//! - Hahn, T. (Ed.) (2005). International Tables for Crystallography, Volume A: Space-Group
//!   Symmetry. https://doi.org/10.1107/97809553602060000100
//! - Wojdyr, M. (2022). GEMMI: A library for structural biology.
//!   https://doi.org/10.21105/joss.04200
//!
//! ## TODO
//! - Populate the complete 230 space-group / ~530 Hermann–Mauguin & Hall setting table.
//! - Implement `SymmetryCode::parse` (`n_ijk` / `nijk`) and `SymOp::compose` / `SymOp::apply`.
//! - Implement special-position detection (`detect_special_positions`) and multiplicity calculation.
//! - Implement `expand_unit_cell`, `expand_assembly` (with `_pdbx_struct_assembly_gen` operator
//!   expression parser and cross-symmetry `DepositedConnection` rewriting), and periodic
//!   `NeighborSearch`.

use glam::{DMat3, DMat4, DVec3};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::model::{AtomIdx, ChainName, Structure};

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
}

/// Exact rational crystallographic symmetry operation in fractional coordinates:
/// `x' = rot * x + trans_twelfths / 12`.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct SymOp {
    /// Integer 3×3 rotation matrix (row-major).
    pub rot: [[i8; 3]; 3],
    /// Fractional translation vector in units of 1/12.
    pub trans_twelfths: [i8; 3],
}

impl SymOp {
    /// The identity symmetry operation `(x, y, z)`.
    pub const IDENTITY: Self = Self {
        rot: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        trans_twelfths: [0, 0, 0],
    };
}

/// PDB/mmCIF crystallographic symmetry partner code (`n_ijk`, e.g. `1_555` = identity).
///
/// `op_index` is 1-based into the space group's symmetry-operator list; `cell_shift` is
/// `[i - 5, j - 5, k - 5]` in unit-cell translations.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct SymmetryCode {
    /// 1-based symmetry operator index (`1` = identity).
    pub op_index: u16,
    /// Unit-cell lattice shift `(Δa, Δb, Δc)` relative to `555`.
    pub cell_shift: [i8; 3],
}

impl SymmetryCode {
    /// Identity symmetry code (`1_555`: operator 1, zero lattice shift).
    pub const IDENTITY: Self = Self { op_index: 1, cell_shift: [0, 0, 0] };

    /// Returns true if this code is the ASU identity (`1_555`).
    #[inline]
    pub const fn is_identity(self) -> bool {
        self.op_index == 1 && self.cell_shift[0] == 0 && self.cell_shift[1] == 0 && self.cell_shift[2] == 0
    }
}

impl Default for SymmetryCode {
    fn default() -> Self {
        Self::IDENTITY
    }
}

/// Space group metadata (placeholder for the full 230-group / ~530-setting table).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SpaceGroup {
    /// Hermann–Mauguin symbol as deposited (e.g. `"H 3"`, `"P 21 21 21"`).
    pub hm_symbol: String,
    /// International Tables space-group number (`1..=230`), if resolved.
    pub it_number: Option<u16>,
    /// Hall symbol, if resolved.
    pub hall_symbol: Option<String>,
}

/// Crystallographic metadata attached to a [`Structure`].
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

/// Placeholder: expands the asymmetric unit of `structure` into a full unit cell, collapsing
/// special-position atoms and rewriting cross-symmetry connections.
pub fn expand_unit_cell(_structure: &Structure) -> crate::error::Result<Structure> {
    Err(crate::error::StructureError::Unsupported {
        feature: "unit cell expansion and special-position resolution are planned for Phase 3"
            .to_owned(),
    })
}

/// Placeholder: reconstructs the biological assembly identified by `assembly_id`.
pub fn expand_assembly(
    _structure: &Structure,
    _assembly_id: &str,
) -> crate::error::Result<Structure> {
    Err(crate::error::StructureError::Unsupported {
        feature: "biological assembly expansion and cross-symmetry bond rewriting are planned for Phase 3"
            .to_owned(),
    })
}
