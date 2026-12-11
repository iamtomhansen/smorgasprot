//! wwPDB Chemical Component Dictionary (CCD) data structures (`feature = "ccd"`).
//!
//! ## Summary
//! Defines opinion-free, pure-data representations of wwPDB Chemical Component Dictionary entries
//! ([`ComponentId`], [`ChemComp`], [`ChemCompAtom`], [`ChemCompBond`]).
//!
//! ## Considerations
//! - **No network or storage policy**: This crate never fetches definitions over the network or
//!   chooses filesystem paths. Callers provide bytes, files, or pack paths so WASM builds and
//!   reproducible sessions work identically to native builds.
//! - **Migration status**: `CcdLibrary`, `CcdBlocks`, and `CcdPack` currently remain in
//!   `smorgasprot-core::chemistry::ccd` while block parsing still delegates to
//!   `chematic::mol::parse_ccd_component`. Now that [`crate::io::mmcif::document`] is in place,
//!   Step 4 will wire [`parse_chem_comp`] onto it and migrate `CcdLibrary`, `CcdBlocks`, and
//!   `CcdPack` here with zero `chematic` dependency.
//!
//! ## References
//! - Westbrook, J. D. et al. (2015). The chemical component dictionary: complete descriptions of
//!   constituent molecules in experimentally determined 3D macromolecules in the Protein Data
//!   Bank. https://doi.org/10.1093/bioinformatics/btu789
//!
//! ## TODO
//! - Implement [`parse_chem_comp`] on top of [`crate::io::mmcif::document::CifDocument`].
//! - Migrate `CcdLibrary`, `CcdBlocks`, and native-only `CcdPack` from
//!   `smorgasprot-core::chemistry::ccd`.

use glam::DVec3;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::element::Element;
use crate::model::BondOrder;

/// Normalized wwPDB Chemical Component Dictionary identifier (e.g. `"ALA"`, `"HEM"`, `"A1AAA"`, or
/// an `aa-variants-v1` ID such as `"ALA_LSN3"`), stored trimmed and ASCII upper-case.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(transparent))]
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ComponentId(String);

impl ComponentId {
    /// Normalizes `id` (trimmed, ASCII upper-case).
    pub fn new(id: &str) -> Self {
        Self(id.trim().to_ascii_uppercase())
    }

    #[inline]
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl std::fmt::Display for ComponentId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

/// One atom definition in a CCD [`ChemComp`] (`_chem_comp_atom`).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq)]
pub struct ChemCompAtom {
    pub atom_id: String,
    pub element: Element,
    /// Formal charge from `_chem_comp_atom.charge`, or `None` when deposited as `?`.
    pub charge: Option<i8>,
    pub aromatic: bool,
    pub leaving_atom: bool,
    pub backbone_atom: bool,
    /// Ideal 3D coordinates (`pdbx_model_Cartn_*_ideal`), if present.
    pub ideal_coords: Option<DVec3>,
}

/// One covalent bond definition in a CCD [`ChemComp`] (`_chem_comp_bond`).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ChemCompBond {
    pub atom_a: String,
    pub atom_b: String,
    pub order: BondOrder,
    pub aromatic: bool,
}

/// Pure-data representation of a single wwPDB CCD `data_` block.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq)]
pub struct ChemComp {
    pub id: ComponentId,
    pub name: Option<String>,
    /// Raw `_chem_comp.type` string (e.g. `"L-PEPTIDE LINKING"`, `"NON-POLYMER"`).
    pub comp_type: Option<String>,
    /// `_chem_comp.pdbx_modified_date` (`YYYY-MM-DD`), if stated.
    pub modified_date: Option<String>,
    pub atoms: Vec<ChemCompAtom>,
    pub bonds: Vec<ChemCompBond>,
}

/// Placeholder: parses a single CCD `data_` block into a [`ChemComp`] using the native mmCIF
/// reader.
pub fn parse_chem_comp(_cif_block: &str) -> crate::error::Result<ChemComp> {
    Err(crate::error::StructureError::Unsupported {
        feature: "native mmCIF CCD parser is planned for Step 4".to_owned(),
    })
}
