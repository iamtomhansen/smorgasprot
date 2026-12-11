//! Opinion-free, dense-indexed domain model for 3D chemical and macromolecular structures.
//!
//! ## Summary
//! [`Structure`] stores static chemical topology ([`Chain`], [`Residue`], [`Atom`], [`Bond`])
//! alongside one or more coordinate [`Frame`]s and lossless deposited metadata
//! ([`DepositedConnection`], [`DepositedSecStruct`], [`EntityRecord`], [`CrystalInfo`],
//! [`AssemblyDef`]). All collections are contiguous `Vec`s indexed by typed `u32` handles
//! ([`AtomIdx`], [`ResidueIdx`], [`ChainIdx`], [`FrameIdx`], [`EntityIdx`]).
//!
//! ## Considerations
//! - **Topology vs. coordinates**: Keeping `f64` coordinates ([`DVec3`]), isotropic B-factors /
//!   pLDDT ([`BfactorKind`]), and occupancies on [`Frame`] lets single-model crystal structures
//!   (`frames.len() == 1`), NMR ensembles, and MD trajectories share one representation without
//!   duplicating atom metadata, while giving visualization and ML consumers direct `&[DVec3]`
//!   slices.
//! - **Lossless identifiers**: Both PDB `auth_*` and mmCIF `label_*` chain/residue identifiers
//!   are preserved, along with untruncated component IDs (5-character CCD IDs), untruncated atom
//!   names, alternate locations (`alt_loc`), insertion codes, formal charges, and `is_hetatm`.
//! - **Opinion-free**: No atoms (solvent, hydrogens, alternate conformations) are silently
//!   dropped here; filtering and chemical interpretation belong to downstream crates.
//!
//! ## TODO
//! - Replace heap `String` fields in hot structs (`Atom::name`, `Residue::comp_id`) with interned
//!   dictionary IDs or inline fixed-width ASCII labels so `Atom` is `Copy` with zero per-atom heap
//!   allocations (cold/rare strings like `ChainName` can stay `String` or share the dictionary).
//! - Add buffered streaming support for multi-frame trajectory data (`TrajectoryReader` reusing a
//!   single caller-owned [`Frame`] buffer) so large MD trajectories never require loading all
//!   frames into RAM at once.
//! - Split pure internal topology (`Structure`, `Frame`, `Chain`, `Residue`, `Atom`, `Bond`) from
//!   cross-format deposited metadata (`DepositedConnection`, `DepositedSecStruct`, `EntityRecord`).
//! - Add a deterministic, lossless primary-conformer view (highest occupancy, alphabetical
//!   `alt_loc` tie-break, retaining `alt_loc == None`).
//! - Add optional sparse side-table for anisotropic displacement parameters (`ANISOU` /
//!   `_atom_site_anisotrop`).
//! - Evaluate sparse per-frame bond overrides for reactive MD trajectories.

use glam::DVec3;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::crystal::{AssemblyDef, CrystalInfo, SymmetryCode};
use crate::element::Element;

/// Dense 0-based index into [`Structure::atoms`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(transparent))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct AtomIdx(pub u32);

/// Dense 0-based index into [`Structure::residues`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(transparent))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ResidueIdx(pub u32);

/// Dense 0-based index into [`Structure::chains`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(transparent))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ChainIdx(pub u32);

/// Dense 0-based index into [`Structure::frames`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(transparent))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct FrameIdx(pub u32);

/// Dense 0-based index into [`Structure::entities`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(transparent))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct EntityIdx(pub u32);

/// Strongly typed PDB/mmCIF chain identifier (e.g. `"A"`, `"B"`, `"H"`, `"L"`).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(transparent))]
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub struct ChainName(pub String);

impl ChainName {
    #[inline]
    pub fn new(s: impl Into<String>) -> Self {
        Self(s.into())
    }

    #[inline]
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl std::ops::Deref for ChainName {
    type Target = str;
    #[inline]
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl std::fmt::Display for ChainName {
    #[inline]
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

impl From<&str> for ChainName {
    #[inline]
    fn from(s: &str) -> Self {
        Self(s.to_string())
    }
}

impl From<String> for ChainName {
    #[inline]
    fn from(s: String) -> Self {
        Self(s)
    }
}

impl PartialEq<str> for ChainName {
    #[inline]
    fn eq(&self, other: &str) -> bool {
        self.0 == other
    }
}

impl PartialEq<&str> for ChainName {
    #[inline]
    fn eq(&self, other: &&str) -> bool {
        self.0 == *other
    }
}

/// Lets `HashMap<ChainName, _>` be queried by `&str`.
impl std::borrow::Borrow<str> for ChainName {
    #[inline]
    fn borrow(&self) -> &str {
        &self.0
    }
}

/// Interpretation of the values stored in [`Frame::b_factors`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
pub enum BfactorKind {
    /// Experimental isotropic Debye–Waller temperature factor (Å²).
    #[default]
    IsotropicB,
    /// Predicted local distance difference test confidence score (`[0, 100]` or `[0, 1]`),
    /// common in AlphaFold / ModelCIF / Boltz / ESMFold structures.
    Plddt,
    /// Other or unspecified scalar per-atom quantity.
    Unknown,
}

/// Opinion-free, lossless representation of a 3D molecular structure (or multi-frame ensemble /
/// trajectory).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, Default)]
pub struct Structure {
    /// Source-derived or user-assigned name (e.g. `"1TRZ"`).
    pub name: String,
    /// Chains in file order.
    pub chains: Vec<Chain>,
    /// Residues / chemical components in file order.
    pub residues: Vec<Residue>,
    /// Static per-atom metadata in file order (includes all altlocs, hydrogens, and solvent).
    pub atoms: Vec<Atom>,
    /// Coordinate frames (model 1 / frame 0 first). Every frame's vectors match `atoms.len()`.
    pub frames: Vec<Frame>,
    /// Resolved covalent bonds (from explicit records and/or CCD templates).
    pub bonds: Vec<Bond>,
    /// Raw inter- or intra-residue connections deposited in the input (`_struct_conn`, `CONECT`,
    /// `LINK`, `SSBOND`), including symmetry partner codes.
    pub deposited_connections: Vec<DepositedConnection>,
    /// Secondary-structure spans declared in the input (`_struct_conf`, `_struct_sheet_range`,
    /// `HELIX`, `SHEET`).
    pub deposited_sec_struct: Vec<DepositedSecStruct>,
    /// Entity table from `_entity` / `_entity_poly` (empty for legacy PDB files without entities).
    pub entities: Vec<EntityRecord>,
    /// Crystallographic unit cell, space group, and coordinate-frame transforms, if present.
    pub crystal: Option<CrystalInfo>,
    /// Biological assembly definitions (`_pdbx_struct_assembly*` / `REMARK 350`).
    pub assemblies: Vec<AssemblyDef>,
    /// Inline `_chem_comp_*` CIF blocks embedded inside the structure file (e.g. AF3/Boltz/Phenix
    /// custom ligands), keyed by `(comp_id, verbatim_cif_block)`.
    pub inline_components: Vec<(String, String)>,
}

impl Structure {
    /// Returns the atom metadata at `idx`.
    #[inline]
    pub fn atom(&self, idx: AtomIdx) -> &Atom {
        &self.atoms[idx.0 as usize]
    }

    /// Returns the residue at `idx`.
    #[inline]
    pub fn residue(&self, idx: ResidueIdx) -> &Residue {
        &self.residues[idx.0 as usize]
    }

    /// Returns the chain at `idx`.
    #[inline]
    pub fn chain(&self, idx: ChainIdx) -> &Chain {
        &self.chains[idx.0 as usize]
    }

    /// Returns the coordinate frame at `idx`.
    #[inline]
    pub fn frame(&self, idx: FrameIdx) -> &Frame {
        &self.frames[idx.0 as usize]
    }

    /// Returns a mutable reference to the coordinate frame at `idx`.
    #[inline]
    pub fn frame_mut(&mut self, idx: FrameIdx) -> &mut Frame {
        &mut self.frames[idx.0 as usize]
    }

    /// Returns the primary (first) coordinate frame, if any frames are present.
    #[inline]
    pub fn first_frame(&self) -> Option<&Frame> {
        self.frames.first()
    }

    /// Returns all atoms belonging to `res_idx`.
    #[inline]
    pub fn residue_atoms(&self, res_idx: ResidueIdx) -> &[Atom] {
        let (start, end) = self.residue(res_idx).atom_range;
        &self.atoms[start as usize..end as usize]
    }

    /// Returns all residues belonging to `chain_idx`.
    #[inline]
    pub fn chain_residues(&self, chain_idx: ChainIdx) -> &[Residue] {
        let (start, end) = self.chain(chain_idx).residue_range;
        &self.residues[start as usize..end as usize]
    }

    /// Returns the 3D position (Å) of `atom_idx` in `frame_idx`.
    #[inline]
    pub fn position(&self, frame_idx: FrameIdx, atom_idx: AtomIdx) -> DVec3 {
        self.frames[frame_idx.0 as usize].coords[atom_idx.0 as usize]
    }
}

/// One coordinate frame of a [`Structure`] (a single crystal structure, an NMR model, or a
/// molecular dynamics trajectory snapshot).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, Default)]
pub struct Frame {
    /// 1-based `MODEL` / `_atom_site.pdbx_PDB_model_num` (or 0-based trajectory frame index).
    pub model_num: i32,
    /// Cartesian coordinates in Å (`f64`), 1:1 with [`Structure::atoms`].
    pub coords: Vec<DVec3>,
    /// Isotropic B-factors (Å²) or pLDDT confidence scores, 1:1 with `Structure::atoms`.
    /// See [`Self::b_factor_kind`] for the interpretation.
    pub b_factors: Vec<f32>,
    /// Interpretation of [`Self::b_factors`] (isotropic B-factor vs. pLDDT).
    pub b_factor_kind: BfactorKind,
    /// Fractional occupancies `[0, 1]`, 1:1 with `Structure::atoms`.
    pub occupancies: Vec<f32>,
    /// Per-frame simulation box / unit cell for NPT trajectories (if varying across frames).
    pub unit_cell: Option<crate::crystal::UnitCell>,
    /// Optional trajectory timestamp in picoseconds.
    pub time_ps: Option<f64>,
}

/// One chain in a [`Structure`], spanning a contiguous range of [`Structure::residues`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug)]
pub struct Chain {
    /// Dense 0-based index into [`Structure::chains`].
    pub idx: ChainIdx,
    /// Author chain ID (`auth_asym_id` in mmCIF, chain ID in PDB).
    pub auth_asym_id: ChainName,
    /// wwPDB assigned chain ID (`label_asym_id` in mmCIF; `None` for legacy PDB).
    pub label_asym_id: Option<ChainName>,
    /// Contiguous `[start, end)` range into [`Structure::residues`].
    pub residue_range: (u32, u32),
}

impl Chain {
    /// Contiguous `[start, end)` range into [`Structure::atoms`].
    #[inline]
    pub fn atom_range(&self, structure: &Structure) -> (u32, u32) {
        if self.residue_range.0 >= self.residue_range.1 {
            return (0, 0);
        }
        let start = structure.residues[self.residue_range.0 as usize].atom_range.0;
        let end = structure.residues[self.residue_range.1 as usize - 1].atom_range.1;
        (start, end)
    }
}

/// One residue or chemical component instance in a [`Structure`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug)]
pub struct Residue {
    /// Dense 0-based index into [`Structure::residues`].
    pub idx: ResidueIdx,
    /// Owning chain index.
    pub chain_idx: ChainIdx,
    /// Entity index from `_entity`, if known.
    pub entity_idx: Option<EntityIdx>,
    /// Author sequence number (`auth_seq_id` / PDB `resSeq`).
    pub auth_seq_id: i32,
    /// wwPDB polymer sequence index (`label_seq_id`, 1-based; `None` for non-polymers or PDB).
    pub label_seq_id: Option<i32>,
    /// PDB insertion code (`pdbx_PDB_ins_code` / PDB column 27), if non-blank.
    pub ins_code: Option<char>,
    /// Chemical component ID (`label_comp_id` / PDB `resName`, e.g. `"ALA"`, `"HEM"`, `"A1AAA"`).
    /// Stored trimmed and untruncated.
    ///
    /// TODO: intern into a structure-level string dictionary (`CompIdIdx(u16)`) to remove heap
    /// strings from per-residue records.
    pub comp_id: String,
    /// Contiguous `[start, end)` range into [`Structure::atoms`].
    pub atom_range: (u32, u32),
}

/// Static metadata for a single atom in a [`Structure`]. Coordinates, B-factors, and occupancies
/// live in [`Frame`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug)]
pub struct Atom {
    /// Dense 0-based index into [`Structure::atoms`].
    pub idx: AtomIdx,
    /// Owning residue index.
    pub residue_idx: ResidueIdx,
    /// Owning chain index.
    pub chain_idx: ChainIdx,
    /// Source atom serial number (`_atom_site.id` / PDB serial).
    pub serial: usize,
    /// Atom name (`label_atom_id` / PDB atom name, trimmed and untruncated).
    ///
    /// TODO: replace with an interned string ID or inline fixed-width label to keep `Atom` `Copy`
    /// with zero per-atom heap allocation.
    pub name: String,
    /// Chemical element (1 byte).
    pub element: Element,
    /// Alternate conformation indicator (`label_alt_id` / PDB `altLoc`), `None` if blank/`.`/`?`.
    pub alt_loc: Option<char>,
    /// Deposited formal charge (`pdbx_formal_charge` / PDB cols 79–80); `0` if unspecified.
    pub formal_charge: i8,
    /// True if deposited as `HETATM`, false if `ATOM`.
    pub is_hetatm: bool,
}

/// Covalent bond multiplicity / aromaticity.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
pub enum BondOrder {
    /// Single bond (σ).
    #[default]
    Single,
    /// Double bond (σ + π).
    Double,
    /// Triple bond (σ + 2π).
    Triple,
    /// Aromatic bond (delocalized π).
    Aromatic,
}

/// Provenance of a covalent bond in [`Structure::bonds`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum BondOrigin {
    /// Explicitly declared in the input file (`_struct_conn`, `CONECT`, `LINK`, `SSBOND`).
    Explicit,
    /// Derived from a CCD component template or standard polymer linkage.
    CcdTemplate,
    /// Inferred from geometry by a caller (never produced automatically by opinion-free I/O).
    Geometric,
}

/// A covalent bond between atom `a` (in the identity asymmetric unit `1_555`) and atom `b`
/// (transformed by [`Self::sym_b`], which is [`SymmetryCode::IDENTITY`] for ordinary intra-ASU
/// bonds).
///
/// Storing periodic/symmetry-crossing bonds directly on [`Bond`] preserves exact valence and
/// covalent state (e.g. crystallographic disulfides in `7XE6`) without injecting synthetic dummy
/// atoms into [`Structure::atoms`].
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct Bond {
    pub a: AtomIdx,
    pub b: AtomIdx,
    /// Crystallographic symmetry image of atom `b` relative to atom `a` (`1_555` = intra-ASU).
    #[cfg_attr(feature = "serde", serde(default))]
    pub sym_b: SymmetryCode,
    pub order: BondOrder,
    pub origin: BondOrigin,
}

impl Bond {
    /// Creates an ordinary intra-ASU covalent bond (`sym_b = 1_555`).
    #[inline]
    pub const fn new(a: AtomIdx, b: AtomIdx, order: BondOrder, origin: BondOrigin) -> Self {
        Self { a, b, sym_b: SymmetryCode::IDENTITY, order, origin }
    }

    /// Creates a symmetry-crossing (periodic) covalent bond between `a` (`1_555`) and `b` at
    /// `sym_b`.
    #[inline]
    pub const fn periodic(
        a: AtomIdx,
        b: AtomIdx,
        sym_b: SymmetryCode,
        order: BondOrder,
        origin: BondOrigin,
    ) -> Self {
        Self { a, b, sym_b, order, origin }
    }

    /// Returns true if both bonded atoms lie in the identity asymmetric unit (`sym_b == 1_555`).
    #[inline]
    pub const fn is_intra_asu(&self) -> bool {
        self.sym_b.is_identity()
    }
}

/// Official wwPDB connection types from `_struct_conn_type.id` (plus PDB `CONECT`/`LINK`/`SSBOND`).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum ConnectionKind {
    /// Covalent bond (`covale`, `CONECT`, `LINK`).
    Covalent,
    /// Covalent modification of a nucleotide base (`covale_base`).
    CovalentBase,
    /// Covalent modification of a nucleotide phosphate (`covale_phosphate`).
    CovalentPhosphate,
    /// Covalent modification of a nucleotide sugar (`covale_sugar`).
    CovalentSugar,
    /// Disulfide bridge (`disulf`, `SSBOND`).
    Disulfide,
    /// Deposited hydrogen bond (`hydrog`).
    Hydrogen,
    /// Metal coordination (`metalc`).
    MetalCoordination,
    /// Mismatched base pairs (`mismat`).
    Mismatch,
    /// Covalent residue modification (`modres`).
    ModRes,
    /// Ionic interaction / salt bridge (`saltbr`).
    SaltBridge,
    /// Unrecognized or custom connection type preserved verbatim.
    Other(String),
}

impl ConnectionKind {
    /// Returns true if this connection kind represents a covalent bond.
    #[inline]
    pub fn is_covalent(&self) -> bool {
        matches!(
            self,
            Self::Covalent
                | Self::CovalentBase
                | Self::CovalentPhosphate
                | Self::CovalentSugar
                | Self::Disulfide
                | Self::ModRes
        )
    }
}

/// A lossless connection record deposited in the input file (`_struct_conn`, `CONECT`, `LINK`,
/// `SSBOND`), preserving crystallographic symmetry partner codes.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq)]
pub struct DepositedConnection {
    pub a: AtomIdx,
    pub b: AtomIdx,
    pub kind: ConnectionKind,
    /// Crystallographic symmetry code applied to atom `a` (defaults to `1_555` identity).
    pub sym_a: SymmetryCode,
    /// Crystallographic symmetry code applied to atom `b` (defaults to `1_555` identity).
    pub sym_b: SymmetryCode,
    /// Deposited bond order, if stated (`_struct_conn.pdbx_value_order`).
    pub order: Option<BondOrder>,
    /// Deposited distance in Å, if stated (`_struct_conn.pdbx_dist_value`).
    pub dist_a: Option<f32>,
}

/// Helical secondary-structure class declared in file metadata (`HELIX` / `_struct_conf_type.id`).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum HelixClass {
    /// Right-handed α-helix (`HELX_RH_AL_P` / PDB class 1).
    Alpha,
    /// Right-handed 3₁₀-helix (`HELX_RH_3T_P` / PDB class 5).
    ThreeTen,
    /// Right-handed π-helix (`HELX_RH_PI_P` / PDB class 3).
    Pi,
    /// Left-handed α-helix (`HELX_LH_AL_P` / PDB class 6).
    LeftHandedAlpha,
    /// Polyproline helix (`HELX_RH_PP_P` / `HELX_LH_PP_P` / PDB class 9–10).
    PolyProline,
    /// Any other helix class (generic `HELX_P`, `HELX_N`, γ/ω helices, etc.).
    Other,
}

/// Deposited secondary-structure element kind matching `_struct_conf_type.id` and
/// `_struct_sheet_range` / `HELIX` / `SHEET`.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum DepositedSecStructKind {
    Helix(HelixClass),
    Sheet,
    Turn,
    Bend,
}

/// A secondary-structure span declared in the source file (`_struct_conf`, `_struct_sheet_range`,
/// `HELIX`, `SHEET`), over an inclusive author-numbered residue range within one chain.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DepositedSecStruct {
    pub chain_id: ChainName,
    pub start_seq: i32,
    pub end_seq: i32,
    pub kind: DepositedSecStructKind,
}

/// High-level entity classification from mmCIF `_entity.type`.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum EntityKind {
    Polymer,
    NonPolymer,
    Branched,
    Water,
    Macrolide,
    Unknown,
}

/// One chemical entity from mmCIF `_entity` / `_entity_poly`.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EntityRecord {
    pub id: String,
    pub kind: EntityKind,
    pub description: Option<String>,
    /// Canonical polymer sequence of component IDs from `_entity_poly_seq`, if polymeric.
    pub polymer_seq: Vec<String>,
}
