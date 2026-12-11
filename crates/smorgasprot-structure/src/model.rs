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
    /// Intra-residue covalent bond derived from a CCD component template.
    CcdTemplate,
    /// Inter-residue polymer backbone bond (polypeptide `C–N` or polynucleotide `O3'–P`).
    PolymerLink,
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

/// Default maximum `C(i)–N(i+1)` distance in Å for polypeptide backbone bonds (ideal: `1.33` Å).
const DEFAULT_PEPTIDE_MAX_DIST_A: f64 = 2.1;
/// Default maximum `O3'(i)–P(i+1)` distance in Å for polynucleotide phosphodiester bonds
/// (ideal: `1.60` Å).
const DEFAULT_PHOSPHODIESTER_MAX_DIST_A: f64 = 2.3;

/// Configuration for inter-residue polymer backbone bond resolution (polypeptide `C–N` and
/// polynucleotide `O3'–P`).
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct PolymerLinkOptions {
    /// Maximum `C(i)–N(i+1)` distance in Å for polypeptide backbone links (default: `2.1` Å).
    pub peptide_max_dist_a: f64,
    /// Maximum `O3'(i)–P(i+1)` distance in Å for DNA/RNA phosphodiester links (default: `2.3` Å).
    pub phosphodiester_max_dist_a: f64,
    /// Enforce the distance ceiling on frame 0 when coordinates are present (default: `true`),
    /// preventing spurious links across missing loops / chain breaks.
    pub check_distance: bool,
    /// Resolve polypeptide `C(i)–N(i+1)` bonds (default: `true`).
    pub peptides: bool,
    /// Resolve polynucleotide `O3'(i)–P(i+1)` bonds (default: `true`).
    pub nucleotides: bool,
}

impl Default for PolymerLinkOptions {
    fn default() -> Self {
        Self::new()
    }
}

impl PolymerLinkOptions {
    /// Creates default polymer backbone link options (peptides `≤ 2.1 Å`, nucleotides `≤ 2.3 Å`).
    pub const fn new() -> Self {
        Self {
            peptide_max_dist_a: DEFAULT_PEPTIDE_MAX_DIST_A,
            phosphodiester_max_dist_a: DEFAULT_PHOSPHODIESTER_MAX_DIST_A,
            check_distance: true,
            peptides: true,
            nucleotides: true,
        }
    }

    /// Sets the maximum peptide `C–N` distance in Å.
    pub const fn with_peptide_max_dist_a(mut self, dist_a: f64) -> Self {
        self.peptide_max_dist_a = dist_a;
        self
    }

    /// Sets the maximum phosphodiester `O3'–P` distance in Å.
    pub const fn with_phosphodiester_max_dist_a(mut self, dist_a: f64) -> Self {
        self.phosphodiester_max_dist_a = dist_a;
        self
    }

    /// Toggles coordinate distance filtering on frame 0.
    pub const fn with_check_distance(mut self, enabled: bool) -> Self {
        self.check_distance = enabled;
        self
    }

    /// Toggles polypeptide `C–N` backbone linking.
    pub const fn with_peptides(mut self, enabled: bool) -> Self {
        self.peptides = enabled;
        self
    }

    /// Toggles polynucleotide `O3'–P` phosphodiester linking.
    pub const fn with_nucleotides(mut self, enabled: bool) -> Self {
        self.nucleotides = enabled;
        self
    }
}

/// Internal polymer backbone classification used when linking consecutive residues.
#[cfg_attr(not(feature = "ccd"), allow(dead_code))]
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) enum PolymerRole {
    Peptide,
    Nucleotide,
}

impl Structure {
    /// Appends standard inter-residue polymer backbone bonds (polypeptide `C–N` and DNA/RNA
    /// `O3'–P`) to [`Self::bonds`] using default [`PolymerLinkOptions`], deduplicating against
    /// existing bonds.
    ///
    /// Returns the number of new [`BondOrigin::PolymerLink`] bonds added.
    pub fn resolve_polymer_bonds(&mut self) -> usize {
        self.resolve_polymer_bonds_with(&PolymerLinkOptions::default())
    }

    /// Appends inter-residue polymer backbone bonds to [`Self::bonds`] according to `options`,
    /// deduplicating against existing bonds.
    ///
    /// Guards against false bonds across chain breaks (using mmCIF `label_seq_id` continuity and
    /// frame-0 distance ceilings), C-terminal `OXT` carboxylates, non-polymer entities, and
    /// incompatible alternate conformations (`alt_loc`).
    ///
    /// Returns the number of new [`BondOrigin::PolymerLink`] bonds added.
    pub fn resolve_polymer_bonds_with(&mut self, options: &PolymerLinkOptions) -> usize {
        let mut seen: std::collections::HashMap<(AtomIdx, AtomIdx, SymmetryCode), usize> =
            std::collections::HashMap::with_capacity(self.bonds.len() + self.residues.len());
        for (idx, bond) in self.bonds.iter().enumerate() {
            seen.insert(canonical_bond_key(bond.a, bond.b, bond.sym_b), idx);
        }
        self.resolve_polymer_bonds_with_classifier(options, &mut seen, |_| None)
    }

    /// Shared polymer-backbone linker accepting an optional external classifier (e.g. wwPDB CCD
    /// `_chem_comp.type`):
    /// - `None`: no external classification; fall back to structural backbone-atom signatures.
    /// - `Some(None)`: explicitly non-polymer (forbid linking).
    /// - `Some(Some(role))`: explicitly peptide or nucleotide linking residue.
    pub(crate) fn resolve_polymer_bonds_with_classifier<F>(
        &mut self,
        options: &PolymerLinkOptions,
        seen: &mut std::collections::HashMap<(AtomIdx, AtomIdx, SymmetryCode), usize>,
        mut classify: F,
    ) -> usize
    where
        F: FnMut(ResidueIdx) -> Option<Option<PolymerRole>>,
    {
        if !options.peptides && !options.nucleotides {
            return 0;
        }

        let pep_max_sq = options.peptide_max_dist_a * options.peptide_max_dist_a;
        let nuc_max_sq = options.phosphodiester_max_dist_a * options.phosphodiester_max_dist_a;
        let coords: Option<&[DVec3]> = if options.check_distance {
            self.frames.first().map(|f| f.coords.as_slice())
        } else {
            None
        };

        let mut added = 0usize;

        for chain_i in 0..self.chains.len() {
            let (res_start, res_end) = self.chains[chain_i].residue_range;
            if res_end <= res_start + 1 {
                continue;
            }

            for r_pos in res_start..(res_end - 1) {
                let res_a = &self.residues[r_pos as usize];
                let res_b = &self.residues[(r_pos + 1) as usize];

                // Never link residues whose mmCIF entity is non-polymer / water / branched, or
                // that belong to different entities.
                if let Some(ea) = res_a.entity_idx {
                    if self.entities[ea.0 as usize].kind != EntityKind::Polymer {
                        continue;
                    }
                }
                if let Some(eb) = res_b.entity_idx {
                    if self.entities[eb.0 as usize].kind != EntityKind::Polymer {
                        continue;
                    }
                }
                if let (Some(ea), Some(eb)) = (res_a.entity_idx, res_b.entity_idx) {
                    if ea != eb {
                        continue;
                    }
                }

                // When canonical mmCIF `label_seq_id`s are present, a gap means missing density
                // between these two residues — never bridge missing residues.
                if let (Some(sa), Some(sb)) = (res_a.label_seq_id, res_b.label_seq_id) {
                    if sb != sa + 1 {
                        continue;
                    }
                }

                let atoms_a = &self.atoms[res_a.atom_range.0 as usize..res_a.atom_range.1 as usize];
                let atoms_b = &self.atoms[res_b.atom_range.0 as usize..res_b.atom_range.1 as usize];
                if atoms_a.is_empty() || atoms_b.is_empty() {
                    continue;
                }

                let hint_a = classify(res_a.idx);
                let hint_b = classify(res_b.idx);

                // Try polypeptide `C(i) -> N(i+1)`.
                if options.peptides
                    && is_peptide_donor(atoms_a, hint_a)
                    && is_peptide_acceptor(atoms_b, hint_b)
                {
                    added += link_atom_pair(
                        atoms_a,
                        atoms_b,
                        |name| name == "C",
                        |name| name == "N",
                        true,
                        coords,
                        pep_max_sq,
                        seen,
                        &mut self.bonds,
                    );
                    continue;
                }

                // Try polynucleotide `O3'(i) -> P(i+1)` (also accepting legacy PDB `O3*`).
                if options.nucleotides
                    && is_nucleotide_donor(atoms_a, hint_a)
                    && is_nucleotide_acceptor(atoms_b, hint_b)
                {
                    added += link_atom_pair(
                        atoms_a,
                        atoms_b,
                        |name| name == "O3'" || name == "O3*",
                        |name| name == "P",
                        false,
                        coords,
                        nuc_max_sq,
                        seen,
                        &mut self.bonds,
                    );
                }
            }
        }

        added
    }
}

/// Canonical bond deduplication key: sorts `(a, b)` for intra-ASU edges (`sym_b == 1_555`) and
/// preserves direction `(a, b, sym_b)` for periodic cross-symmetry edges.
#[inline]
pub(crate) fn canonical_bond_key(
    a: AtomIdx,
    b: AtomIdx,
    sym_b: SymmetryCode,
) -> (AtomIdx, AtomIdx, SymmetryCode) {
    if sym_b.is_identity() && a > b { (b, a, sym_b) } else { (a, b, sym_b) }
}

fn is_peptide_donor(atoms: &[Atom], hint: Option<Option<PolymerRole>>) -> bool {
    match hint {
        Some(Some(PolymerRole::Peptide)) => atoms.iter().any(|a| a.name == "C"),
        Some(_) => false,
        None => {
            let mut has_n = false;
            let mut has_ca = false;
            let mut has_c = false;
            for a in atoms {
                match a.name.as_str() {
                    "N" => has_n = true,
                    "CA" => has_ca = true,
                    "C" => has_c = true,
                    _ => {}
                }
            }
            has_n && has_ca && has_c
        }
    }
}

fn is_peptide_acceptor(atoms: &[Atom], hint: Option<Option<PolymerRole>>) -> bool {
    match hint {
        Some(Some(PolymerRole::Peptide)) => atoms.iter().any(|a| a.name == "N"),
        Some(_) => false,
        None => {
            let mut has_n = false;
            let mut has_ca = false;
            let mut has_c = false;
            for a in atoms {
                match a.name.as_str() {
                    "N" => has_n = true,
                    "CA" => has_ca = true,
                    "C" => has_c = true,
                    _ => {}
                }
            }
            has_n && has_ca && has_c
        }
    }
}

fn is_nucleotide_donor(atoms: &[Atom], hint: Option<Option<PolymerRole>>) -> bool {
    match hint {
        Some(Some(PolymerRole::Nucleotide)) => {
            atoms.iter().any(|a| a.name == "O3'" || a.name == "O3*")
        }
        Some(_) => false,
        None => {
            let mut has_o3 = false;
            let mut has_sugar = false;
            for a in atoms {
                match a.name.as_str() {
                    "O3'" | "O3*" => has_o3 = true,
                    "C3'" | "C4'" | "C5'" | "C3*" | "C4*" | "C5*" => has_sugar = true,
                    _ => {}
                }
            }
            has_o3 && has_sugar
        }
    }
}

fn is_nucleotide_acceptor(atoms: &[Atom], hint: Option<Option<PolymerRole>>) -> bool {
    match hint {
        Some(Some(PolymerRole::Nucleotide)) => atoms.iter().any(|a| a.name == "P"),
        Some(_) => false,
        None => {
            let mut has_p = false;
            let mut has_backbone = false;
            for a in atoms {
                match a.name.as_str() {
                    "P" => has_p = true,
                    "O5'" | "OP1" | "OP2" | "O1P" | "O2P" | "O5*" => has_backbone = true,
                    _ => {}
                }
            }
            has_p && has_backbone
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn link_atom_pair(
    atoms_a: &[Atom],
    atoms_b: &[Atom],
    match_a: impl Fn(&str) -> bool,
    match_b: impl Fn(&str) -> bool,
    skip_if_oxt: bool,
    coords: Option<&[DVec3]>,
    max_dist_sq: f64,
    seen: &mut std::collections::HashMap<(AtomIdx, AtomIdx, SymmetryCode), usize>,
    bonds: &mut Vec<Bond>,
) -> usize {
    let mut added = 0usize;
    for a in atoms_a.iter().filter(|a| match_a(&a.name)) {
        // A C-terminal residue carrying `OXT` in a compatible conformer is terminated.
        if skip_if_oxt
            && atoms_a.iter().any(|oxt| {
                oxt.name == "OXT"
                    && (oxt.alt_loc.is_none() || a.alt_loc.is_none() || oxt.alt_loc == a.alt_loc)
            })
        {
            continue;
        }
        for b in atoms_b.iter().filter(|b| match_b(&b.name)) {
            if a.alt_loc.is_some() && b.alt_loc.is_some() && a.alt_loc != b.alt_loc {
                continue;
            }
            if let Some(pos) = coords {
                let d2 = pos[a.idx.0 as usize].distance_squared(pos[b.idx.0 as usize]);
                if d2 > max_dist_sq {
                    continue;
                }
            }
            let key = canonical_bond_key(a.idx, b.idx, SymmetryCode::IDENTITY);
            if let std::collections::hash_map::Entry::Vacant(entry) = seen.entry(key) {
                entry.insert(bonds.len());
                bonds.push(Bond::new(key.0, key.1, BondOrder::Single, BondOrigin::PolymerLink));
                added += 1;
            }
        }
    }
    added
}
