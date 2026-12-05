//! Core domain data structures for 3D molecular complexes.
//!
//! ## Summary
//! Each loaded piece of data is stored as a [`Structure`] object, which has a simple typed access
//! API to access its chains, residues, and atoms. Everything is densely indexed and stored in
//! contiguous arrays.
//!
//! ## Considerations
//! The fact that a PyMOL "object" is a Python object and a SmörgåsProt "structure" is a Rust
//! struct is purely a coincidence. "Structure" in this case refers to a molecular structure, not
//! the programming concept of the `struct` itself.
//!
//! ## TODO
//! - Add support for alternate loop and sheet types from DSSP (PPII, beta-hairpin, etc.)

use crate::chemistry::amino_acids::ResidueKind;
use crate::chemistry::ccd::ComponentId;
use glam::Vec3;
pub use pdbtbx::Element;
use serde::{Deserialize, Serialize};

/// Dense index into `Structure::atoms`.
#[derive(Serialize, Deserialize, Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[serde(transparent)]
pub struct AtomIdx(pub u32);

/// Dense index into `Structure::residues`.
#[derive(Serialize, Deserialize, Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[serde(transparent)]
pub struct ResidueIdx(pub u32);

/// Dense index into `Structure::chains`.
#[derive(Serialize, Deserialize, Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[serde(transparent)]
pub struct ChainIdx(pub u32);

/// Secondary structure classification for residue labels and rendering. For now, only helices
/// are polymorphic.
#[derive(Serialize, Deserialize, Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum SecStruct {
    Helix(HelixType),
    Sheet,
    Loop,
}

impl SecStruct {
    /// Returns true if the secondary structure is any type of helix.
    #[inline]
    pub fn is_helix(self) -> bool {
        matches!(self, Self::Helix(_))
    }

    /// Returns true if the secondary structure is a β sheet.
    #[inline]
    pub fn is_sheet(self) -> bool {
        matches!(self, Self::Sheet)
    }

    /// Returns true if the secondary structure is a loop.
    #[inline]
    pub fn is_loop(self) -> bool {
        matches!(self, Self::Loop)
    }
}

/// Helical secondary structure subtype.
#[derive(Serialize, Deserialize, Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum HelixType {
    /// α helix (3.6 residues per turn, 13 atoms in H-bonded ring).
    Alpha,
    /// 3₁₀ helix (3 residues per turn, 10 atoms in H-bonded ring).
    ThreeTen,
    /// π helix (4.4 residues per turn, 16 atoms in H-bonded ring).
    Pi,
    /// Helix of unspecified or unsupported type (e.g. left-handed α, or a file's generic `HELX_P`).
    Unknown,
}

/// Strongly typed PDB/mmCIF chain identifier (e.g. "A", "B", "H", "L").
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
#[serde(transparent)]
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

/// Full 3D structure containing all loaded protein chains, residues, and atoms. This is the main
/// data structure for loaded PDB/mmCIF files, and is used for all subsequent analysis and
/// visualization.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct Structure {
    /// User-facing name of the structure (e.g. "7JVB", "nanobody-spike receptor", etc.)
    pub name: String,
    /// All chains in the structure, in order of appearance in the source file.
    pub chains: Vec<ChainRecord>,
    /// All residues in the structure, in order of appearance in the source file.
    pub residues: Vec<ResidueRecord>,
    /// All atoms in the structure, in order of appearance in the source file.
    pub atoms: Vec<AtomRecord>,
    /// Covalent bond graph, detected at ingest (see `contacts::covalent::compute_bonds_geometric`).
    pub bonds: Vec<Bond>,
}

impl Structure {
    /// The CCD component ID of every residue (its `res_name`), sorted and deduplicated. These
    /// are the definitions this structure needs from a [`crate::chemistry::ccd::CcdLibrary`].
    pub fn component_ids(&self) -> std::collections::BTreeSet<ComponentId> {
        self.residues
            .iter()
            .filter_map(|res| std::str::from_utf8(&res.res_name).ok())
            .map(ComponentId::new)
            .filter(|id| !id.as_str().is_empty())
            .collect()
    }

    /// Returns the atom record for the given atom id.
    #[inline]
    pub fn atom(&self, idx: AtomIdx) -> &AtomRecord {
        &self.atoms[idx.0 as usize]
    }

    /// Returns a mutable reference to the atom record for the given atom id.
    #[inline]
    pub fn atom_mut(&mut self, idx: AtomIdx) -> &mut AtomRecord {
        &mut self.atoms[idx.0 as usize]
    }

    /// Returns the residue record for the given residue id.
    #[inline]
    pub fn residue(&self, idx: ResidueIdx) -> &ResidueRecord {
        &self.residues[idx.0 as usize]
    }

    /// Returns a mutable reference to the residue record for the given residue id.
    #[inline]
    pub fn residue_mut(&mut self, idx: ResidueIdx) -> &mut ResidueRecord {
        &mut self.residues[idx.0 as usize]
    }

    /// Returns the chain record for the given chain id.
    #[inline]
    pub fn chain(&self, idx: ChainIdx) -> &ChainRecord {
        &self.chains[idx.0 as usize]
    }

    /// Returns a mutable reference to the chain record for the given chain id.
    #[inline]
    pub fn chain_mut(&mut self, idx: ChainIdx) -> &mut ChainRecord {
        &mut self.chains[idx.0 as usize]
    }

    /// Returns all atoms belonging to the specified residue.
    pub fn residue_atoms(&self, idx: ResidueIdx) -> &[AtomRecord] {
        let (start, end) = self.residue(idx).atom_range;
        &self.atoms[start as usize..end as usize]
    }

    /// Returns all residues belonging to the specified chain.
    pub fn chain_residues(&self, idx: ChainIdx) -> &[ResidueRecord] {
        let (start, end) = self.chain(idx).residue_range;
        &self.residues[start as usize..end as usize]
    }

    /// Evaluates an [`AtomSelection`] query across all atoms, returning matching indices.
    #[inline]
    pub fn select(&self, sel: &crate::selection::AtomSelection) -> Vec<AtomIdx> {
        sel.select_indices(self)
    }

    /// Evaluates an [`AtomSelection`] query across all atoms, returning a boolean mask.
    #[inline]
    pub fn select_mask(&self, sel: &crate::selection::AtomSelection) -> Vec<bool> {
        sel.select_mask(self)
    }

    /// Looks up an atom within `res_idx` by trimmed atom name (e.g., `"CA"`, `"CB"`).
    #[inline]
    pub fn residue_atom(&self, res_idx: ResidueIdx, target_name: &str) -> Option<&AtomRecord> {
        // Atom names are stored left-justified and space-padded, so a padded target compares
        // directly.
        let name = target_name.as_bytes();
        if name.len() > 4 {
            return None;
        }
        let mut target = [b' '; 4];
        target[..name.len()].copy_from_slice(name);
        self.residue_atoms(res_idx).iter().find(|atom| atom.atom_name == target)
    }
}

/// Classification of a covalent bond between two heavy atoms.
#[derive(Serialize, Deserialize, Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum BondKind {
    /// N/CA/C/O(/OXT)-to-N/CA/C/O(/OXT): the invariant polypeptide backbone, whether within one
    /// residue or the inter-residue peptide link (C(i)-N(i+1), same chain).
    Backbone,
    /// Any other intra-residue bond (CB-CG, CB-OG1, etc.).
    Sidechain,
    /// Sulfur-sulfur disulfide bridge (typically two cysteines, same or different chains).
    Disulfide,
    /// Any other covalently bonded pair (glycan linkages, ligand attachment, modified-residues, etc.).
    Other,
}

/// Covalent bond multiplicity / aromaticity (ready for future bond-order & ring perception).
#[derive(Serialize, Deserialize, Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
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

/// A single covalent bond between two heavy atoms.
#[derive(Serialize, Deserialize, Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct Bond {
    /// Dense index into `Structure::atoms` (0-based) of the first atom in the bond.
    pub a: AtomIdx,
    /// Dense index into `Structure::atoms` (0-based) of the second atom in the bond.
    pub b: AtomIdx,
    /// Classification of the bond (backbone, sidechain, disulfide, other).
    pub kind: BondKind,
    /// Covalent bond multiplicity / aromaticity (single, double, triple, aromatic).
    #[serde(default)]
    pub order: BondOrder,
}

/// One chain of a [`Structure`], as named in the source file: polymer residues and any ligands,
/// ions or other components the file assigns to it, as contiguous residue and atom ranges.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct ChainRecord {
    pub idx: ChainIdx,
    /// The chain's identifier from the source file (e.g. "A", "B").
    pub chain_id: ChainName,
    /// Dense index into [`Structure::residues`] (0-based) from first residue in this chain to the last.
    pub residue_range: (u32, u32),
}

impl ChainRecord {
    /// Dense index into [`Structure::atoms`] (0-based) from first atom in this chain to the last.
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

/// Data for a single residue (or coordinating ion / ligand) in a [`Structure`].
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct ResidueRecord {
    /// Dense index into [`Structure::residues`] (0-based).
    pub idx: ResidueIdx,
    /// Dense index into [`Structure::chains`] (0-based).
    pub chain_idx: ChainIdx,
    /// Internal variation on mmCIF `_entity.type`, sets whether this is an amino acid, small molecule, etc.
    pub kind: ResidueKind,
    /// PDB `res_seq` / mmCIF `label_seq_id` (1-based).
    pub seq_num: i32,
    /// PDB insertion code. Occasionally used to distinguish residues with the same `res_seq` (e.g. 100A, 100B).
    pub ins_code: char,
    /// PDB `res_id` / mmCIF `label_comp_id` (e.g. "ALA", "GLY", "HOH", "HEM").
    pub res_name: [u8; 5],
    /// Assigned secondary structure for this residue (from `dssp`).
    pub sec_struct: SecStruct,
    /// Backbone torsion angles φ, ψ, ω for this residue.
    pub bb_torsions: BackboneTorsions,
    /// Sidechain torsion angles χ1–χ6 (up to 6 to accommodate modified sidechains) for this 
    /// residue.
    pub sc_torsions: SidechainTorsions,
    /// Dense index into [`Structure::atoms`] (0-based) from first atom in this residue to the last.
    pub atom_range: (u32, u32),
}

/// Backbone torsion angles of one residue, in degrees [-180, 180]; `None` where undefined.
#[derive(Serialize, Deserialize, Copy, Clone, Debug, Default)]
pub struct BackboneTorsions {
    /// φ: C(i-1) – N(i) – CA(i) – C(i).
    pub phi: Option<f32>,
    /// ψ: N(i) – CA(i) – C(i) – N(i+1).
    pub psi: Option<f32>,
    /// ω: CA(i) – C(i) – N(i+1) – CA(i+1).
    pub omega: Option<f32>,
}

/// Sidechain torsion angles χ1–χ6 of one residue, in degrees [-180, 180]; `None` where undefined.
/// χ6 accommodates covalent extensions of modified sidechains.
#[derive(Serialize, Deserialize, Copy, Clone, Debug, Default)]
pub struct SidechainTorsions {
    pub chi: [Option<f32>; 6],
}

/// Data for a single atom in a [`Structure`].
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct AtomRecord {
    /// Dense index into `Structure::atoms` (0-based).
    pub idx: AtomIdx,
    /// Dense index into `Structure::residues` (0-based).
    pub residue_idx: ResidueIdx,
    /// Dense index into `Structure::chains` (0-based).
    pub chain_idx: ChainIdx,
    /// Atom serial number from the source PDB/mmCIF file (1-based).
    pub atom_serial: usize,
    /// Atom name from the source PDB/mmCIF file (e.g. "CA", "CB", "N", "OXT"), left-justified and space-padded to 4 bytes.
    pub atom_name: [u8; 4],
    /// Element symbol of the atom (e.g. "C", "N", "O", "S").
    pub element: Element,
    /// Van der Waals radius of the atom, in Ångstroms.
    pub vdw_radius_a: f32,
    /// Atom position in 3D space, in Ångstroms.
    pub pos_3d: Vec3,
    /// Debye-Waller/Thermal/B-factor (temperature factor) for the atom (Å²). Also holds AlphaFold
    /// predicted local distance difference test (pLDDT) confidence scores [0, 100].
    pub b_factor: f32,
    /// Occupancy for the atom (fraction of the time the atom is present in this location).
    pub occupancy: f32,
}
