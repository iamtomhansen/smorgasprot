//! Unified molecular contacts: invariant covalent topology and distance/geometry-dependent
//! noncovalent interactions.
//!
//! ## Summary
//! Organizes all atom–atom connectivity in `smorgasprot-core` into two physical categories:
//! - **Covalent topology** ([`amino_acid_bonds`], [`covalent`], [`ss_bonds`], [`isopeptides`]):
//!   fixed chemical bonds detected at structure load time.
//! - **Noncovalent interactions** ([`h_bonds`], [`salt_bridges`], [`vdw_contacts`], [`coordinations`]):
//!   spatial/electrostatic contacts evaluated across conformations and interfaces.
//! 
//! ## TODO
//! - isopeptides and coordinations are currently unimplemented (placeholders only).

pub mod amino_acid_bonds;
pub mod coordinations;
pub mod covalent;
pub mod h_bonds;
pub mod isopeptides;
pub mod salt_bridges;
pub mod ss_bonds;
pub mod vdw_contacts;

use serde::{Deserialize, Serialize};

use crate::structure::BondKind;

pub use covalent::{BondParams, compute_bonds_geometric};
pub use h_bonds::is_hydrogen_bond_baker_hubbard;
pub use salt_bridges::is_salt_bridge;
pub use vdw_contacts::check_steric_clash;

/// Unified classification of an edge or contact between two atoms (covalent or noncovalent).
/// Distance thresholds are user-tunable `physics::ContactParams` fields.
#[derive(Serialize, Deserialize, Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum EdgeKind {
    /// A real covalent bond, as found by [`compute_bonds_geometric`] and stored in
    /// `Structure::bonds`. See [`BondKind`] sub-classifications.
    Covalent(BondKind),
    /// General first-shell spatial neighbor / apolar van der Waals contact
    /// (within `first_shell_cutoff_a`).
    VanDerWaalsContact,
    /// Steric van der Waals radius clash (overlap beyond `clash_tolerance_a`, or
    /// `hbond_clash_tolerance_a` for H-bonding polar pairs).
    Clash,
    /// Hydrogen bond between polar N/O heavy atoms (`hbond_min_dist_a`–`hbond_max_dist_a`).
    HBond,
    /// Salt bridge between oppositely charged sidechain groups (within `salt_bridge_max_dist_a`).
    SaltBridge,
}
