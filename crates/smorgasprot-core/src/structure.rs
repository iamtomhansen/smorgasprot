//! An individual structure, as would be loaded from a PDB or mmCIF file, with associated metadata.

mod dssp;
mod ingest;
mod model;
mod rotamers;
mod torsions;

pub use dssp::{DsspParams, SecStructMode, assign_secondary_structure};
pub use ingest::{StructureFormat, decode_structure_text, load_structure, load_structure_from_bytes};
pub use model::*;