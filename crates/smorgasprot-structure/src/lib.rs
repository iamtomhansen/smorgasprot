//! Opinion-free, high-performance 3D chemical and macromolecular structure I/O, data model, and
//! crystallography.
//!
//! ## Summary
//! Provides a dense-indexed, multi-frame [`Structure`] representation ([`model`]), multi-format
//! readers and writers ([`io`]), crystallographic unit cells, symmetry operators, and assembly
//! metadata ([`crystal`]), pure geometric/topological editing ([`edit`]), structured errors
//! ([`error`]), and optional wwPDB Chemical Component Dictionary structures ([`ccd`], behind
//! `feature = "ccd"`).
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
pub mod error;
pub mod io;
pub mod model;
pub mod view;

#[cfg(feature = "ccd")]
pub use ccd::{
    BondResolutionReport, BondResolveOptions, CcdBlocks, CcdLibrary, CcdLookupError, ChemComp,
    ChemCompAtom, ChemCompBond, ComponentId, modified_date, parse_chem_comp,
};
pub use crystal::{
    AssemblyDef, AssemblyGen, CrystalInfo, CrystalSystem, ExpandOptions, SpaceGroup,
    SpaceGroupEntry, SpecialPosition, StructOper, SymOp, SymmetryCode, SymmetryPartner, UnitCell,
    detect_special_positions, expand_assembly, expand_assembly_with, expand_unit_cell,
    expand_unit_cell_with, parse_hall_symbol, symmetry_partners,
};
pub use element::{Element, ParseElementError};
pub use error::{
    DocSpan, ParseDiagnostic, Result, Severity, Strictness, StructureError, WriteWarning,
};
pub use io::{
    ReadOptions, ReadSections, StructureFormat, WriteBytesOutput, WriteOptions, WriteOutput,
    WriteReport, decode_text, read_bytes, read_bytes_with, read_file, read_file_with, read_str,
    read_str_with, write_bytes, write_bytes_with, write_file, write_file_with, write_string,
    write_string_with, write_warnings,
};
pub use model::{
    Atom, AtomIdx, BfactorKind, Bond, BondOrder, BondOrigin, Chain, ChainIdx, ChainName,
    ConnectionKind, DepositedConnection, DepositedSecStruct, DepositedSecStructKind, EntityIdx,
    EntityKind, EntityRecord, Frame, FrameIdx, HelixClass, PolymerLinkOptions, Residue, ResidueIdx,
    Structure,
};
pub use view::StructureView;
