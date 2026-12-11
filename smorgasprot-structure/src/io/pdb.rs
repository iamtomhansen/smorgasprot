//! Legacy fixed-column PDB (`.pdb` / `.pdb1` / `.ent`) reader, writer, and v3.30 column schema.
//!
//! ## Summary
//! Facade for legacy PDB I/O:
//! - [`reader`] — fixed-column PDB v3.30 reader honoring [`ReadOptions`] (including Hybrid-36
//!   serials, `CRYST1`/`SCALE`/`ORIGX`/`MTRIX`, `REMARK 350`, `SSBOND`/`LINK`/`CONECT`, and
//!   `MODEL`/`ENDMDL`).
//! - [`writer`] — fixed-column PDB v3.30 writer with Hybrid-36 encoding.
//! - [`read_pdb`] / [`read_pdb_with`] / [`write_pdb`] — full PDB I/O.
//! - [`parse_deposited_sec_struct`] — parses fixed-column `HELIX` and `SHEET` records.
//!
//! ## Considerations
//! Legacy PDB v3.30 encodes helices (`HELIX`) and strands (`SHEET`), but does not carry turn or
//! bend annotations, `_entity` tables, `label_asym_id`, or >3-character CCD IDs the way mmCIF
//! does.
//!
//! ## References
//! - wwPDB PDB File Format v3.30: https://www.wwpdb.org/documentation/file-format-content/format33/v3.3.html

pub mod reader;
pub mod writer;

use crate::error::{Result, WriteWarning};
use crate::io::{ReadOptions, WriteOptions, WriteOutput};
use crate::model::{ChainName, DepositedSecStruct, DepositedSecStructKind, HelixClass, Structure};

/// Official wwPDB PDB File Format v3.30 fixed-column byte ranges (0-based half-open `[start..end)`,
/// annotated with 1-based specification column numbers).
pub(crate) mod cols {
    use std::ops::Range;

    /// Columns 1–6: record name (`ATOM  `, `HETATM`, `CRYST1`, etc.).
    pub const RECORD: Range<usize> = 0..6;

    /// `ATOM` and `HETATM` record columns.
    pub mod atom {
        use std::ops::Range;
        /// Columns 7–11: atom serial number (decimal or Hybrid-36).
        pub const SERIAL: Range<usize> = 6..11;
        /// Columns 13–16: atom name (4-char alignment carries element info).
        pub const NAME: Range<usize> = 12..16;
        /// Column 17: alternate location indicator (`altLoc`).
        pub const ALT_LOC: usize = 16;
        /// Columns 18–20: residue / component name (`resName`).
        pub const RES_NAME: Range<usize> = 17..20;
        /// Column 22: chain identifier (`chainID`).
        pub const CHAIN_ID: Range<usize> = 21..22;
        /// Columns 23–26: residue sequence number (decimal or Hybrid-36).
        pub const RES_SEQ: Range<usize> = 22..26;
        /// Column 27: insertion code (`iCode`).
        pub const INS_CODE: usize = 26;
        /// Columns 31–38: orthogonal X coordinate (Å).
        pub const X: Range<usize> = 30..38;
        /// Columns 39–46: orthogonal Y coordinate (Å).
        pub const Y: Range<usize> = 38..46;
        /// Columns 47–54: orthogonal Z coordinate (Å).
        pub const Z: Range<usize> = 46..54;
        /// Columns 55–60: occupancy.
        pub const OCCUPANCY: Range<usize> = 54..60;
        /// Columns 61–66: isotropic B-factor (Å²).
        pub const B_FACTOR: Range<usize> = 60..66;
        /// Columns 77–78: right-justified element symbol.
        pub const ELEMENT: Range<usize> = 76..78;
        /// Columns 79–80: formal charge (e.g. `2+`, `1-`).
        pub const CHARGE: Range<usize> = 78..80;
    }

    /// `MODEL` record columns.
    pub mod model {
        use std::ops::Range;
        /// Columns 11–14: 1-based model serial number.
        pub const SERIAL: Range<usize> = 10..14;
    }

    /// `CRYST1` record columns.
    pub mod cryst1 {
        use std::ops::Range;
        /// Columns 7–15: unit cell length `a` (Å).
        pub const A: Range<usize> = 6..15;
        /// Columns 16–24: unit cell length `b` (Å).
        pub const B: Range<usize> = 15..24;
        /// Columns 25–33: unit cell length `c` (Å).
        pub const C: Range<usize> = 24..33;
        /// Columns 34–40: unit cell angle `α` (degrees).
        pub const ALPHA: Range<usize> = 33..40;
        /// Columns 41–47: unit cell angle `β` (degrees).
        pub const BETA: Range<usize> = 40..47;
        /// Columns 48–54: unit cell angle `γ` (degrees).
        pub const GAMMA: Range<usize> = 47..54;
        /// Columns 56–66: Hermann–Mauguin space-group symbol.
        pub const SPACE_GROUP: Range<usize> = 55..66;
    }

    /// Shared columns for `SCALE1–3`, `ORIGX1–3`, and `MTRIX1–3` rows.
    pub mod matrix {
        use std::ops::Range;
        /// Columns 8–10: `MTRIX` serial identifier.
        pub const SERIAL: Range<usize> = 7..10;
        /// Columns 11–20: matrix column 1.
        pub const M0: Range<usize> = 10..20;
        /// Columns 21–30: matrix column 2.
        pub const M1: Range<usize> = 20..30;
        /// Columns 31–40: matrix column 3.
        pub const M2: Range<usize> = 30..40;
        /// Columns 46–55: translation vector component.
        pub const T: Range<usize> = 45..55;
        /// Column 60: `MTRIX` `iGiven` flag (`1` = coordinates already present).
        pub const I_GIVEN: Range<usize> = 59..60;
    }

    /// `REMARK` record columns.
    pub mod remark {
        use std::ops::Range;
        /// Columns 8–10: remark number (e.g. `350`).
        pub const NUM: Range<usize> = 7..10;
        /// Column 12 onward: remark payload text.
        pub const BODY_START: usize = 11;
    }

    /// `SSBOND` record columns.
    pub mod ssbond {
        use std::ops::Range;
        /// Column 16: partner 1 chain ID.
        pub const CHAIN1: Range<usize> = 15..16;
        /// Columns 18–21: partner 1 residue sequence number.
        pub const SEQ1: Range<usize> = 17..21;
        /// Column 22: partner 1 insertion code.
        pub const INS1: usize = 21;
        /// Column 30: partner 2 chain ID.
        pub const CHAIN2: Range<usize> = 29..30;
        /// Columns 32–35: partner 2 residue sequence number.
        pub const SEQ2: Range<usize> = 31..35;
        /// Column 36: partner 2 insertion code.
        pub const INS2: usize = 35;
        /// Columns 60–65: partner 1 symmetry operator (`nijk`).
        pub const SYM1: Range<usize> = 59..65;
        /// Columns 67–72: partner 2 symmetry operator (`nijk`).
        pub const SYM2: Range<usize> = 66..72;
        /// Columns 74–78: disulfide bond length (Å).
        pub const LENGTH: Range<usize> = 73..78;
    }

    /// `LINK` record columns.
    pub mod link {
        use std::ops::Range;
        /// Columns 13–16: partner 1 atom name.
        pub const ATOM1: Range<usize> = 12..16;
        /// Column 17: partner 1 alternate location indicator.
        pub const ALT1: usize = 16;
        /// Column 22: partner 1 chain ID.
        pub const CHAIN1: Range<usize> = 21..22;
        /// Columns 23–26: partner 1 residue sequence number.
        pub const SEQ1: Range<usize> = 22..26;
        /// Column 27: partner 1 insertion code.
        pub const INS1: usize = 26;
        /// Columns 43–46: partner 2 atom name.
        pub const ATOM2: Range<usize> = 42..46;
        /// Column 47: partner 2 alternate location indicator.
        pub const ALT2: usize = 46;
        /// Column 52: partner 2 chain ID.
        pub const CHAIN2: Range<usize> = 51..52;
        /// Columns 53–56: partner 2 residue sequence number.
        pub const SEQ2: Range<usize> = 52..56;
        /// Column 57: partner 2 insertion code.
        pub const INS2: usize = 56;
        /// Columns 60–65: partner 1 symmetry operator (`nijk`).
        pub const SYM1: Range<usize> = 59..65;
        /// Columns 67–72: partner 2 symmetry operator (`nijk`).
        pub const SYM2: Range<usize> = 66..72;
        /// Columns 74–78: link length (Å).
        pub const LENGTH: Range<usize> = 73..78;
    }

    /// `CONECT` record columns.
    pub mod conect {
        use std::ops::Range;
        /// Columns 7–11: source atom serial number.
        pub const SRC: Range<usize> = 6..11;
        /// Columns 12–16, 17–21, 22–26, 27–31: up to 4 bonded neighbor atom serials.
        pub const NEIGHBORS: [Range<usize>; 4] = [11..16, 16..21, 21..26, 26..31];
    }

    /// `HELIX` record columns.
    pub mod helix {
        use std::ops::Range;
        /// Column 20: initial residue chain ID.
        pub const CHAIN: Range<usize> = 19..20;
        /// Columns 22–25: initial residue sequence number.
        pub const START_SEQ: Range<usize> = 21..25;
        /// Columns 34–37: terminal residue sequence number.
        pub const END_SEQ: Range<usize> = 33..37;
        /// Columns 39–40: helix class integer (1 = α, 3 = π, 5 = 3₁₀, 6 = LH-α, 9–10 = PP).
        pub const CLASS: Range<usize> = 38..40;
    }

    /// `SHEET` record columns.
    pub mod sheet {
        use std::ops::Range;
        /// Column 22: initial residue chain ID.
        pub const CHAIN: Range<usize> = 21..22;
        /// Columns 23–26: initial residue sequence number.
        pub const START_SEQ: Range<usize> = 22..26;
        /// Columns 34–37: terminal residue sequence number.
        pub const END_SEQ: Range<usize> = 33..37;
    }
}

/// Parses legacy fixed-column PDB text into a [`Structure`] with default [`ReadOptions`].
pub fn read_pdb(name: &str, text: &str) -> Result<Structure> {
    read_pdb_with(name, text, &ReadOptions::default())
}

/// Parses legacy fixed-column PDB text into a [`Structure`] with custom [`ReadOptions`].
pub fn read_pdb_with(name: &str, text: &str, options: &ReadOptions) -> Result<Structure> {
    reader::read(name, text, options)
}

/// Serializes `structure` as legacy fixed-column PDB v3.30 text.
pub fn write_pdb(structure: &Structure) -> Result<String> {
    writer::write(structure)
}

/// Serializes `structure` as legacy fixed-column PDB v3.30 text with custom [`WriteOptions`],
/// returning both the formatted text and a [`crate::io::WriteReport`] of any warnings.
pub fn write_pdb_with(structure: &Structure, options: &WriteOptions) -> Result<WriteOutput> {
    writer::write_with(structure, options)
}

/// Inspects `structure` and returns any [`WriteWarning`]s that would be emitted when exporting to
/// legacy PDB v3.30.
pub fn check_pdb_warnings(structure: &Structure) -> Vec<WriteWarning> {
    writer::collect_warnings(structure)
}

/// Reads fixed-column `HELIX` and `SHEET` records into [`DepositedSecStruct`] spans.
pub fn parse_deposited_sec_struct(text: &str) -> Vec<DepositedSecStruct> {
    text.lines()
        .filter_map(|line| {
            let field = |r: std::ops::Range<usize>| line.get(r).map(str::trim);
            let (chain, start, end, kind) = if line.starts_with("HELIX ") {
                let helix_class =
                    field(cols::helix::CLASS).map_or(HelixClass::Other, parse_helix_class);
                (
                    field(cols::helix::CHAIN)?,
                    field(cols::helix::START_SEQ)?,
                    field(cols::helix::END_SEQ)?,
                    DepositedSecStructKind::Helix(helix_class),
                )
            } else if line.starts_with("SHEET ") {
                (
                    field(cols::sheet::CHAIN)?,
                    field(cols::sheet::START_SEQ)?,
                    field(cols::sheet::END_SEQ)?,
                    DepositedSecStructKind::Sheet,
                )
            } else {
                return None;
            };
            let start: i32 = start.parse().ok()?;
            let end: i32 = end.parse().ok()?;
            Some(DepositedSecStruct {
                chain_id: ChainName::new(chain),
                start_seq: start.min(end),
                end_seq: start.max(end),
                kind,
            })
        })
        .collect()
}

/// Maps a PDB `HELIX` class (columns 39–40) to a [`HelixClass`].
fn parse_helix_class(class: &str) -> HelixClass {
    match class.parse::<u8>() {
        Ok(1) => HelixClass::Alpha,
        Ok(3) => HelixClass::Pi,
        Ok(5) => HelixClass::ThreeTen,
        Ok(6) => HelixClass::LeftHandedAlpha,
        Ok(9 | 10) => HelixClass::PolyProline,
        _ => HelixClass::Other,
    }
}
