//! Legacy fixed-column PDB (`.pdb` / `.pdb1` / `.ent`) reader and writer.
//!
//! ## Summary
//! Parses legacy PDB text into a [`Structure`] ([`read_pdb`], [`read_pdb_with`]), including native
//! parsing of `HELIX` and `SHEET` deposited secondary-structure records.
//!
//! ## Considerations
//! Coordinate parsing currently delegates to the temporary `pdbtbx` bridge while the native
//! fixed-column PDB parser (Step 3) is developed.
//!
//! ## References
//! - wwPDB PDB File Format v3.30: https://www.wwpdb.org/documentation/file-format-content/format33/v3.3.html
//!
//! ## TODO
//! - Implement a native fixed-column PDB reader covering `ATOM`/`HETATM` (including hybrid-36
//!   serials/resSeq and safe element fallback), `MODEL`/`ENDMDL`, `TER`, `CONECT`, `LINK`,
//!   `SSBOND`, `CRYST1` (including `H 3`!), `SCALE1-3`, `ORIGX1-3`, `MTRIX1-3`, and `REMARK 350`.
//! - Implement [`write_pdb`] for format conversion.

use std::ops::Range;

use crate::error::{Result, StructureError};
use crate::io::{ReadOptions, StructureFormat, structure_name};
use crate::model::{ChainName, DepositedSecStruct, DepositedSecStructKind, HelixClass, Structure};

/// Parses legacy fixed-column PDB text into a [`Structure`] with default [`ReadOptions`].
pub fn read_pdb(name: &str, text: &str) -> Result<Structure> {
    read_pdb_with(name, text, &ReadOptions::default())
}

/// Parses legacy fixed-column PDB text into a [`Structure`] with custom [`ReadOptions`].
pub fn read_pdb_with(name: &str, text: &str, options: &ReadOptions) -> Result<Structure> {
    if !options.sections.atoms {
        let mut structure = Structure { name: structure_name(name), ..Structure::default() };
        if options.sections.secondary_structure {
            structure.deposited_sec_struct = parse_deposited_sec_struct(text);
        }
        return Ok(structure);
    }

    #[cfg(feature = "pdbtbx-backend")]
    {
        let mut structure =
            crate::io::pdbtbx_bridge::parse_via_pdbtbx(name, text, StructureFormat::Pdb, options)?;
        if options.sections.secondary_structure {
            structure.deposited_sec_struct = parse_deposited_sec_struct(text);
        }
        Ok(structure)
    }

    #[cfg(not(feature = "pdbtbx-backend"))]
    {
        let _ = (name, text, StructureFormat::Pdb, options);
        Err(StructureError::Unsupported {
            feature: "native PDB coordinate reader not yet implemented (enable `pdbtbx-backend`)"
                .to_owned(),
        })
    }
}

/// Placeholder: serializes `structure` as legacy fixed-column PDB text.
pub fn write_pdb(_structure: &Structure) -> Result<String> {
    Err(StructureError::Unsupported { feature: "PDB writer is planned for Step 4".to_owned() })
}

/// Reads fixed-column `HELIX` and `SHEET` records into [`DepositedSecStruct`] spans.
pub fn parse_deposited_sec_struct(text: &str) -> Vec<DepositedSecStruct> {
    text.lines()
        .filter_map(|line| {
            let field = |cols: Range<usize>| line.get(cols).map(str::trim);
            let (chain, start, end, kind) = if line.starts_with("HELIX ") {
                let helix_class = field(38..40).map_or(HelixClass::Other, parse_helix_class);
                (
                    field(19..20)?,
                    field(21..25)?,
                    field(33..37)?,
                    DepositedSecStructKind::Helix(helix_class),
                )
            } else if line.starts_with("SHEET ") {
                (field(21..22)?, field(22..26)?, field(33..37)?, DepositedSecStructKind::Sheet)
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
