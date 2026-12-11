//! Legacy fixed-column PDB (`.pdb` / `.pdb1` / `.ent`) reader and writer.
//!
//! ## Summary
//! Parses legacy PDB text into a [`Structure`] ([`read_pdb`]), including native parsing of
//! `HELIX` and `SHEET` deposited secondary-structure records.
//!
//! ## Considerations
//! Coordinates and basic metadata currently delegate to the temporary `pdbtbx` bridge while the
//! native fixed-column PDB parser is developed.
//!
//! ## References
//! - wwPDB PDB File Format v3.30: https://www.wwpdb.org/documentation/file-format-content/format33/v3.3.html
//!
//! ## TODO
//! - Implement a native fixed-column PDB reader covering `ATOM`/`HETATM` (including hybrid-36
//!   serials/resSeq and safe element fallback), `MODEL`/`ENDMDL`, `TER`, `CONECT`, `LINK`,
//!   `SSBOND`, `CRYST1`, `SCALE1-3`, `ORIGX1-3`, `MTRIX1-3`, and `REMARK 350`.
//! - Implement [`write_pdb`] for format conversion.

use std::ops::Range;

use crate::io::StructureFormat;
use crate::model::{ChainName, DepositedSecStruct, DepositedSecStructKind, HelixClass, Structure};

/// Parses legacy fixed-column PDB text into a [`Structure`].
pub fn read_pdb(name: &str, text: &str) -> Result<Structure, String> {
    #[cfg(feature = "pdbtbx-backend")]
    {
        let mut structure =
            crate::io::pdbtbx_bridge::parse_via_pdbtbx(name, text, StructureFormat::Pdb)?;
        structure.deposited_sec_struct = parse_deposited_sec_struct(text);
        Ok(structure)
    }

    #[cfg(not(feature = "pdbtbx-backend"))]
    {
        let _ = (name, text, StructureFormat::Pdb);
        Err("Native PDB parser not yet implemented (enable `pdbtbx-backend`)".to_owned())
    }
}

/// Placeholder: serializes `structure` as legacy fixed-column PDB text.
pub fn write_pdb(_structure: &Structure) -> Result<String, String> {
    todo!("PDB writer is planned for v0.4")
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
