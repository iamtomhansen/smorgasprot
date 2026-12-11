//! PDBx/mmCIF (`.cif` / `.mmcif`) lexer, zero-copy document layer, native reader, and writer.
//!
//! ## Summary
//! Facade for all PDBx/mmCIF I/O:
//! - [`lexer`] — zero-copy STAR / CIF 1.1 tokenizer with [`crate::error::DocSpan`] tracking.
//! - [`document`] — lossless [`CifDocument`] / [`CifBlock`] / [`CifCategory`] tables with
//!   zero-allocation filtered scanning for high-throughput metadata queries.
//! - [`reader`] — native [`CifBlock`] → [`Structure`] builder honoring [`ReadOptions`].
//! - [`writer`] — native [`Structure`] → PDBx/mmCIF (STAR / CIF 1.1) serializer.
//! - [`read_mmcif`] / [`read_mmcif_with`] / [`write_mmcif`] — full round-trip mmCIF I/O with zero
//!   external parser dependencies.
//!
//! ## Considerations
//! PDBx/mmCIF reading and writing are 100% native with zero external structure-parsing
//! dependencies.
//!
//! ## References
//! - Official PDBx/mmCIF dictionary: https://mmcif.wwpdb.org/pdbx-mmcif-home-page.html

pub mod document;
pub mod lexer;
pub mod reader;
pub mod writer;

pub use document::{CifBlock, CifCategory, CifDocument, CifRow, CifValue};
pub use reader::build_structure_from_block;

use crate::error::{Result, Strictness};
use crate::io::{ReadOptions, WriteOptions, WriteOutput, WriteReport};
use crate::model::{ChainName, DepositedSecStruct, DepositedSecStructKind, HelixClass, Structure};

/// Parses PDBx/mmCIF text into a [`Structure`] with default [`ReadOptions`].
pub fn read_mmcif(name: &str, text: &str) -> Result<Structure> {
    read_mmcif_with(name, text, &ReadOptions::default())
}

/// Parses PDBx/mmCIF text into a [`Structure`] with custom [`ReadOptions`].
pub fn read_mmcif_with(name: &str, text: &str, options: &ReadOptions) -> Result<Structure> {
    reader::read(name, text, options)
}

/// Serializes `structure` as valid PDBx/mmCIF (STAR / CIF 1.1) text.
pub fn write_mmcif(structure: &Structure) -> Result<String> {
    writer::write(structure)
}

/// Serializes `structure` as lossless PDBx/mmCIF text with custom [`WriteOptions`], returning
/// both the text and an empty [`WriteReport`].
pub fn write_mmcif_with(structure: &Structure, _options: &WriteOptions) -> Result<WriteOutput> {
    Ok(WriteOutput { text: writer::write(structure)?, report: WriteReport::default() })
}

/// Reads `_struct_conf` and `_struct_sheet_range` categories via [`CifDocument::parse_filtered`]
/// into [`DepositedSecStruct`] spans.
pub fn parse_deposited_sec_struct(
    name: &str,
    text: &str,
    strictness: Strictness,
) -> Result<Vec<DepositedSecStruct>> {
    let doc = CifDocument::parse_filtered(name, text, strictness, |cat| {
        cat.eq_ignore_ascii_case("struct_conf") || cat.eq_ignore_ascii_case("struct_sheet_range")
    })?;
    let Some(block) = doc.first_block() else {
        return Ok(Vec::new());
    };
    Ok(extract_sec_struct_from_block(block))
}

/// Extracts [`DepositedSecStruct`] spans from an already-parsed [`CifBlock`].
pub fn extract_sec_struct_from_block(block: &CifBlock<'_>) -> Vec<DepositedSecStruct> {
    let mut spans = Vec::new();
    for (cat_name, is_sheet) in [("struct_conf", false), ("struct_sheet_range", true)] {
        let Some(cat) = block.category(cat_name) else {
            continue;
        };
        let (Some(chain_col), Some(beg_col), Some(end_col)) = (
            cat.col_index("beg_auth_asym_id").or_else(|| cat.col_index("beg_label_asym_id")),
            cat.col_index("beg_auth_seq_id").or_else(|| cat.col_index("beg_label_seq_id")),
            cat.col_index("end_auth_seq_id").or_else(|| cat.col_index("end_label_seq_id")),
        ) else {
            continue;
        };
        let type_col = cat.col_index("conf_type_id");
        let class_col = cat.col_index("pdbx_PDB_helix_class");

        for row in cat.rows() {
            let kind = if is_sheet {
                Some(DepositedSecStructKind::Sheet)
            } else {
                let pdb_class = class_col.and_then(|c| row.str(c));
                type_col.and_then(|c| row.str(c)).and_then(|t| parse_conf_type(t, pdb_class))
            };
            if let (Some(kind), Some(chain), Some(Ok(start)), Some(Ok(end))) = (
                kind,
                row.str(chain_col),
                row.parse::<i32>(beg_col),
                row.parse::<i32>(end_col),
            ) {
                spans.push(DepositedSecStruct {
                    chain_id: ChainName::new(chain),
                    start_seq: start.min(end),
                    end_seq: start.max(end),
                    kind,
                });
            }
        }
    }
    spans
}

/// Interprets an mmCIF `_struct_conf.conf_type_id`, consulting `_struct_conf.pdbx_PDB_helix_class`
/// when the deposited `conf_type_id` is generic (`HELX_P` / `HELX_N`).
fn parse_conf_type(value: &str, pdb_helix_class: Option<&str>) -> Option<DepositedSecStructKind> {
    let value = value.to_ascii_uppercase();
    let helix_class = match value.as_str() {
        "HELX_RH_AL_P" => HelixClass::Alpha,
        "HELX_RH_3T_P" => HelixClass::ThreeTen,
        "HELX_RH_PI_P" => HelixClass::Pi,
        "HELX_LH_AL_P" => HelixClass::LeftHandedAlpha,
        "HELX_RH_PP_P" | "HELX_LH_PP_P" => HelixClass::PolyProline,
        "STRN" => return Some(DepositedSecStructKind::Sheet),
        "BEND" => return Some(DepositedSecStructKind::Bend),
        _ if value.starts_with("TURN") => return Some(DepositedSecStructKind::Turn),
        _ if value.starts_with("HELX") => match pdb_helix_class.and_then(|s| s.parse::<u8>().ok()) {
            Some(1) => HelixClass::Alpha,
            Some(3) => HelixClass::Pi,
            Some(5) => HelixClass::ThreeTen,
            Some(6) => HelixClass::LeftHandedAlpha,
            Some(9 | 10) => HelixClass::PolyProline,
            _ => HelixClass::Other,
        },
        _ => return None,
    };
    Some(DepositedSecStructKind::Helix(helix_class))
}
