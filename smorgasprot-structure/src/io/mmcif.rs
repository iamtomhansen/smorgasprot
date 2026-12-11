//! PDBx/mmCIF (`.cif` / `.mmcif`) lexer, zero-copy document layer, reader, and writer.
//!
//! ## Summary
//! Facade for all PDBx/mmCIF I/O:
//! - [`lexer`] — zero-copy STAR / CIF 1.1 tokenizer with [`crate::error::Span`] tracking.
//! - [`document`] — lossless [`CifDocument`] / [`CifBlock`] / [`CifCategory`] tables with
//!   zero-allocation filtered scanning for high-throughput metadata queries.
//! - [`read_mmcif`] / [`read_mmcif_with`] — parses mmCIF text into a [`Structure`].
//! - [`parse_deposited_sec_struct`] — extracts `_struct_conf` and `_struct_sheet_range` spans via
//!   [`CifDocument`].
//!
//! ## Considerations
//! Coordinate/topology assembly currently delegates to `io::pdbtbx_bridge` (when `atoms` are
//! requested and `pdbtbx-backend` is enabled) while `io::mmcif::reader` (Step 2) is built on top
//! of [`document`]. Metadata-only reads already run purely through [`CifDocument::parse_filtered`]
//! with zero `pdbtbx` involvement.
//!
//! ## References
//! - Official PDBx/mmCIF dictionary: https://mmcif.wwpdb.org/pdbx-mmcif-home-page.html
//!
//! ## TODO
//! - Add `io::mmcif::reader` (Step 2) to populate `Structure` natively from `CifDocument`
//!   (`_atom_site`, `_struct_conn`, `_entity*`, `_cell`, `_symmetry`, `_pdbx_struct_assembly*`,
//!   `_ma_qa_metric_local`, inline `_chem_comp_*`) and remove `pdbtbx_bridge`.
//! - Add `io::mmcif::writer` (Step 4) for round-trip mmCIF export.

pub mod document;
pub mod lexer;

pub use document::{CifBlock, CifCategory, CifDocument, CifRow, CifValue};

use crate::error::{Result, Strictness, StructureError};
use crate::io::{ReadOptions, StructureFormat, structure_name};
use crate::model::{ChainName, DepositedSecStruct, DepositedSecStructKind, HelixClass, Structure};

/// Parses PDBx/mmCIF text into a [`Structure`] with default [`ReadOptions`].
pub fn read_mmcif(name: &str, text: &str) -> Result<Structure> {
    read_mmcif_with(name, text, &ReadOptions::default())
}

/// Parses PDBx/mmCIF text into a [`Structure`] with custom [`ReadOptions`].
pub fn read_mmcif_with(name: &str, text: &str, options: &ReadOptions) -> Result<Structure> {
    // 1. Metadata-only fast path: skip pdbtbx completely when coordinates are not requested.
    if !options.sections.atoms {
        let mut structure = Structure { name: structure_name(name), ..Structure::default() };
        if options.sections.secondary_structure {
            structure.deposited_sec_struct =
                parse_deposited_sec_struct(name, text, options.strictness)?;
        }
        return Ok(structure);
    }

    // 2. Temporary coordinate backend while native `io::mmcif::reader` is built in Step 2.
    #[cfg(feature = "pdbtbx-backend")]
    {
        let mut structure =
            crate::io::pdbtbx_bridge::parse_via_pdbtbx(name, text, StructureFormat::Mmcif, options)?;
        if options.sections.secondary_structure {
            structure.deposited_sec_struct =
                parse_deposited_sec_struct(name, text, options.strictness)?;
        }
        Ok(structure)
    }

    #[cfg(not(feature = "pdbtbx-backend"))]
    {
        let _ = (name, text, StructureFormat::Mmcif, options);
        Err(StructureError::Unsupported {
            feature: "native mmCIF coordinate reader not yet implemented (enable `pdbtbx-backend`)"
                .to_owned(),
        })
    }
}

/// Placeholder: serializes `structure` as PDBx/mmCIF text.
pub fn write_mmcif(_structure: &Structure) -> Result<String> {
    Err(StructureError::Unsupported { feature: "mmCIF writer is planned for Step 4".to_owned() })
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

        for row in cat.rows() {
            let kind = if is_sheet {
                Some(DepositedSecStructKind::Sheet)
            } else {
                type_col.and_then(|c| row.str(c)).and_then(parse_conf_type)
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

/// Interprets an mmCIF `_struct_conf.conf_type_id`.
fn parse_conf_type(value: &str) -> Option<DepositedSecStructKind> {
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
        _ if value.starts_with("HELX") => HelixClass::Other,
        _ => return None,
    };
    Some(DepositedSecStructKind::Helix(helix_class))
}
