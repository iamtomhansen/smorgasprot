//! PDBx/mmCIF (`.cif` / `.mmcif`) reader and writer.
//!
//! ## Summary
//! Parses PDBx/mmCIF text into a [`Structure`] ([`read_mmcif`]), including native parsing of
//! deposited secondary-structure loops (`_struct_conf` and `_struct_sheet_range`).
//!
//! ## Considerations
//! Coordinates and basic metadata currently delegate to the temporary `pdbtbx` bridge while the
//! native STAR/mmCIF tokenizer and table reader are developed.
//!
//! ## References
//! - Official PDBx/mmCIF dictionary: https://mmcif.wwpdb.org/pdbx-mmcif-home-page.html
//!
//! ## TODO
//! - Implement a spec-compliant STAR/mmCIF tokenizer (single/double quotes, `;`-delimited
//!   multiline fields, `#` comments, `?`/`.` nulls, arbitrary column order).
//! - Parse `_atom_site` (preserving both `label_*` and `auth_*`, `label_alt_id`,
//!   `pdbx_PDB_model_num`, `pdbx_formal_charge`), `_struct_conn` (including `ptnr*_symmetry`),
//!   `_entity*`, `_cell`, `_symmetry`, `_atom_sites.fract_transf_*`, `_pdbx_struct_assembly*`,
//!   `_pdbx_struct_oper_list`, and inline `_chem_comp_*` blocks.
//! - Implement [`write_mmcif`] for round-trip mmCIF export.

use crate::io::StructureFormat;
use crate::model::{ChainName, DepositedSecStruct, DepositedSecStructKind, HelixClass, Structure};

/// Parses PDBx/mmCIF text into a [`Structure`].
pub fn read_mmcif(name: &str, text: &str) -> Result<Structure, String> {
    #[cfg(feature = "pdbtbx-backend")]
    {
        let mut structure =
            crate::io::pdbtbx_bridge::parse_via_pdbtbx(name, text, StructureFormat::Mmcif)?;
        structure.deposited_sec_struct = parse_deposited_sec_struct(text);
        Ok(structure)
    }

    #[cfg(not(feature = "pdbtbx-backend"))]
    {
        let _ = (name, text, StructureFormat::Mmcif);
        Err("Native mmCIF parser not yet implemented (enable `pdbtbx-backend`)".to_owned())
    }
}

/// Placeholder: serializes `structure` as PDBx/mmCIF text.
pub fn write_mmcif(_structure: &Structure) -> Result<String, String> {
    todo!("mmCIF writer is planned for v0.4")
}

/// Reads `_struct_conf` and `_struct_sheet_range` loops into [`DepositedSecStruct`] spans.
pub fn parse_deposited_sec_struct(text: &str) -> Vec<DepositedSecStruct> {
    let mut spans = Vec::new();
    let mut lines = text.lines().peekable();
    while let Some(line) = lines.next() {
        if line.trim() != "loop_" {
            continue;
        }

        let mut headers = Vec::new();
        while let Some(header) = lines.next_if(|l| l.trim_start().starts_with('_')) {
            headers.push(header.trim());
        }

        let is_sheet = headers.iter().any(|h| h.starts_with("_struct_sheet_range."));
        let prefix = if is_sheet {
            "_struct_sheet_range."
        } else if headers.iter().any(|h| h.starts_with("_struct_conf.")) {
            "_struct_conf."
        } else {
            continue;
        };
        let column = |name: &str| headers.iter().position(|h| h.strip_prefix(prefix) == Some(name));

        let (Some(chain_col), Some(beg_col), Some(end_col)) = (
            column("beg_auth_asym_id").or_else(|| column("beg_label_asym_id")),
            column("beg_auth_seq_id").or_else(|| column("beg_label_seq_id")),
            column("end_auth_seq_id").or_else(|| column("end_label_seq_id")),
        ) else {
            continue;
        };
        let type_col = column("conf_type_id");

        while let Some(row) = lines.next_if(|l| {
            let l = l.trim();
            !(l.is_empty() || l.starts_with('#') || l.starts_with('_') || l.starts_with("loop_"))
        }) {
            let tokens = tokenize_cif_row(row.trim());
            let kind = if is_sheet {
                Some(DepositedSecStructKind::Sheet)
            } else {
                type_col.and_then(|col| tokens.get(col)).and_then(|t| parse_conf_type(t))
            };

            if let (Some(kind), Some(chain), Some(Ok(start)), Some(Ok(end))) = (
                kind,
                tokens.get(chain_col),
                tokens.get(beg_col).map(|t| t.parse::<i32>()),
                tokens.get(end_col).map(|t| t.parse::<i32>()),
            ) {
                spans.push(DepositedSecStruct {
                    chain_id: ChainName::new(*chain),
                    start_seq: start.min(end),
                    end_seq: start.max(end),
                    kind,
                });
            }
        }
    }
    spans
}

/// Splits one single-line mmCIF loop row into whitespace-separated, optionally quoted tokens.
fn tokenize_cif_row(line: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let bytes = line.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        if bytes[i] == b'\'' || bytes[i] == b'"' {
            let quote = bytes[i];
            i += 1;
            let start = i;
            while i < bytes.len() && bytes[i] != quote {
                i += 1;
            }
            out.push(&line[start..i]);
            if i < bytes.len() {
                i += 1;
            }
        } else {
            let start = i;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            out.push(&line[start..i]);
        }
    }
    out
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
