//! Multi-format structure reading, writing, and transparent gzip decoding.
//!
//! ## Summary
//! Entry points for loading a [`Structure`] from disk ([`read_file`]), in-memory bytes
//! ([`read_bytes`]), or decoded text ([`read_str`]), dispatching on [`StructureFormat`].
//! Transparently detects and decompresses gzip streams via [`decode_text`].
//!
//! ## Considerations
//! - **Pure data in, pure data out**: Reading from bytes works identically on native and `wasm32`
//!   targets without filesystem assumptions.
//! - **Temporary backend**: While the native STAR/mmCIF and fixed-column PDB parsers are built,
//!   parsing delegates through `io::pdbtbx_bridge` (gated on `feature = "pdbtbx-backend"`).
//!   Deposited secondary-structure spans (`_struct_conf`, `_struct_sheet_range`, `HELIX`, `SHEET`)
//!   are already parsed natively here so downstream crates never re-scan raw structure text.
//!
//! ## References
//! - Official PDBx/mmCIF specification: https://mmcif.wwpdb.org/pdbx-mmcif-home-page.html
//! - Deutsch, P. (1996). GZIP file format specification version 4.3 (RFC 1952).
//!   https://doi.org/10.17487/RFC1952
//!
//! ## TODO
//! - Replace `pdbtbx_bridge` with native STAR/mmCIF and PDB parsers (explicit `_struct_conn`,
//!   `CONECT`, `LINK`, `SSBOND`, `_entity*`, `_pdbx_struct_assembly*`, inline `_chem_comp_*`).
//! - Implement writers ([`write_string`], [`write_file`]) for lossless format conversion.
//! - Add structured parse error types and strict vs. lenient diagnostic modes.
//! - Add future format modules (BinaryCIF `.bcif`, GROMACS `.gro`/`.xtc`, optional `chematic`
//!   SMILES/MOL/MOL2).

pub mod mmcif;
pub mod pdb;
#[cfg(feature = "pdbtbx-backend")]
mod pdbtbx_bridge;

use std::io::Read as _;
use std::path::Path;

use crate::model::Structure;

/// First two bytes of every gzip stream (RFC 1952).
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Supported structure file formats.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum StructureFormat {
    /// Legacy fixed-column PDB (`.pdb`, `.pdb1`, `.ent`).
    Pdb,
    /// PDBx/mmCIF (`.cif`, `.mmcif`).
    Mmcif,
}

impl StructureFormat {
    /// Recognized lowercase file extensions (each optionally followed by `.gz`).
    pub const EXTENSIONS: [(&str, Self); 5] = [
        ("pdb", Self::Pdb),
        ("pdb1", Self::Pdb),
        ("ent", Self::Pdb),
        ("cif", Self::Mmcif),
        ("mmcif", Self::Mmcif),
    ];

    /// Infers the format from a file name, case-insensitively, ignoring a trailing `.gz`.
    pub fn from_file_name(name: &str) -> Option<Self> {
        let lower = name.to_ascii_lowercase();
        let ext = Path::new(strip_gz(&lower)).extension()?.to_str()?;
        Self::EXTENSIONS.iter().find(|(e, _)| *e == ext).map(|&(_, format)| format)
    }
}

/// Decodes raw structure bytes (plain UTF-8 or gzipped) into a UTF-8 string.
pub fn decode_text(name: &str, bytes: &[u8]) -> Result<String, String> {
    if bytes.starts_with(&GZIP_MAGIC) {
        let mut text = String::new();
        flate2::read::MultiGzDecoder::new(bytes)
            .read_to_string(&mut text)
            .map_err(|e| format!("Failed to decompress {name}: {e}"))?;
        Ok(text)
    } else {
        String::from_utf8(bytes.to_vec()).map_err(|e| format!("{name} is not UTF-8 text: {e}"))
    }
}

/// Reads a structure file from disk (plain or gzipped), inferring its format from the file name.
pub fn read_file(path: impl AsRef<Path>) -> Result<Structure, String> {
    let path = path.as_ref();
    let bytes =
        std::fs::read(path).map_err(|e| format!("Failed to read {}: {e}", path.display()))?;
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default();
    read_bytes(name, &bytes)
}

/// Reads a structure from in-memory bytes (plain or gzipped), inferring format from `name`.
pub fn read_bytes(name: &str, bytes: &[u8]) -> Result<Structure, String> {
    let format = StructureFormat::from_file_name(name).ok_or_else(|| {
        let expected: Vec<String> =
            StructureFormat::EXTENSIONS.iter().map(|(ext, _)| format!(".{ext}")).collect();
        format!(
            "{name}: unrecognized structure file extension (expected {}, optionally .gz)",
            expected.join(", ")
        )
    })?;
    let text = decode_text(name, bytes)?;
    read_str(name, &text, format)
}

/// Parses already-decoded UTF-8 structure text of a known [`StructureFormat`].
pub fn read_str(name: &str, text: &str, format: StructureFormat) -> Result<Structure, String> {
    match format {
        StructureFormat::Pdb => pdb::read_pdb(name, text),
        StructureFormat::Mmcif => mmcif::read_mmcif(name, text),
    }
}

/// Placeholder: serializes `structure` into the requested text [`StructureFormat`].
pub fn write_string(structure: &Structure, format: StructureFormat) -> Result<String, String> {
    match format {
        StructureFormat::Pdb => pdb::write_pdb(structure),
        StructureFormat::Mmcif => mmcif::write_mmcif(structure),
    }
}

/// Placeholder: writes `structure` to `path`, inferring format from the file extension.
pub fn write_file(structure: &Structure, path: impl AsRef<Path>) -> Result<(), String> {
    let path = path.as_ref();
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default();
    let format = StructureFormat::from_file_name(name)
        .ok_or_else(|| format!("{name}: unrecognized output structure file extension"))?;
    let text = write_string(structure, format)?;
    std::fs::write(path, text).map_err(|e| format!("Failed to write {}: {e}", path.display()))
}

/// Strips a trailing `.gz`, case-insensitively.
pub(crate) fn strip_gz(name: &str) -> &str {
    let stem_len = name.len().saturating_sub(3);
    match name.get(stem_len..) {
        Some(ext) if ext.eq_ignore_ascii_case(".gz") => &name[..stem_len],
        _ => name,
    }
}

/// Derives a default structure name from a file name (`1TRZ.cif.gz` → `"1TRZ"`).
#[cfg_attr(not(feature = "pdbtbx-backend"), allow(dead_code))]
pub(crate) fn structure_name(name: &str) -> String {
    Path::new(strip_gz(name))
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("structure")
        .to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn format_from_file_name() {
        use StructureFormat::{Mmcif, Pdb};
        for (name, format) in [
            ("1abc.pdb", Some(Pdb)),
            ("pdb1abc.ent.gz", Some(Pdb)),
            ("1ABC.PDB1", Some(Pdb)),
            ("1abc.cif.gz", Some(Mmcif)),
            ("1abc.MMCIF", Some(Mmcif)),
            ("1abc.gz", None),
            ("session.json", None),
        ] {
            assert_eq!(StructureFormat::from_file_name(name), format, "{name}");
        }
    }
}
