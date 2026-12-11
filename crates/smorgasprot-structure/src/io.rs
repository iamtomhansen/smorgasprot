//! Multi-format structure reading, writing, read-level controls, and transparent gzip decoding.
//!
//! ## Summary
//! Entry points for loading a [`Structure`] from disk ([`read_file`], [`read_file_with`]),
//! in-memory bytes ([`read_bytes`], [`read_bytes_with`]), or decoded text ([`read_str`],
//! [`read_str_with`]), dispatching on [`StructureFormat`] and customized by [`ReadOptions`] /
//! [`ReadSections`]. Transparently detects and decompresses gzip streams via [`decode_text`].
//!
//! ## Considerations
//! - **Customizable read levels**: [`ReadSections`] lets callers load only what they need—from
//!   [`ReadSections::METADATA_ONLY`] (skipping `_atom_site` entirely during high-throughput
//!   database scans) to [`ReadSections::COORDINATES_ONLY`] (fast coordinate/ML extraction) to
//!   [`ReadSections::ALL`] (full lossless parsing).
//! - **Pure data in, pure data out**: Reading from bytes works identically on native and `wasm32`
//!   targets without filesystem assumptions.
//! - **100% native parsers**: Both PDBx/mmCIF ([`mmcif`]) and legacy PDB ([`pdb`]) are parsed
//!   natively with zero external structure-parsing dependencies.
//!
//! ## References
//! - Official PDBx/mmCIF specification: https://mmcif.wwpdb.org/pdbx-mmcif-home-page.html
//! - Deutsch, P. (1996). GZIP file format specification version 4.3 (RFC 1952).
//!   https://doi.org/10.17487/RFC1952
//!
//! ## TODO
//! - Add future format modules (BinaryCIF `.bcif`, GROMACS `.gro`/`.xtc`, optional `chematic`
//!   SMILES/MOL/MOL2).

pub mod mmcif;
pub mod pdb;

use std::fmt;
use std::io::Read as _;
use std::path::Path;

use crate::error::{Result, Strictness, StructureError, WriteWarning};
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

impl fmt::Display for StructureFormat {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Pdb => f.write_str("PDB"),
            Self::Mmcif => f.write_str("mmCIF"),
        }
    }
}

/// Fine-grained toggles controlling which sections of a structure file are parsed into
/// [`Structure`].
///
/// Use presets such as [`ReadSections::ALL`], [`ReadSections::COORDINATES_ONLY`], or
/// [`ReadSections::METADATA_ONLY`], or customize individual fields directly.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct ReadSections {
    /// Atomic coordinates, topology, B-factors, and occupancies (`_atom_site` / `ATOM`+`HETATM`).
    pub atoms: bool,
    /// Deposited connectivity (`_struct_conn` / `CONECT` / `LINK` / `SSBOND`).
    pub connections: bool,
    /// Deposited secondary structure (`_struct_conf`, `_struct_sheet_range` / `HELIX`, `SHEET`).
    pub secondary_structure: bool,
    /// Entity and canonical polymer sequence tables (`_entity`, `_entity_poly`, `_entity_poly_seq`).
    pub entities: bool,
    /// Crystallographic unit cell, space group, `SCALE`/`ORIGX`, and NCS (`_cell`, `_symmetry`, etc.).
    pub crystal: bool,
    /// Biological assembly definitions (`_pdbx_struct_assembly*`, `_pdbx_struct_oper_list`, `REMARK 350`).
    pub assemblies: bool,
    /// Embedded `_chem_comp*` definitions inside structure files (e.g. AF3/Boltz/Phenix ligands).
    pub inline_components: bool,
}

impl ReadSections {
    /// Parse every supported section (lossless default).
    pub const ALL: Self = Self {
        atoms: true,
        connections: true,
        secondary_structure: true,
        entities: true,
        crystal: true,
        assemblies: true,
        inline_components: true,
    };

    /// Parse only atomic topology and coordinates, skipping all metadata categories.
    pub const COORDINATES_ONLY: Self = Self {
        atoms: true,
        connections: false,
        secondary_structure: false,
        entities: false,
        crystal: false,
        assemblies: false,
        inline_components: false,
    };

    /// Parse experimental metadata, entities, secondary structure, crystal info, and assemblies,
    /// skipping `_atom_site` / `ATOM` coordinates for fast high-throughput database scans.
    pub const METADATA_ONLY: Self = Self {
        atoms: false,
        connections: false,
        secondary_structure: true,
        entities: true,
        crystal: true,
        assemblies: true,
        inline_components: true,
    };

    /// Parse only crystallographic unit cell, space group, and assembly definitions.
    pub const CRYSTAL_ONLY: Self = Self {
        atoms: false,
        connections: false,
        secondary_structure: false,
        entities: false,
        crystal: true,
        assemblies: true,
        inline_components: false,
    };

    /// Start with all sections disabled and enable specific fields individually.
    pub const NONE: Self = Self {
        atoms: false,
        connections: false,
        secondary_structure: false,
        entities: false,
        crystal: false,
        assemblies: false,
        inline_components: false,
    };

    /// Returns true if an mmCIF category name (without leading `_`) is needed for the enabled
    /// sections. Used by [`mmcif::CifDocument::parse_filtered`] to skip unneeded tables with zero
    /// allocation.
    pub fn matches_cif_category(&self, category: &str) -> bool {
        if category.eq_ignore_ascii_case("entry") {
            return true;
        }
        if self.atoms
            && (category.eq_ignore_ascii_case("atom_site")
                || category.eq_ignore_ascii_case("ma_qa_metric_local")
                || category.eq_ignore_ascii_case("ma_qa_metric"))
        {
            return true;
        }
        if self.connections && category.eq_ignore_ascii_case("struct_conn") {
            return true;
        }
        if self.secondary_structure
            && (category.eq_ignore_ascii_case("struct_conf")
                || category.eq_ignore_ascii_case("struct_sheet_range"))
        {
            return true;
        }
        if self.entities
            && (category.eq_ignore_ascii_case("entity")
                || category.eq_ignore_ascii_case("entity_poly")
                || category.eq_ignore_ascii_case("entity_poly_seq"))
        {
            return true;
        }
        if self.crystal
            && (category.eq_ignore_ascii_case("cell")
                || category.eq_ignore_ascii_case("symmetry")
                || category.eq_ignore_ascii_case("space_group")
                || category.eq_ignore_ascii_case("atom_sites")
                || category.eq_ignore_ascii_case("database_PDB_matrix")
                || category.eq_ignore_ascii_case("struct_ncs_oper"))
        {
            return true;
        }
        if self.assemblies
            && (category.eq_ignore_ascii_case("pdbx_struct_assembly")
                || category.eq_ignore_ascii_case("pdbx_struct_assembly_gen")
                || category.eq_ignore_ascii_case("pdbx_struct_oper_list"))
        {
            return true;
        }
        if self.inline_components
            && (category.eq_ignore_ascii_case("chem_comp")
                || category.eq_ignore_ascii_case("chem_comp_atom")
                || category.eq_ignore_ascii_case("chem_comp_bond"))
        {
            return true;
        }
        false
    }
}

impl Default for ReadSections {
    fn default() -> Self {
        Self::ALL
    }
}

/// Configuration controlling how structure files are parsed.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct ReadOptions {
    /// Which structural sections to populate on [`Structure`].
    pub sections: ReadSections,
    /// Maximum number of coordinate models/frames to load (`None` = load all models).
    pub max_models: Option<usize>,
    /// Strictness level for recoverable format anomalies.
    pub strictness: Strictness,
}

impl ReadOptions {
    /// Full lossless parsing with lenient recovery (same as [`Default::default`]).
    pub const fn full() -> Self {
        Self { sections: ReadSections::ALL, max_models: None, strictness: Strictness::Lenient }
    }

    /// Coordinates and atomic topology only (skips metadata categories).
    pub const fn coordinates_only() -> Self {
        Self {
            sections: ReadSections::COORDINATES_ONLY,
            max_models: None,
            strictness: Strictness::Lenient,
        }
    }

    /// Metadata only (skips `_atom_site` / `ATOM` records for fast database scans).
    pub const fn metadata_only() -> Self {
        Self {
            sections: ReadSections::METADATA_ONLY,
            max_models: None,
            strictness: Strictness::Lenient,
        }
    }

    /// Replaces the enabled [`ReadSections`].
    pub const fn with_sections(mut self, sections: ReadSections) -> Self {
        self.sections = sections;
        self
    }

    /// Limits parsing to at most `n` coordinate models/frames.
    pub const fn with_max_models(mut self, n: usize) -> Self {
        self.max_models = Some(n);
        self
    }

    /// Sets parser strictness ([`Strictness::Strict`] vs. [`Strictness::Lenient`]).
    pub const fn with_strictness(mut self, strictness: Strictness) -> Self {
        self.strictness = strictness;
        self
    }

    /// Toggles harvesting of embedded `_chem_comp_atom` / `_chem_comp_bond` blocks into
    /// [`Structure::inline_components`].
    pub const fn with_inline_components(mut self, enabled: bool) -> Self {
        self.sections.inline_components = enabled;
        self
    }
}

impl Default for ReadOptions {
    fn default() -> Self {
        Self::full()
    }
}

/// Decodes raw structure bytes (plain UTF-8 or gzipped) into a UTF-8 string.
pub fn decode_text(name: &str, bytes: &[u8]) -> Result<String> {
    if bytes.starts_with(&GZIP_MAGIC) {
        let mut text = String::new();
        flate2::read::MultiGzDecoder::new(bytes)
            .read_to_string(&mut text)
            .map_err(|source| StructureError::Decompress { name: name.to_owned(), source })?;
        Ok(text)
    } else {
        String::from_utf8(bytes.to_vec())
            .map_err(|source| StructureError::Utf8 { name: name.to_owned(), source })
    }
}

/// Reads a structure file from disk (plain or gzipped) with default [`ReadOptions`].
pub fn read_file(path: impl AsRef<Path>) -> Result<Structure> {
    read_file_with(path, &ReadOptions::default())
}

/// Reads a structure file from disk (plain or gzipped) with custom [`ReadOptions`].
pub fn read_file_with(path: impl AsRef<Path>, options: &ReadOptions) -> Result<Structure> {
    let path = path.as_ref();
    let bytes = std::fs::read(path)
        .map_err(|source| StructureError::Io { path: Some(path.to_path_buf()), source })?;
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default();
    read_bytes_with(name, &bytes, options)
}

/// Reads a structure from in-memory bytes (plain or gzipped) with default [`ReadOptions`].
pub fn read_bytes(name: &str, bytes: &[u8]) -> Result<Structure> {
    read_bytes_with(name, bytes, &ReadOptions::default())
}

/// Reads a structure from in-memory bytes (plain or gzipped) with custom [`ReadOptions`].
pub fn read_bytes_with(name: &str, bytes: &[u8], options: &ReadOptions) -> Result<Structure> {
    let format = StructureFormat::from_file_name(name)
        .ok_or_else(|| StructureError::UnknownFormat { name: name.to_owned() })?;
    let text = decode_text(name, bytes)?;
    read_str_with(name, &text, format, options)
}

/// Parses already-decoded UTF-8 structure text with default [`ReadOptions`].
pub fn read_str(name: &str, text: &str, format: StructureFormat) -> Result<Structure> {
    read_str_with(name, text, format, &ReadOptions::default())
}

/// Parses already-decoded UTF-8 structure text with custom [`ReadOptions`].
pub fn read_str_with(
    name: &str,
    text: &str,
    format: StructureFormat,
    options: &ReadOptions,
) -> Result<Structure> {
    match format {
        StructureFormat::Pdb => pdb::read_pdb_with(name, text, options),
        StructureFormat::Mmcif => mmcif::read_mmcif_with(name, text, options),
    }
}

/// Configuration controlling how structures are serialized.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub struct WriteOptions {
    /// Controls how lossy format conversions (such as mmCIF → legacy PDB) are handled:
    /// - [`Strictness::Lenient`] (default): succeed and return all [`WriteWarning`]s in
    ///   [`WriteReport`].
    /// - [`Strictness::Strict`]: fail with [`StructureError::LossyWrite`] before emitting any
    ///   output if one or more [`WriteWarning`]s are produced.
    pub strictness: Strictness,
}

impl WriteOptions {
    /// Lenient export (default): serializes the structure and collects any [`WriteWarning`]s.
    pub const fn lenient() -> Self {
        Self { strictness: Strictness::Lenient }
    }

    /// Strict export: fails with [`StructureError::LossyWrite`] if any [`WriteWarning`] would be
    /// emitted.
    pub const fn strict() -> Self {
        Self { strictness: Strictness::Strict }
    }

    /// Sets export strictness ([`Strictness::Lenient`] vs. [`Strictness::Strict`]).
    pub const fn with_strictness(mut self, strictness: Strictness) -> Self {
        self.strictness = strictness;
        self
    }
}

/// Non-fatal diagnostic summary returned by structure writers.
#[must_use = "check `WriteReport::warnings` to surface lossy format conversion warnings"]
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct WriteReport {
    /// Warnings describing semantics altered or annotations omitted by the target format.
    pub warnings: Vec<WriteWarning>,
}

impl WriteReport {
    /// Returns `true` if no warnings were emitted.
    #[inline]
    pub fn is_clean(&self) -> bool {
        self.warnings.is_empty()
    }

    /// Returns `true` if one or more warnings were emitted.
    #[inline]
    pub fn has_warnings(&self) -> bool {
        !self.warnings.is_empty()
    }
}

impl fmt::Display for WriteReport {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (i, warning) in self.warnings.iter().enumerate() {
            if i > 0 {
                f.write_str("\n")?;
            }
            write!(f, "warning: {warning}")?;
        }
        Ok(())
    }
}

/// Serialized structure text paired with its [`WriteReport`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WriteOutput {
    /// Serialized file text.
    pub text: String,
    /// Non-fatal warnings emitted during serialization.
    pub report: WriteReport,
}

/// Serialized structure bytes (plain UTF-8 or gzip-compressed) paired with its [`WriteReport`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WriteBytesOutput {
    /// Serialized output bytes (gzip-compressed when the target name ended with `.gz`).
    pub bytes: Vec<u8>,
    /// Non-fatal warnings emitted during serialization.
    pub report: WriteReport,
}

/// Pre-flight check returning any [`WriteWarning`]s that would be emitted when writing `structure`
/// in `format` (always empty for lossless [`StructureFormat::Mmcif`]).
pub fn write_warnings(structure: &Structure, format: StructureFormat) -> Vec<WriteWarning> {
    match format {
        StructureFormat::Pdb => pdb::check_pdb_warnings(structure),
        StructureFormat::Mmcif => Vec::new(),
    }
}

/// Serializes `structure` into the requested text [`StructureFormat`] with default
/// ([`Strictness::Lenient`]) options.
///
/// Use [`write_string_with`] to inspect [`WriteReport::warnings`] or enforce
/// [`WriteOptions::strict`].
pub fn write_string(structure: &Structure, format: StructureFormat) -> Result<String> {
    write_string_with(structure, format, &WriteOptions::default()).map(|out| out.text)
}

/// Serializes `structure` into `format` with custom [`WriteOptions`], returning both the text and
/// its [`WriteReport`].
pub fn write_string_with(
    structure: &Structure,
    format: StructureFormat,
    options: &WriteOptions,
) -> Result<WriteOutput> {
    match format {
        StructureFormat::Pdb => pdb::write_pdb_with(structure, options),
        StructureFormat::Mmcif => mmcif::write_mmcif_with(structure, options),
    }
}

/// Serializes `structure` to in-memory bytes with default ([`Strictness::Lenient`]) options,
/// inferring format from `name` and transparently gzip-compressing when `name` ends with `.gz`.
///
/// Works identically on native and `wasm32` targets (e.g. for browser download blobs).
pub fn write_bytes(structure: &Structure, name: &str) -> Result<WriteBytesOutput> {
    write_bytes_with(structure, name, &WriteOptions::default())
}

/// Serializes `structure` to in-memory bytes with custom [`WriteOptions`], inferring format from
/// `name` and transparently gzip-compressing when `name` ends with `.gz`.
///
/// Works identically on native and `wasm32` targets (e.g. for browser download blobs).
pub fn write_bytes_with(
    structure: &Structure,
    name: &str,
    options: &WriteOptions,
) -> Result<WriteBytesOutput> {
    use std::io::Write as _;

    let format = StructureFormat::from_file_name(name)
        .ok_or_else(|| StructureError::UnknownFormat { name: name.to_owned() })?;
    let WriteOutput { text, report } = write_string_with(structure, format, options)?;
    let bytes = if strip_gz(name).len() != name.len() {
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        gz.write_all(text.as_bytes())
            .and_then(|()| gz.finish())
            .map_err(|source| StructureError::Io { path: None, source })?
    } else {
        text.into_bytes()
    };
    Ok(WriteBytesOutput { bytes, report })
}

/// Writes `structure` to `path` with default ([`Strictness::Lenient`]) options, inferring format
/// from the file extension, transparently gzip-compressing when the path ends with `.gz`, and
/// returning a [`WriteReport`] of any lossy-conversion warnings.
pub fn write_file(structure: &Structure, path: impl AsRef<Path>) -> Result<WriteReport> {
    write_file_with(structure, path, &WriteOptions::default())
}

/// Writes `structure` to `path` with custom [`WriteOptions`], inferring format from the file
/// extension and transparently gzip-compressing when the path ends with `.gz`.
///
/// Under [`WriteOptions::strict`], any [`WriteWarning`] fails with [`StructureError::LossyWrite`]
/// *before* opening or creating `path`.
pub fn write_file_with(
    structure: &Structure,
    path: impl AsRef<Path>,
    options: &WriteOptions,
) -> Result<WriteReport> {
    let path = path.as_ref();
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default();
    let WriteBytesOutput { bytes, report } = write_bytes_with(structure, name, options)?;
    std::fs::write(path, bytes)
        .map_err(|source| StructureError::Io { path: Some(path.to_path_buf()), source })?;
    Ok(report)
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

    #[test]
    fn read_sections_category_filter_matches_presets() {
        assert!(ReadSections::METADATA_ONLY.matches_cif_category("cell"));
        assert!(ReadSections::METADATA_ONLY.matches_cif_category("SYMMETRY"));
        assert!(ReadSections::METADATA_ONLY.matches_cif_category("pdbx_struct_assembly_gen"));
        assert!(!ReadSections::METADATA_ONLY.matches_cif_category("atom_site"));

        assert!(ReadSections::COORDINATES_ONLY.matches_cif_category("atom_site"));
        assert!(!ReadSections::COORDINATES_ONLY.matches_cif_category("cell"));
        assert!(!ReadSections::COORDINATES_ONLY.matches_cif_category("struct_conn"));
    }
}
