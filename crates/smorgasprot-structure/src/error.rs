//! Structured error types, source spans, parse diagnostics, and export warnings.
//!
//! ## Summary
//! Defines [`StructureError`] (aliased via [`Result`]), 1-based source positions ([`DocSpan`]),
//! strictness / parse diagnostic types ([`Strictness`], [`Severity`], [`ParseDiagnostic`]), and
//! structured export warnings ([`WriteWarning`]) used across all `smorgasprot-structure` I/O,
//! crystallography, and editing modules.
//!
//! ## Considerations
//! - **Source spans**: Every syntax and field-level error carries a [`DocSpan`] (1-based line and
//!   column, plus 0-based byte offset) so callers and CLI tools can pinpoint exact malformed rows
//!   in multi-megabyte mmCIF/PDB files.
//! - **Strict vs. lenient modes**: Real-world deposited and predicted structure files frequently
//!   omit optional metadata or contain minor formatting quirks. [`Strictness`] lets callers
//!   choose between failing fast (`Strict`) and recovering (`Lenient`) during both reading and
//!   lossy format export (e.g. mmCIF → legacy PDB).
//! - **Structured export warnings (no hidden stderr output)**: As a pure-Rust, WASM-safe library,
//!   writers never print directly to `stderr`. Instead, lossy conversions return [`WriteWarning`]
//!   values inside a `#[must_use]` [`crate::io::WriteReport`] (or fail loudly with
//!   [`StructureError::LossyWrite`] under [`Strictness::Strict`]), so CLIs can log them and GUIs
//!   can surface them directly to users.

use std::fmt;
use std::path::PathBuf;

/// Crate-wide result alias using [`StructureError`].
pub type Result<T> = std::result::Result<T, StructureError>;

/// Location inside a text structure file (1-based line and column, 0-based byte offset).
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct DocSpan {
    /// 1-based line number.
    pub line: usize,
    /// 1-based column number (byte offset within line).
    pub col: usize,
    /// 0-based byte offset from the start of the input.
    pub byte_offset: usize,
}

impl DocSpan {
    /// Creates a new source span.
    #[inline]
    pub const fn new(line: usize, col: usize, byte_offset: usize) -> Self {
        Self { line, col, byte_offset }
    }
}

impl fmt::Display for DocSpan {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}, col {}", self.line, self.col)
    }
}

/// Controls how parsers and writers respond to recoverable anomalies or lossy format conversions.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
pub enum Strictness {
    /// Reject any non-conforming syntax, ragged rows, malformed optional records, or lossy export.
    Strict,
    /// Recover from minor quirks and collect non-fatal warnings where possible (default).
    #[default]
    Lenient,
}

/// Severity level for non-fatal [`ParseDiagnostic`] messages.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum Severity {
    Warning,
    Error,
}

/// A non-fatal diagnostic emitted during lenient parsing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParseDiagnostic {
    pub severity: Severity,
    pub span: Option<DocSpan>,
    pub message: String,
}

impl fmt::Display for ParseDiagnostic {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let prefix = match self.severity {
            Severity::Warning => "warning",
            Severity::Error => "error",
        };
        match self.span {
            Some(span) => write!(f, "{prefix} at {span}: {}", self.message),
            None => write!(f, "{prefix}: {}", self.message),
        }
    }
}

/// A structured non-fatal warning emitted when serializing a [`crate::model::Structure`] into a
/// target format that alters semantics or drops annotations (for example, legacy PDB v3.30).
#[non_exhaustive]
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum WriteWarning {
    /// One or more chains carry a `label_asym_id` that differs from `auth_asym_id`. Legacy PDB
    /// only provides a single chain column, so these chains are written under `auth_asym_id`
    /// (which may collapse distinct mmCIF `label_asym_id` chains into one PDB chain).
    ///
    /// Each tuple is `(label_asym_id, auth_asym_id)`.
    ChainLabelMismatch { mappings: Vec<(String, String)> },
    /// Secondary-structure annotations that legacy PDB cannot encode (`TURN` / `BEND`) were
    /// omitted from the output.
    SecStructOmitted { turns: usize, bends: usize },
    /// One or more frames hold [`crate::model::BfactorKind::Plddt`] confidence scores; legacy PDB
    /// has no `_ma_qa_metric` record, so pLDDT values were written into the B-factor column
    /// (columns 61–66).
    PlddtWrittenAsBfactor,
}

impl fmt::Display for WriteWarning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ChainLabelMismatch { mappings } => {
                write!(
                    f,
                    "PDB format has no label_asym_id column; {} chain(s) written under \
                     auth_asym_id (",
                    mappings.len()
                )?;
                for (i, (label, auth)) in mappings.iter().enumerate() {
                    if i > 0 {
                        f.write_str(", ")?;
                    }
                    write!(f, "{label} -> {auth}")?;
                }
                f.write_str(")")
            }
            Self::SecStructOmitted { turns, bends } => match (*turns, *bends) {
                (t, b) if t > 0 && b > 0 => write!(
                    f,
                    "PDB format does not support Turn/Bend secondary structure; omitted {t} \
                     turn(s) and {b} bend(s)"
                ),
                (t, 0) => write!(
                    f,
                    "PDB format does not support Turn secondary structure; omitted {t} turn(s)"
                ),
                (0, b) => write!(
                    f,
                    "PDB format does not support Bend secondary structure; omitted {b} bend(s)"
                ),
                _ => f.write_str("PDB format does not support Turn/Bend secondary structure"),
            },
            Self::PlddtWrittenAsBfactor => f.write_str(
                "pLDDT confidence scores were written into the PDB B-factor column \
                 (PDB has no _ma_qa_metric record)",
            ),
        }
    }
}

/// Structured error returned by `smorgasprot-structure` operations.
#[derive(Debug)]
pub enum StructureError {
    /// Filesystem read/write failure.
    Io { path: Option<PathBuf>, source: std::io::Error },
    /// Gzip decompression failure.
    Decompress { name: String, source: std::io::Error },
    /// Input bytes were not valid UTF-8 text.
    Utf8 { name: String, source: std::string::FromUtf8Error },
    /// File name extension did not match any supported [`crate::io::StructureFormat`].
    UnknownFormat { name: String },
    /// Lexical or grammatical error in a structure file (e.g. unterminated string, ragged loop).
    Syntax { name: String, span: DocSpan, message: String },
    /// A required category or column was absent from the input.
    MissingField { name: String, category: String, field: String, span: Option<DocSpan> },
    /// A field value could not be parsed as its expected type (e.g. non-numeric coordinate).
    InvalidValue {
        name: String,
        category: String,
        field: String,
        value: String,
        span: Option<DocSpan>,
    },
    /// Input contained no usable models or atoms when coordinates were requested.
    EmptyStructure { name: String },
    /// Indexed CCD pack format, integrity, or index-mismatch error.
    CcdPack { path: Option<PathBuf>, message: String },
    /// Strict export rejected a lossy serialization that produced one or more [`WriteWarning`]s.
    LossyWrite { format: crate::io::StructureFormat, warnings: Vec<WriteWarning> },
    /// Caller-requested cancellation (e.g. during streaming pack creation).
    Cancelled,
    /// Requested operation or format is not yet implemented or disabled by Cargo features.
    Unsupported { feature: String },
}

impl fmt::Display for StructureError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io { path: Some(p), source } => {
                write!(f, "I/O error on {}: {source}", p.display())
            }
            Self::Io { path: None, source } => write!(f, "I/O error: {source}"),
            Self::Decompress { name, source } => {
                write!(f, "Failed to decompress {name}: {source}")
            }
            Self::Utf8 { name, source } => write!(f, "{name} is not valid UTF-8 text: {source}"),
            Self::UnknownFormat { name } => {
                write!(f, "{name}: unrecognized structure file extension (expected ")?;
                for (i, (ext, _)) in crate::io::StructureFormat::EXTENSIONS.iter().enumerate() {
                    if i > 0 {
                        write!(f, ", ")?;
                    }
                    write!(f, ".{ext}")?;
                }
                write!(f, ", optionally .gz)")
            }
            Self::Syntax { name, span, message } => {
                write!(f, "{name} ({span}): syntax error: {message}")
            }
            Self::MissingField { name, category, field, span } => match span {
                Some(s) => write!(f, "{name} ({s}): missing required field `{category}.{field}`"),
                None => write!(f, "{name}: missing required field `{category}.{field}`"),
            },
            Self::InvalidValue { name, category, field, value, span } => match span {
                Some(s) => write!(
                    f,
                    "{name} ({s}): invalid value {value:?} for `{category}.{field}`"
                ),
                None => write!(f, "{name}: invalid value {value:?} for `{category}.{field}`"),
            },
            Self::EmptyStructure { name } => write!(f, "No models or atoms found in {name}"),
            Self::CcdPack { path: Some(p), message } => {
                write!(f, "{}: {message}", p.display())
            }
            Self::CcdPack { path: None, message } => f.write_str(message),
            Self::LossyWrite { format, warnings } => {
                write!(
                    f,
                    "Strict {format} export rejected due to {} lossy conversion warning(s):",
                    warnings.len()
                )?;
                for w in warnings {
                    write!(f, "\n  - {w}")?;
                }
                Ok(())
            }
            Self::Cancelled => f.write_str("operation cancelled"),
            Self::Unsupported { feature } => write!(f, "Unsupported operation: {feature}"),
        }
    }
}

impl std::error::Error for StructureError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io { source, .. } | Self::Decompress { source, .. } => Some(source),
            Self::Utf8 { source, .. } => Some(source),
            _ => None,
        }
    }
}
