//! Structured error types, source spans, and parse diagnostics.
//!
//! ## Summary
//! Defines [`StructureError`] (aliased via [`Result`]), 1-based source positions ([`DocSpan`]), and
//! parser strictness / diagnostic types ([`Strictness`], [`Severity`], [`ParseDiagnostic`]) used
//! across all `smorgasprot-structure` I/O, crystallography, and editing modules.
//!
//! ## Considerations
//! - **Source spans**: Every syntax and field-level error carries a [`DocSpan`] (1-based line and
//!   column, plus 0-based byte offset) so callers and CLI tools can pinpoint exact malformed rows
//!   in multi-megabyte mmCIF/PDB files.
//! - **Strict vs. lenient modes**: Real-world deposited and predicted structure files frequently
//!   omit optional metadata or contain minor formatting quirks. [`Strictness`] lets callers
//!   choose between failing fast (`Strict`) and skipping recoverable non-fatal issues (`Lenient`).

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

/// Controls how parsers respond to recoverable format anomalies.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
pub enum Strictness {
    /// Reject any non-conforming syntax, ragged rows, or malformed optional records.
    Strict,
    /// Recover from minor quirks in optional records where possible (default).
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
