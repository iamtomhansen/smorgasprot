//! Zero-copy, lossless CIF / mmCIF document and database-like category tables.
//!
//! ## Summary
//! Parses STAR / CIF 1.1 text via [`super::lexer::Lexer`] into a zero-copy [`CifDocument`]
//! containing one or more [`CifBlock`]s, each holding [`CifCategory`] tables. Both single-row
//! key-value pairs (`_cell.length_a 80.638`) and multi-row `loop_` tables are exposed through the
//! same uniform column/row query API ([`CifCategory`], [`CifRow`], [`CifValue`]).
//!
//! ## Considerations
//! - **Unified pair & loop model**: In PDBx/mmCIF, a single-row category (e.g. `_struct_conf`,
//!   `_entity`, `_cell`) may legally appear as either key–value pairs or a 1-row `loop_`.
//!   Normalizing both into [`CifCategory`] prevents downstream readers from breaking on valid
//!   formatting differences.
//! - **Zero-allocation category skipping ([`CifDocument::parse_filtered`])**: Callers scanning
//!   large datasets for metadata (e.g. `_cell`, `_symmetry`, `_exptl`, `_refine`) can pass a
//!   category predicate to skip `_atom_site` entirely inside the lexer without allocating any row
//!   storage.
//! - **Case-insensitive tags**: Per CIF 1.1, block names, category names, and item names are
//!   matched ASCII case-insensitively while preserving the original spelling slice.
//! - **Save frames**: Dictionary `save_...` / `save_` blocks are skipped cleanly when parsing
//!   structure files.
//!
//! ## References
//! - Official PDBx/mmCIF dictionary: https://mmcif.wwpdb.org/pdbx-mmcif-home-page.html
//! - Wojdyr, M. (2022). GEMMI: A library for structural biology.
//!   https://doi.org/10.21105/joss.04200

use std::str::FromStr;

use crate::error::{Result, DocSpan, Strictness, StructureError};
use crate::io::mmcif::lexer::{Lexer, Token, TokenKind};

/// A single cell value in a [`CifCategory`], distinguishing CIF null sentinels from text values.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum CifValue<'a> {
    /// Concrete string value (unquoted, quoted, or semicolon-delimited text field).
    Value(&'a str),
    /// Unquoted `.` (inapplicable / empty, e.g. blank `label_alt_id` or non-polymer `label_seq_id`).
    Inapplicable,
    /// Unquoted `?` (missing / unknown value).
    Missing,
}

impl<'a> CifValue<'a> {
    /// Returns `Some(s)` if this cell holds a concrete value, or `None` for `.` / `?`.
    #[inline]
    pub const fn as_str(self) -> Option<&'a str> {
        match self {
            Self::Value(s) => Some(s),
            Self::Inapplicable | Self::Missing => None,
        }
    }

    /// Returns true if this cell is `.` or `?`.
    #[inline]
    pub const fn is_null(self) -> bool {
        !matches!(self, Self::Value(_))
    }

    /// Returns the raw CIF representation (`"."`, `"?"`, or the value text).
    #[inline]
    pub const fn raw(self) -> &'a str {
        match self {
            Self::Value(s) => s,
            Self::Inapplicable => ".",
            Self::Missing => "?",
        }
    }

    /// Parses a non-null value using [`FromStr`]; returns `None` for `.` / `?`.
    #[inline]
    pub fn parse<T: FromStr>(self) -> Option<std::result::Result<T, T::Err>> {
        self.as_str().map(str::parse)
    }
}

/// One mmCIF category (either a key–value group or a `loop_`), stored flat in row-major order.
#[derive(Clone, Debug)]
pub struct CifCategory<'a> {
    /// Category name without leading `_` (e.g. `"atom_site"`, `"cell"`, `"struct_conn"`).
    /// Empty string for legacy un-dotted CIF tags (`_title`).
    pub name: &'a str,
    /// Column (item) names after the `.` (e.g. `"Cartn_x"`, `"label_asym_id"`).
    pub columns: Vec<&'a str>,
    /// Flat row-major values of length `row_count * columns.len()`.
    pub values: Vec<CifValue<'a>>,
    /// Number of rows in this category (`1` for key–value categories).
    pub row_count: usize,
    /// True if deposited as a `loop_`, false if deposited as key–value pairs.
    pub is_loop: bool,
}

impl<'a> CifCategory<'a> {
    /// Number of rows in this category.
    #[inline]
    pub fn row_count(&self) -> usize {
        self.row_count
    }

    /// Number of columns (items) in this category.
    #[inline]
    pub fn col_count(&self) -> usize {
        self.columns.len()
    }

    /// Returns true if the category contains zero rows.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.row_count == 0
    }

    /// Finds a column index by item name (ASCII case-insensitive).
    #[inline]
    pub fn col_index(&self, item: &str) -> Option<usize> {
        self.columns.iter().position(|c| c.eq_ignore_ascii_case(item))
    }

    /// Returns a handle to row `row_idx` (`0..row_count`).
    #[inline]
    pub fn row(&self, row_idx: usize) -> CifRow<'_, 'a> {
        let ncols = self.columns.len();
        let start = row_idx * ncols;
        CifRow {
            category: self,
            cells: &self.values[start..start + ncols],
        }
    }

    /// Iterates over all rows in file order.
    #[inline]
    pub fn rows(&self) -> impl Iterator<Item = CifRow<'_, 'a>> {
        (0..self.row_count).map(move |i| self.row(i))
    }

    /// Iterates over all values in the column named `item` (case-insensitive).
    pub fn column(&self, item: &str) -> Option<impl Iterator<Item = CifValue<'a>> + '_> {
        let col = self.col_index(item)?;
        let ncols = self.columns.len();
        Some((0..self.row_count).map(move |r| self.values[r * ncols + col]))
    }

    /// Shortcut for single-row categories: returns row 0's [`CifValue`] for `item`.
    #[inline]
    pub fn value(&self, item: &str) -> Option<CifValue<'a>> {
        if self.row_count == 0 {
            return None;
        }
        let col = self.col_index(item)?;
        Some(self.values[col])
    }

    /// Shortcut for single-row categories: returns row 0's non-null `&str` for `item`.
    #[inline]
    pub fn str_value(&self, item: &str) -> Option<&'a str> {
        self.value(item)?.as_str()
    }
}

/// Zero-copy view of one row inside a [`CifCategory`].
#[derive(Copy, Clone, Debug)]
pub struct CifRow<'c, 'a> {
    category: &'c CifCategory<'a>,
    cells: &'c [CifValue<'a>],
}

impl<'c, 'a> CifRow<'c, 'a> {
    /// Returns the [`CifValue`] at column index `col`.
    #[inline]
    pub fn get(&self, col: usize) -> CifValue<'a> {
        self.cells[col]
    }

    /// Returns `Some(s)` if column `col` is non-null, or `None` for `.` / `?`.
    #[inline]
    pub fn str(&self, col: usize) -> Option<&'a str> {
        self.cells[col].as_str()
    }

    /// Parses column `col` via [`FromStr`]; returns `None` if null (`.` / `?`).
    #[inline]
    pub fn parse<T: FromStr>(&self, col: usize) -> Option<std::result::Result<T, T::Err>> {
        self.cells[col].parse()
    }

    /// Looks up a cell by item name (case-insensitive). Prefer caching [`CifCategory::col_index`]
    /// outside hot loops.
    #[inline]
    pub fn by_name(&self, item: &str) -> Option<CifValue<'a>> {
        let col = self.category.col_index(item)?;
        Some(self.cells[col])
    }
}

/// One `data_<name>` block inside a [`CifDocument`].
#[derive(Clone, Debug)]
pub struct CifBlock<'a> {
    /// Block name following `data_` (e.g. `"1TRZ"`, `"ALA"`).
    pub name: &'a str,
    /// Categories parsed from this block, in order of first appearance.
    pub categories: Vec<CifCategory<'a>>,
}

impl<'a> CifBlock<'a> {
    /// Finds a category by name without leading `_` (ASCII case-insensitive, e.g. `"atom_site"`).
    #[inline]
    pub fn category(&self, name: &str) -> Option<&CifCategory<'a>> {
        self.categories.iter().find(|c| c.name.eq_ignore_ascii_case(name))
    }

    /// Iterates over all parsed category names in file order.
    #[inline]
    pub fn category_names(&self) -> impl Iterator<Item = &'a str> + '_ {
        self.categories.iter().map(|c| c.name)
    }

    /// Convenience shortcut for looking up row 0's non-null string value for `category.item`.
    #[inline]
    pub fn str_value(&self, category: &str, item: &str) -> Option<&'a str> {
        self.category(category)?.str_value(item)
    }
}

/// Zero-copy parsed CIF / mmCIF document containing one or more `data_` blocks.
#[derive(Clone, Debug)]
pub struct CifDocument<'a> {
    pub blocks: Vec<CifBlock<'a>>,
}

impl<'a> CifDocument<'a> {
    /// Parses every block and every category in `text` (lenient strictness by default).
    pub fn parse(name: &str, text: &'a str) -> Result<Self> {
        Self::parse_with(name, text, Strictness::Lenient, |_| true)
    }

    /// Parses `text`, retaining only categories for which `keep_category(category_name)` returns
    /// true. Skipped categories (such as `_atom_site` during metadata-only scans) are discarded
    /// directly in the token stream with zero row allocation.
    pub fn parse_filtered(
        name: &str,
        text: &'a str,
        strictness: Strictness,
        keep_category: impl FnMut(&str) -> bool,
    ) -> Result<Self> {
        Self::parse_with(name, text, strictness, keep_category)
    }

    /// Core parser driving [`Lexer`] into [`CifBlock`]s and [`CifCategory`] tables.
    fn parse_with(
        name: &str,
        text: &'a str,
        strictness: Strictness,
        mut keep_category: impl FnMut(&str) -> bool,
    ) -> Result<Self> {
        let mut lexer = Lexer::new(name, text);
        let mut blocks: Vec<CifBlock<'a>> = Vec::new();
        let mut current_block: Option<CifBlock<'a>> = None;

        // 1. Walk top-level constructs until EOF.
        while let Some(tok) = lexer.next_token()? {
            match tok.kind {
                TokenKind::DataBlock(block_name) => {
                    if let Some(prev) = current_block.take() {
                        blocks.push(prev);
                    }
                    current_block = Some(CifBlock { name: block_name, categories: Vec::new() });
                }
                TokenKind::SaveFrame(_) => {
                    // Skip dictionary save frames cleanly until matching `save_`.
                    skip_save_frame(name, &mut lexer, tok.span)?;
                }
                TokenKind::Loop => {
                    let block = current_block.as_mut().ok_or_else(|| StructureError::Syntax {
                        name: name.to_owned(),
                        span: tok.span,
                        message: "`loop_` appeared before any `data_` block header".to_owned(),
                    })?;
                    parse_loop(name, &mut lexer, tok.span, strictness, &mut keep_category, block)?;
                }
                TokenKind::Tag(tag) => {
                    let block = current_block.as_mut().ok_or_else(|| StructureError::Syntax {
                        name: name.to_owned(),
                        span: tok.span,
                        message: format!("tag `{tag}` appeared before any `data_` block header"),
                    })?;
                    let val_tok = lexer.next_token()?.ok_or_else(|| StructureError::Syntax {
                        name: name.to_owned(),
                        span: tok.span,
                        message: format!("expected value after tag `{tag}`, found EOF"),
                    })?;
                    let value = token_to_value(name, val_tok)?;
                    let (cat_name, item_name) = split_tag(tag);
                    if keep_category(cat_name) {
                        insert_pair(block, cat_name, item_name, value);
                    }
                }
                TokenKind::Global | TokenKind::Stop | TokenKind::SaveEnd => {
                    if strictness == Strictness::Strict {
                        return Err(StructureError::Syntax {
                            name: name.to_owned(),
                            span: tok.span,
                            message: format!("unexpected STAR keyword {:?}", tok.kind),
                        });
                    }
                }
                TokenKind::Value(_)
                | TokenKind::Quoted(_)
                | TokenKind::TextField(_)
                | TokenKind::Inapplicable
                | TokenKind::Missing => {
                    if strictness == Strictness::Strict {
                        return Err(StructureError::Syntax {
                            name: name.to_owned(),
                            span: tok.span,
                            message: "unexpected value token outside tag pair or loop".to_owned(),
                        });
                    }
                }
            }
        }

        if let Some(last) = current_block {
            blocks.push(last);
        }

        Ok(Self { blocks })
    }

    /// Returns the first `data_` block, if any.
    #[inline]
    pub fn first_block(&self) -> Option<&CifBlock<'a>> {
        self.blocks.first()
    }

    /// Looks up a `data_` block by name (ASCII case-insensitive).
    #[inline]
    pub fn block(&self, name: &str) -> Option<&CifBlock<'a>> {
        self.blocks.iter().find(|b| b.name.eq_ignore_ascii_case(name))
    }
}

/// Splits a CIF tag (`"_atom_site.Cartn_x"`) into `(category, item)` (`("atom_site", "Cartn_x")`).
/// Legacy un-dotted tags (`"_title"`) return `("", "title")`.
#[inline]
fn split_tag(tag: &str) -> (&str, &str) {
    let trimmed = tag.strip_prefix('_').unwrap_or(tag);
    match trimmed.split_once('.') {
        Some((cat, item)) => (cat, item),
        None => ("", trimmed),
    }
}

/// Converts a value-bearing [`Token`] into a [`CifValue`], rejecting keywords and tags.
#[inline]
fn token_to_value<'a>(name: &str, tok: Token<'a>) -> Result<CifValue<'a>> {
    match tok.kind {
        TokenKind::Value(s) | TokenKind::Quoted(s) | TokenKind::TextField(s) => {
            Ok(CifValue::Value(s))
        }
        TokenKind::Inapplicable => Ok(CifValue::Inapplicable),
        TokenKind::Missing => Ok(CifValue::Missing),
        other => Err(StructureError::Syntax {
            name: name.to_owned(),
            span: tok.span,
            message: format!("expected CIF value, found {other:?}"),
        }),
    }
}

/// Returns true if a token kind can appear as a data value inside a `loop_` body.
#[inline]
fn is_value_token(kind: TokenKind<'_>) -> bool {
    matches!(
        kind,
        TokenKind::Value(_)
            | TokenKind::Quoted(_)
            | TokenKind::TextField(_)
            | TokenKind::Inapplicable
            | TokenKind::Missing
    )
}

/// Appends one key–value pair to an existing single-row category or creates a new one.
fn insert_pair<'a>(
    block: &mut CifBlock<'a>,
    cat_name: &'a str,
    item_name: &'a str,
    value: CifValue<'a>,
) {
    if let Some(cat) = block
        .categories
        .iter_mut()
        .find(|c| !c.is_loop && c.name.eq_ignore_ascii_case(cat_name))
    {
        if let Some(idx) = cat.col_index(item_name) {
            cat.values[idx] = value;
        } else {
            cat.columns.push(item_name);
            cat.values.push(value);
        }
    } else {
        block.categories.push(CifCategory {
            name: cat_name,
            columns: vec![item_name],
            values: vec![value],
            row_count: 1,
            is_loop: false,
        });
    }
}

/// Parses one `loop_` header and its body, skipping value allocation when filtered out.
fn parse_loop<'a>(
    name: &str,
    lexer: &mut Lexer<'_, 'a>,
    loop_span: DocSpan,
    strictness: Strictness,
    keep_category: &mut impl FnMut(&str) -> bool,
    block: &mut CifBlock<'a>,
) -> Result<()> {
    // 1. Collect all column headers (`_category.item`).
    let mut columns: Vec<&'a str> = Vec::new();
    let mut cat_name: Option<&'a str> = None;

    while let Some(tok) = lexer.peek()? {
        match tok.kind {
            TokenKind::Tag(tag) => {
                lexer.next_token()?;
                let (cat, item) = split_tag(tag);
                if cat_name.is_none() {
                    cat_name = Some(cat);
                }
                columns.push(item);
            }
            _ => break,
        }
    }

    let ncols = columns.len();
    if ncols == 0 {
        return Err(StructureError::Syntax {
            name: name.to_owned(),
            span: loop_span,
            message: "`loop_` header contains no column tags".to_owned(),
        });
    }
    let cat_name = cat_name.unwrap_or("");

    // 2. Fast path: if caller filtered this category out, drain value tokens with zero allocation.
    if !keep_category(cat_name) {
        let mut count = 0usize;
        while let Some(tok) = lexer.peek()? {
            if !is_value_token(tok.kind) {
                break;
            }
            lexer.next_token()?;
            count += 1;
        }
        if strictness == Strictness::Strict && count % ncols != 0 {
            return Err(StructureError::Syntax {
                name: name.to_owned(),
                span: loop_span,
                message: format!(
                    "loop `_{cat_name}` has {count} values, not a multiple of {ncols} columns"
                ),
            });
        }
        return Ok(());
    }

    // 3. Retained category: collect all values in row-major order.
    let mut values: Vec<CifValue<'a>> = Vec::new();
    while let Some(tok) = lexer.peek()? {
        if !is_value_token(tok.kind) {
            break;
        }
        let tok = lexer.next_token()?.unwrap();
        values.push(token_to_value(name, tok)?);
    }

    // 4. Validate row alignment.
    let rem = values.len() % ncols;
    if rem != 0 {
        if strictness == Strictness::Strict {
            return Err(StructureError::Syntax {
                name: name.to_owned(),
                span: loop_span,
                message: format!(
                    "loop `_{cat_name}` has {} values, not a multiple of {ncols} columns",
                    values.len()
                ),
            });
        }
        // In lenient mode, drop the incomplete trailing row so `row()` never panics.
        values.truncate(values.len() - rem);
    }

    let row_count = values.len() / ncols;
    block.categories.push(CifCategory {
        name: cat_name,
        columns,
        values,
        row_count,
        is_loop: true,
    });
    Ok(())
}

/// Skips tokens inside a dictionary `save_<name> ... save_` frame.
fn skip_save_frame(name: &str, lexer: &mut Lexer<'_, '_>, open_span: DocSpan) -> Result<()> {
    while let Some(tok) = lexer.next_token()? {
        if matches!(tok.kind, TokenKind::SaveEnd) {
            return Ok(());
        }
    }
    Err(StructureError::Syntax {
        name: name.to_owned(),
        span: open_span,
        message: "unterminated `save_` frame at EOF".to_owned(),
    })
}

// --- STAR / CIF 1.1 Serialization ---------------------------------------------------------------

impl<'a> CifDocument<'a> {
    /// Serializes all blocks in this document back to valid STAR / CIF 1.1 text.
    pub fn to_cif_string(&self) -> String {
        let mut out = String::new();
        for block in &self.blocks {
            block.write_cif(&mut out);
        }
        out
    }
}

impl<'a> CifBlock<'a> {
    /// Appends this `data_<name>` block and all its categories to `out` in valid CIF 1.1 syntax.
    pub fn write_cif(&self, out: &mut String) {
        out.push_str("data_");
        out.push_str(self.name);
        out.push_str("\n#\n");
        for cat in &self.categories {
            cat.write_cif(out);
            out.push_str("#\n");
        }
    }
}

impl<'a> CifCategory<'a> {
    /// Appends this category (key–value pairs if `!self.is_loop && self.row_count == 1`, otherwise
    /// a `loop_` table) to `out`.
    pub fn write_cif(&self, out: &mut String) {
        if self.columns.is_empty() || self.row_count == 0 {
            return;
        }
        if !self.is_loop && self.row_count == 1 {
            let row = self.row(0);
            for (col_idx, col_name) in self.columns.iter().enumerate() {
                out.push('_');
                if !self.name.is_empty() {
                    out.push_str(self.name);
                    out.push('.');
                }
                out.push_str(col_name);
                out.push(' ');
                write_cif_value(out, row.get(col_idx));
                out.push('\n');
            }
        } else {
            let rows: Vec<usize> = (0..self.row_count).collect();
            self.write_cif_rows(out, self.name, &rows);
        }
    }

    /// Appends the specified subset of row indices from this category as a CIF `loop_` table under
    /// `category_name`.
    pub fn write_cif_rows(&self, out: &mut String, category_name: &str, rows: &[usize]) {
        if self.columns.is_empty() || rows.is_empty() {
            return;
        }
        out.push_str("loop_\n");
        for col_name in &self.columns {
            out.push('_');
            if !category_name.is_empty() {
                out.push_str(category_name);
                out.push('.');
            }
            out.push_str(col_name);
            out.push('\n');
        }
        for &row_idx in rows {
            let row = self.row(row_idx);
            for col_idx in 0..self.columns.len() {
                if col_idx > 0 {
                    out.push(' ');
                }
                write_cif_value(out, row.get(col_idx));
            }
            out.push('\n');
        }
    }
}

/// Appends a [`CifValue`] to `out` using valid STAR / CIF 1.1 quoting rules.
pub fn write_cif_value(out: &mut String, val: CifValue<'_>) {
    match val {
        CifValue::Inapplicable => out.push('.'),
        CifValue::Missing => out.push('?'),
        CifValue::Value(s) => write_cif_str(out, s),
    }
}

/// Appends a concrete string value `s` to `out` with valid CIF 1.1 quoting when needed.
pub fn write_cif_str(out: &mut String, s: &str) {
    if s.is_empty() {
        out.push_str("''");
    } else if s.contains('\n') || s.contains('\r') {
        out.push_str("\n;");
        out.push_str(s);
        out.push_str("\n;");
    } else if needs_cif_quoting(s) {
        if !s.contains('\'') {
            out.push('\'');
            out.push_str(s);
            out.push('\'');
        } else if !s.contains('"') {
            out.push('"');
            out.push_str(s);
            out.push('"');
        } else {
            out.push_str("\n;");
            out.push_str(s);
            out.push_str("\n;");
        }
    } else {
        out.push_str(s);
    }
}

/// Returns true if `s` must be quoted to remain an unambiguous CIF 1.1 data value.
pub fn needs_cif_quoting(s: &str) -> bool {
    if s.is_empty() || s == "." || s == "?" {
        return true;
    }
    let first = s.as_bytes()[0];
    if matches!(first, b'_' | b'#' | b'$' | b'\'' | b'"' | b'[' | b']' | b';') {
        return true;
    }
    if s.bytes().any(|b| b.is_ascii_whitespace() || b == b'\'' || b == b'"') {
        return true;
    }
    let lower = s.to_ascii_lowercase();
    lower.starts_with("data_")
        || lower.starts_with("save_")
        || matches!(lower.as_str(), "loop_" | "stop_" | "global_")
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;

    #[test]
    fn parses_1trz_cif_losslessly_and_supports_filtered_metadata_scan() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/1TRZ.cif");
        let text = std::fs::read_to_string(&path).expect("read 1TRZ.cif");

        // Full zero-copy parse
        let doc = CifDocument::parse("1TRZ.cif", &text).expect("parse 1TRZ.cif");
        let block = doc.first_block().expect("data_1TRZ");
        assert_eq!(block.name, "1TRZ");

        // Single-row key-value categories (`_cell`, `_symmetry`, `_entry`)
        assert_eq!(block.str_value("entry", "id"), Some("1TRZ"));
        let cell = block.category("cell").expect("_cell");
        assert_eq!(cell.row_count(), 1);
        assert!(!cell.is_loop);
        let a: f64 = cell.value("length_a").unwrap().parse().unwrap().unwrap();
        let gamma: f64 = cell.value("angle_gamma").unwrap().parse().unwrap().unwrap();
        assert!((a - 80.638).abs() < 1e-6);
        assert!((gamma - 120.0).abs() < 1e-6);

        let sym = block.category("symmetry").expect("_symmetry");
        assert_eq!(sym.str_value("space_group_name_H-M"), Some("H 3"));
        assert_eq!(
            sym.value("Int_Tables_number").unwrap().parse::<u16>().unwrap().unwrap(),
            146
        );

        // `_struct_conn` loop with cross-symmetry Zn-His metalc records
        let conn = block.category("struct_conn").expect("_struct_conn");
        assert!(conn.is_loop);
        assert!(conn.row_count() >= 18);
        let type_col = conn.col_index("conn_type_id").unwrap();
        let sym1_col = conn.col_index("ptnr1_symmetry").unwrap();
        let comp2_col = conn.col_index("ptnr2_label_comp_id").unwrap();
        let seq2_col = conn.col_index("ptnr2_label_seq_id").unwrap();
        let has_3fold_zn = conn.rows().any(|r| {
            r.str(type_col) == Some("metalc")
                && r.str(sym1_col) == Some("3_555")
                && r.str(comp2_col) == Some("ZN")
                && r.get(seq2_col) == CifValue::Inapplicable
        });
        assert!(has_3fold_zn, "expected 3_555 metalc bond to ZN with inapplicable label_seq_id");

        // `_atom_site` loop present in full parse
        let atoms = block.category("atom_site").expect("_atom_site");
        assert!(atoms.row_count() > 800);

        // Metadata-only filtered parse skips `_atom_site` completely
        let meta = CifDocument::parse_filtered("1TRZ.cif", &text, Strictness::Strict, |cat| {
            cat.eq_ignore_ascii_case("cell") || cat.eq_ignore_ascii_case("symmetry")
        })
        .expect("filtered metadata parse");
        let mblock = meta.first_block().unwrap();
        assert!(mblock.category("cell").is_some());
        assert!(mblock.category("symmetry").is_some());
        assert!(mblock.category("atom_site").is_none());
        assert_eq!(mblock.categories.len(), 2);
    }

    #[test]
    fn unifies_single_row_pair_and_loop_categories() {
        let pair_cif = "data_X\n_cell.length_a 10.0\n_cell.length_b 20.0\n";
        let loop_cif = "data_X\nloop_\n_cell.length_a\n_cell.length_b\n10.0 20.0\n";

        for src in [pair_cif, loop_cif] {
            let doc = CifDocument::parse("cell.cif", src).unwrap();
            let cell = doc.first_block().unwrap().category("CELL").unwrap();
            assert_eq!(cell.row_count(), 1);
            assert_eq!(cell.str_value("length_a"), Some("10.0"));
            assert_eq!(cell.str_value("LENGTH_B"), Some("20.0"));
        }
    }

    #[test]
    fn strict_mode_rejects_ragged_loop_while_lenient_recovers() {
        let ragged = "data_X\nloop_\n_a.x\n_a.y\n1 2\n3\n";
        assert!(CifDocument::parse_filtered("r.cif", ragged, Strictness::Strict, |_| true).is_err());

        let doc =
            CifDocument::parse_filtered("r.cif", ragged, Strictness::Lenient, |_| true).unwrap();
        let cat = doc.first_block().unwrap().category("a").unwrap();
        assert_eq!(cat.row_count(), 1);
        assert_eq!(cat.row(0).str(0), Some("1"));
        assert_eq!(cat.row(0).str(1), Some("2"));
    }
}
