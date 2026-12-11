//! Zero-copy STAR / CIF 1.1 lexer for PDBx/mmCIF and CCD text streams.
//!
//! ## Summary
//! Tokenizes raw UTF-8 mmCIF text into [`Token`]s borrowing directly from the input `&str` with
//! exact 1-based [`DocSpan`] tracking. Handles every CIF 1.1 lexical construct:
//! - Reserved keywords (case-insensitive): `data_<name>`, `loop_`, `save_<name>`, `save_`,
//!   `stop_`, `global_`.
//! - Data names (tags): `_category.item` (or legacy `_tag`).
//! - Unquoted values and CIF null sentinels (`.` = inapplicable, `?` = missing).
//! - Single- and double-quoted strings using the official CIF 1.1 rule that a closing quote must
//!   be followed by ASCII whitespace or EOF (so embedded primes such as `'2'-deoxyadenosine'` or
//!   `"O5'"` tokenize cleanly).
//! - Semicolon-delimited multiline text fields (`;` at column 1 through closing `\n;`).
//! - Line comments (`# ...` to end of line).
//!
//! ## Considerations
//! - **Zero-copy**: No strings are allocated during tokenization; every token carries a `&'a str`
//!   slice into the input buffer.
//! - **Quoted nulls**: Per CIF 1.1, quoted `'.'` or `'?'` emit [`TokenKind::Quoted`], never
//!   [`TokenKind::Inapplicable`] / [`TokenKind::Missing`].
//! - **Line endings**: Both LF (`\n`) and CRLF (`\r\n`) are supported identically, including
//!   inside semicolon-delimited text fields.
//!
//! ## References
//! - Hall, S. R., Spadaccini, N. (1994). The STAR File: Detailed Specifications.
//!   https://doi.org/10.1021/ci00019a005
//! - IUCr CIF 1.1 Specification: https://www.iucr.org/resources/cif/spec/version1.1/cifsyntax

use crate::error::{Result, DocSpan, StructureError};

/// Lexical category of a single STAR / CIF 1.1 token.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum TokenKind<'a> {
    /// `data_<block_name>` header (slice contains `<block_name>`).
    DataBlock(&'a str),
    /// `loop_` keyword introducing a tabular loop.
    Loop,
    /// `save_<frame_name>` opening a dictionary save frame (slice contains `<frame_name>`).
    SaveFrame(&'a str),
    /// Bare `save_` closing a save frame.
    SaveEnd,
    /// `stop_` keyword (reserved in STAR).
    Stop,
    /// `global_` keyword (reserved in STAR).
    Global,
    /// Data name starting with `_` (e.g. `"_atom_site.Cartn_x"`).
    Tag(&'a str),
    /// Unquoted `.` (inapplicable / empty value).
    Inapplicable,
    /// Unquoted `?` (missing / unknown value).
    Missing,
    /// Unquoted ordinary value token.
    Value(&'a str),
    /// Single- or double-quoted string (inner slice without outer quotes).
    Quoted(&'a str),
    /// Semicolon-delimited multiline text field (inner slice without outer `;` delimiters).
    TextField(&'a str),
}

/// One lexed STAR / CIF token paired with its starting source [`DocSpan`].
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Token<'a> {
    pub kind: TokenKind<'a>,
    pub span: DocSpan,
}

/// Streaming zero-copy STAR / CIF 1.1 lexer over a `&'a str` buffer.
pub struct Lexer<'n, 'a> {
    /// Source name used in syntax error messages.
    name: &'n str,
    /// Full source string.
    src: &'a str,
    /// Byte view of `src` for fast ASCII scanning.
    bytes: &'a [u8],
    /// Current 0-based byte cursor.
    pos: usize,
    /// Current 1-based line number.
    line: usize,
    /// 0-based byte offset where the current line began (`col = pos - line_start + 1`).
    line_start: usize,
    /// Single-token lookahead slot.
    peeked: Option<Token<'a>>,
}

impl<'n, 'a> Lexer<'n, 'a> {
    /// Creates a new lexer over `src`. `name` is used solely for error reporting.
    pub fn new(name: &'n str, src: &'a str) -> Self {
        Self {
            name,
            src,
            bytes: src.as_bytes(),
            pos: 0,
            line: 1,
            line_start: 0,
            peeked: None,
        }
    }

    /// Returns the source [`Span`] at the current byte cursor.
    #[inline]
    fn current_span(&self) -> DocSpan {
        DocSpan::new(self.line, self.pos - self.line_start + 1, self.pos)
    }

    /// Peeks at the next token without consuming it.
    pub fn peek(&mut self) -> Result<Option<Token<'a>>> {
        if self.peeked.is_none() {
            self.peeked = self.scan_token()?;
        }
        Ok(self.peeked)
    }

    /// Consumes and returns the next token, or `Ok(None)` at EOF.
    pub fn next_token(&mut self) -> Result<Option<Token<'a>>> {
        if let Some(tok) = self.peeked.take() {
            return Ok(Some(tok));
        }
        self.scan_token()
    }

    /// Advances over whitespace and `#` comments until the next meaningful byte or EOF.
    fn skip_whitespace_and_comments(&mut self) {
        let len = self.bytes.len();
        while self.pos < len {
            match self.bytes[self.pos] {
                b' ' | b'\t' | b'\r' => {
                    self.pos += 1;
                }
                b'\n' => {
                    self.pos += 1;
                    self.line += 1;
                    self.line_start = self.pos;
                }
                b'#' => {
                    // Comment runs through the end of the line (not consuming '\n' so the next
                    // iteration updates `line` and `line_start` cleanly).
                    while self.pos < len && self.bytes[self.pos] != b'\n' {
                        self.pos += 1;
                    }
                }
                _ => break,
            }
        }
    }

    /// Scans the next token from the byte stream.
    fn scan_token(&mut self) -> Result<Option<Token<'a>>> {
        // 1. Skip leading whitespace and comments.
        self.skip_whitespace_and_comments();
        if self.pos >= self.bytes.len() {
            return Ok(None);
        }

        let span = self.current_span();
        let b = self.bytes[self.pos];

        // 2. Semicolon-delimited multiline text field: only when `;` is at column 1.
        if b == b';' && self.pos == self.line_start {
            return self.scan_text_field(span).map(Some);
        }

        // 3. Single- or double-quoted string.
        if b == b'\'' || b == b'"' {
            return self.scan_quoted(b, span).map(Some);
        }

        // 4. Unquoted token: scan until ASCII whitespace.
        let start = self.pos;
        while self.pos < self.bytes.len() && !is_cif_whitespace(self.bytes[self.pos]) {
            self.pos += 1;
        }
        let raw = &self.src[start..self.pos];

        // 5. Classify unquoted token: tag, null sentinel, reserved keyword, or plain value.
        let kind = classify_unquoted(raw);
        Ok(Some(Token { kind, span }))
    }

    /// Scans a CIF 1.1 quoted string (`'...'` or `"..."`).
    ///
    /// Per CIF 1.1, a quote inside the string closes it *only* when immediately followed by ASCII
    /// whitespace or EOF, allowing chemical names such as `'2'-deoxyadenosine'` and `"O5'"`.
    fn scan_quoted(&mut self, quote: u8, span: DocSpan) -> Result<Token<'a>> {
        self.pos += 1; // Consume opening quote.
        let content_start = self.pos;
        let len = self.bytes.len();

        while self.pos < len {
            let b = self.bytes[self.pos];
            if b == b'\n' || b == b'\r' {
                return Err(StructureError::Syntax {
                    name: self.name.to_owned(),
                    span,
                    message: format!("unterminated {}-quoted string before end of line", quote as char),
                });
            }
            if b == quote {
                let next_is_delim = self.pos + 1 == len || is_cif_whitespace(self.bytes[self.pos + 1]);
                if next_is_delim {
                    let content = &self.src[content_start..self.pos];
                    self.pos += 1; // Consume closing quote.
                    return Ok(Token { kind: TokenKind::Quoted(content), span });
                }
            }
            self.pos += 1;
        }

        Err(StructureError::Syntax {
            name: self.name.to_owned(),
            span,
            message: format!("unterminated {}-quoted string at EOF", quote as char),
        })
    }

    /// Scans a semicolon-delimited multiline text field starting at column 1.
    ///
    /// The field runs from immediately after the opening `;` until a closing `;` at column 1 of a
    /// subsequent line; the line break immediately preceding the closing `;` is part of the
    /// delimiter and excluded from the returned slice.
    fn scan_text_field(&mut self, span: DocSpan) -> Result<Token<'a>> {
        self.pos += 1; // Consume opening `;`.
        let content_start = self.pos;
        let len = self.bytes.len();

        while self.pos < len {
            if self.bytes[self.pos] == b'\n' {
                let before_nl = if self.pos > content_start && self.bytes[self.pos - 1] == b'\r' {
                    self.pos - 1
                } else {
                    self.pos
                };
                self.pos += 1;
                self.line += 1;
                self.line_start = self.pos;

                if self.pos < len && self.bytes[self.pos] == b';' {
                    let content = &self.src[content_start..before_nl];
                    self.pos += 1; // Consume closing `;`.
                    return Ok(Token { kind: TokenKind::TextField(content), span });
                }
            } else {
                self.pos += 1;
            }
        }

        Err(StructureError::Syntax {
            name: self.name.to_owned(),
            span,
            message: "unterminated semicolon-delimited text field at EOF".to_owned(),
        })
    }
}

/// Returns true for CIF 1.1 horizontal/vertical whitespace bytes.
#[inline]
fn is_cif_whitespace(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | b'\r')
}

/// Classifies an unquoted token per CIF 1.1 case-insensitive keyword rules.
fn classify_unquoted(raw: &str) -> TokenKind<'_> {
    if raw == "." {
        return TokenKind::Inapplicable;
    }
    if raw == "?" {
        return TokenKind::Missing;
    }
    if raw.starts_with('_') {
        return TokenKind::Tag(raw);
    }
    if raw.len() >= 5 && raw.as_bytes()[..5].eq_ignore_ascii_case(b"data_") {
        return TokenKind::DataBlock(&raw[5..]);
    }
    if raw.eq_ignore_ascii_case("loop_") {
        return TokenKind::Loop;
    }
    if raw.len() >= 5 && raw.as_bytes()[..5].eq_ignore_ascii_case(b"save_") {
        let rest = &raw[5..];
        return if rest.is_empty() {
            TokenKind::SaveEnd
        } else {
            TokenKind::SaveFrame(rest)
        };
    }
    if raw.eq_ignore_ascii_case("stop_") {
        return TokenKind::Stop;
    }
    if raw.eq_ignore_ascii_case("global_") {
        return TokenKind::Global;
    }
    TokenKind::Value(raw)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lex_all(src: &str) -> Result<Vec<TokenKind<'_>>> {
        let mut lexer = Lexer::new("test.cif", src);
        let mut out = Vec::new();
        while let Some(tok) = lexer.next_token()? {
            out.push(tok.kind);
        }
        Ok(out)
    }

    #[test]
    fn lexes_keywords_tags_nulls_and_comments() {
        let src = "\
# leading comment
DATA_1TRZ
_entry.id 1TRZ # inline comment
_foo.inapp .
_foo.miss ?
_foo.quoted_null '?' '.'
LOOP_
_a.x
_a.y
1.5 -2.0
";
        let tokens = lex_all(src).unwrap();
        assert_eq!(
            tokens,
            vec![
                TokenKind::DataBlock("1TRZ"),
                TokenKind::Tag("_entry.id"),
                TokenKind::Value("1TRZ"),
                TokenKind::Tag("_foo.inapp"),
                TokenKind::Inapplicable,
                TokenKind::Tag("_foo.miss"),
                TokenKind::Missing,
                TokenKind::Tag("_foo.quoted_null"),
                TokenKind::Quoted("?"),
                TokenKind::Quoted("."),
                TokenKind::Loop,
                TokenKind::Tag("_a.x"),
                TokenKind::Tag("_a.y"),
                TokenKind::Value("1.5"),
                TokenKind::Value("-2.0"),
            ]
        );
    }

    #[test]
    fn handles_embedded_quotes_in_cif_strings() {
        // Classic nucleotide atom names and IUPAC ligand names with embedded primes/quotes.
        let src = r#"_atom.id "O5'" 'C3'' '2'-deoxyadenosine' "a"b""#;
        let tokens = lex_all(src).unwrap();
        assert_eq!(
            tokens,
            vec![
                TokenKind::Tag("_atom.id"),
                TokenKind::Quoted("O5'"),
                TokenKind::Quoted("C3'"),
                TokenKind::Quoted("2'-deoxyadenosine"),
                TokenKind::Quoted("a\"b"),
            ]
        );
    }

    #[test]
    fn handles_semicolon_text_fields_lf_and_crlf() {
        let src = "_seq.code\n;GIVEQCCTSICSLYQLENYCN\nFVNQHLCGSHLVEALYLVCGERGFFYTPKT\n;\n_next.val ok\n";
        let tokens = lex_all(src).unwrap();
        assert_eq!(
            tokens,
            vec![
                TokenKind::Tag("_seq.code"),
                TokenKind::TextField("GIVEQCCTSICSLYQLENYCN\nFVNQHLCGSHLVEALYLVCGERGFFYTPKT"),
                TokenKind::Tag("_next.val"),
                TokenKind::Value("ok"),
            ]
        );

        // CRLF variant
        let crlf = "_seq.code\r\n;line1\r\nline2\r\n;\r\n";
        let tokens = lex_all(crlf).unwrap();
        assert_eq!(
            tokens,
            vec![
                TokenKind::Tag("_seq.code"),
                TokenKind::TextField("line1\r\nline2"),
            ]
        );
    }

    #[test]
    fn semicolon_not_at_col1_is_ordinary_value() {
        let src = "_x.a foo;bar _x.b ;midline";
        let tokens = lex_all(src).unwrap();
        assert_eq!(
            tokens,
            vec![
                TokenKind::Tag("_x.a"),
                TokenKind::Value("foo;bar"),
                TokenKind::Tag("_x.b"),
                TokenKind::Value(";midline"),
            ]
        );
    }

    #[test]
    fn reports_exact_span_on_unterminated_string_and_textfield() {
        let err = lex_all("_a.b 'unterminated\n_c.d 1").unwrap_err();
        match err {
            StructureError::Syntax { span, .. } => {
                assert_eq!(span.line, 1);
                assert_eq!(span.col, 6);
            }
            other => panic!("unexpected error: {other:?}"),
        }

        let err = lex_all("_a.b\n;never closed\nstill open").unwrap_err();
        match err {
            StructureError::Syntax { span, .. } => {
                assert_eq!(span.line, 2);
                assert_eq!(span.col, 1);
            }
            other => panic!("unexpected error: {other:?}"),
        }
    }
}
