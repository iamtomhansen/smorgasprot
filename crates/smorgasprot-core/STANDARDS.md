# Scientific coding standards
*for (`smorgasprot-core`)*

Thomas Hansen, 3 Dec 2026

This document defines the self-imposed coding, documentation, and reproducibility standards for `smorgasprot-core`. My goal is **scientific legibility**: every module and algorithm should be accurate, reproducible, interpretable, and explainable to a domain scientist. This is my best attempt at bringing *literate programming* ([Ziemann, Poulain, & Bora, 2023](https://doi.org/10.1093/bib/bbad375)) to idiomatic Rust. This crate contains all the scientific and analytical code for SmörgåsProt, so it demands:
- Transparency
- Readability
- Scientific validity

---

## 1. Module-level reader's guide (`//!`)

Every `.rs` file in `smorgasprot-core` begins with a `//!` module-level doc comment that serves as a top-to-bottom reader's guide for `cargo doc` and human readers.

### Required Structure

```rust
//! One-to-two sentence summary of what this module does (displayed in parent module listings).
//!
//! ## Summary
//! Plain-English, explanation of the scientific or geometric problem solved here.
//! Introduce the main entry points (e.g., [`function_one`]) and primary data structures
//! (e.g., [`MyStruct`]) using intra-doc links, and describe the high-level data flow.
//!
//! ## Considerations
//! - Corner cases that are handled vs. explicitly not handled.
//! - Algorithmic or numerical trade-offs (e.g., why Algorithm B was chosen over Algorithm A).
//! - Physical units, coordinate conventions, and key invariants.
//!
//! ## References (if present)
//! - Author, A., Author, B., Author, C. (Year). Title of the work. https://doi.org/d.o.i.
//!
//! ## TODO
//! - Known limitations, optimizations, or future extensions.
```

---

## 2. Function-Level literate programming

- **Numbered algorithmic blocks**: Inside non-trivial scientific functions, use numbered comments (`// 1. ...`, `// 2. ...`, `// 3. ...`) to narrate *why* each computational step exists and how it transforms the data, even when helper functions perform the underlying work.
- **Docstrings (`///`)**: Document public functions, structs, and fields with their purpose, units (`Å`, `kcal/mol`, `radians`), and any preconditions.

---

## 3. References

This is scientific work, so references should be provided. This is most important for the underlying chemistry, so while there may be some optional references in computation or graphics like:

- **Blinn, J. F. (1982).** "A generalization of algebraic surface drawing." *ACM Transactions on Graphics*, 1(3), 235–256.

Any scientific constants, assumptions, and/or equations must be referenced.

- **Module-Level `## References`**: List full citations at the bottom of the module's `//!` doc using the format:
  ```text
  Name, A., Name, B., Name, C. (Year). Title. https://doi.org/d.o.i.
  ```
  List up to 3 authors; for 4 or more authors, use `First, A. et al.`.
- **Inline citations**: In function or struct docstrings, cite the method concisely (e.g., `Shrake & Rupley (1973)`) rather than repeating the full bibliographic entry.
- **Central bibliography**: All references are also collected in `REFERENCES.md` (maintained via Zotero).

---

## 4. Formatting & `cargo doc` conventions

- **Line length**: Wrap doc comments and code at **100 characters** (matching `rustfmt`).
- **Math**: `cargo doc` does not render LaTeX `$...$` without custom HTML headers. Use **Unicode math** (`Å`, `Δ`, `σ`, `π`, `≤`, `≥`, `×`, `·`, `²`) in prose and docstrings for clean readability in both the editor and generated docs.
- **Code examples (` ``` `)**: Reserve ` ```rust ` blocks for public API usage examples (since `cargo test` compiles them as doctests). Use numbered `// 1. ...` comments for internal algorithmic narration.

---

## 5. Numerical & reproducibility hygiene

- **Determinism**: Avoid letting non-deterministic iteration orders (e.g., `HashMap` / `HashSet`) leak into numerical results, mesh topology, or bond ordering.
- **Tolerances & edge cases**: Document floating-point tolerances (`eps`) with their physical/numerical rationale rather than leaving bare magic numbers. Explicitly handle or document degenerate inputs (e.g., collinear points, zero-norm vectors, empty selections).
- **Input verification**: Where appropriate, use `assert!` statements (e.g. `assert!(cell_size.is_finite() && cell_size > 0.0);`) to ensure valid arguments.
- **No magic numbers**: Even where arbitrary values could be used, constants makes the code self-documenting, e.g. `const DISC_SEGMENTS: usize = 64;`, and further allows for doc-strings to be added.
- **Verification**: Pair core algorithms with unit tests that verify physical or geometric invariants (symmetry, conservation, known analytical values, or reference structures).

---

## 6. Humanized code

AI coding speed things up, and allows a biochemist like me to (for example) write Jacobi eigenvector logic, but AI agents are sloppy.
- Every line of code in this crate requires human auditing.
- Once a module's docs (`## Summary` and `## Considerations`) sections are written by a human, **AI agents may not touch them**. If a code change invalidates, contradicts, or warrants an update, the AI should **inform the human scientist** so they can decide what to update.
