//! Space-group symmetry engine supporting both Hall notation (generative) and Hermann–Mauguin
//! notation (all 230 International Tables space groups plus standard & PDB settings).
//!
//! ## Summary
//! Rather than hardcoding tens of thousands of symmetry-operator matrices, [`parse_hall_symbol`]
//! implements Hall's generative notation (Hall 1981; International Tables Vol. B §1.4) to produce
//! the exact closed group of [`SymOp`]s directly from any valid Hall symbol (including lattice
//! centering and origin shifts). A compact table ([`SPACE_GROUP_TABLE`]) maps all 230
//! International Tables space groups—plus common monoclinic, orthorhombic, rhombohedral (`H 3` /
//! `R 3 :H` / `R 3 :R`), and origin-choice settings—to their canonical Hall symbols.
//!
//! ## Considerations
//! - **Canonical operator ordering**: Cyclic 4-fold generators emit powers in International Tables
//!   Vol. A order (`[1, 4², 4¹, 4³]`), 6-fold generators in `[1, 6², 6⁴, 6³, 6⁵, 6¹]`, and
//!   centering translations form the outer loop, matching PDB/mmCIF [`SymmetryCode`] indices
//!   (verified against `1TRZ.cif` `H 3`, `3ERZ.cif` `P 4 21 2`, and `7XE6.cif.gz` `P 32 2 1`).
//! - **Flexible H–M matching**: [`SpaceGroup::from_hm`] normalizes case, internal whitespace, and
//!   common PDB shorthand (e.g. `"P212121"`, `"P 21"`, `"P 1 21 1"`, `"C 2"`, `"H 3"`, `"R 3 :H"`,
//!   `"R 3 :R"`).
//! - **Arbitrary Hall symbols**: [`SpaceGroup::from_hall`] works for any syntactically valid Hall
//!   symbol, even non-standard settings not listed in [`SPACE_GROUP_TABLE`].
//!
//! ## References
//! - Hall, S. R. (1981). Space-group notation with an explicit origin. *Acta Cryst.* A37, 517–525.
//!   https://doi.org/10.1107/S0567739481001228
//! - Shmueli, U. (Ed.) (2008). International Tables for Crystallography, Volume B, §1.4:
//!   Space-Group Symbols for Computer Use. https://doi.org/10.1107/97809553602060000108

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::crystal::symop::{SymOp, SymmetryCode};
use crate::error::{Result, StructureError};

/// The seven crystallographic crystal systems.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum CrystalSystem {
    Triclinic,
    Monoclinic,
    Orthorhombic,
    Tetragonal,
    Trigonal,
    Hexagonal,
    Cubic,
}

impl CrystalSystem {
    /// Returns the crystal system for an International Tables space-group number (`1..=230`).
    pub const fn from_it_number(it_number: u16) -> Option<Self> {
        match it_number {
            1..=2 => Some(Self::Triclinic),
            3..=15 => Some(Self::Monoclinic),
            16..=74 => Some(Self::Orthorhombic),
            75..=142 => Some(Self::Tetragonal),
            143..=167 => Some(Self::Trigonal),
            168..=194 => Some(Self::Hexagonal),
            195..=230 => Some(Self::Cubic),
            _ => None,
        }
    }
}

/// Static International Tables space-group setting metadata mapping Hermann–Mauguin symbols to
/// canonical Hall symbols.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct SpaceGroupEntry {
    /// International Tables space-group number (`1..=230`).
    pub it_number: u16,
    /// Canonical spaced Hermann–Mauguin symbol (e.g. `"P 21 21 21"`, `"P 1 21 1"`, `"R 3 :H"`).
    pub hm_symbol: &'static str,
    /// Common short / PDB alias (e.g. `"P 21"`, `"H 3"`, `"C 2"`), or `""` if none.
    pub alias: &'static str,
    /// Canonical Hall symbol (e.g. `"P 2ac 2ab"`, `"P 2yb"`, `"R 3"`).
    pub hall_symbol: &'static str,
    /// Total multiplicity / group order (`|G|`), including lattice centering translations.
    pub order: u16,
}

/// Space group metadata attached to a [`crate::crystal::CrystalInfo`], supporting resolution from
/// Hermann–Mauguin notation, Hall notation, or International Tables number (`1..=230`).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SpaceGroup {
    /// Hermann–Mauguin symbol as deposited or canonicalized (e.g. `"H 3"`, `"P 21 21 21"`).
    pub hm_symbol: String,
    /// International Tables space-group number (`1..=230`), if known or resolved.
    pub it_number: Option<u16>,
    /// Hall symbol (e.g. `"R 3"`, `"P 2ac 2ab"`), if known or resolved.
    pub hall_symbol: Option<String>,
}

impl SpaceGroup {
    /// Resolves a space group from a Hermann–Mauguin symbol (case- and whitespace-insensitive,
    /// supporting both full and short PDB forms such as `"P212121"`, `"P 21"`, `"P 1 21 1"`,
    /// `"H 3"`, `"R 3 :H"`, `"R 3 :R"`, `"C 2"`, `"C 1 2 1"`).
    pub fn from_hm(hm: &str) -> Option<Self> {
        let entry = lookup_hm(hm)?;
        Some(Self {
            hm_symbol: entry.hm_symbol.to_owned(),
            it_number: Some(entry.it_number),
            hall_symbol: Some(entry.hall_symbol.to_owned()),
        })
    }

    /// Resolves a space group from any valid Hall symbol (e.g. `"P 2ac 2ab"`, `"R 3"`,
    /// `"-F 4 2 3"`, `"P 61 2 (0 0 5)"`). Validates the Hall symbol immediately.
    pub fn from_hall(hall: &str) -> Result<Self> {
        let trimmed = hall.trim();
        let _ = parse_hall_symbol(trimmed)?;
        if let Some(entry) = lookup_hall(trimmed) {
            Ok(Self {
                hm_symbol: entry.hm_symbol.to_owned(),
                it_number: Some(entry.it_number),
                hall_symbol: Some(entry.hall_symbol.to_owned()),
            })
        } else {
            Ok(Self {
                hm_symbol: trimmed.to_owned(),
                it_number: None,
                hall_symbol: Some(trimmed.to_owned()),
            })
        }
    }

    /// Returns the canonical International Tables setting for space-group number `1..=230`.
    pub fn from_number(it_number: u16) -> Option<Self> {
        let entry = SPACE_GROUP_TABLE.iter().find(|e| e.it_number == it_number)?;
        Some(Self {
            hm_symbol: entry.hm_symbol.to_owned(),
            it_number: Some(entry.it_number),
            hall_symbol: Some(entry.hall_symbol.to_owned()),
        })
    }

    /// Resolves the canonical Hall symbol for this space group (checking `hall_symbol`, then
    /// `hm_symbol`, then `it_number`).
    pub fn resolve_hall(&self) -> Result<&str> {
        if let Some(hall) = &self.hall_symbol
            && !hall.trim().is_empty()
        {
            return Ok(hall.trim());
        }
        if let Some(entry) = lookup_hm(&self.hm_symbol) {
            return Ok(entry.hall_symbol);
        }
        if let Some(num) = self.it_number
            && let Some(entry) = SPACE_GROUP_TABLE.iter().find(|e| e.it_number == num)
        {
            return Ok(entry.hall_symbol);
        }
        Err(StructureError::InvalidValue {
            name: "space_group".to_owned(),
            category: "symmetry".to_owned(),
            field: "space_group_name_H-M".to_owned(),
            value: self.hm_symbol.clone(),
            span: None,
        })
    }

    /// Generates the complete, closed list of symmetry operations for this space group in
    /// canonical International Tables order (identity at index 0).
    pub fn operations(&self) -> Result<Vec<SymOp>> {
        let hall = self.resolve_hall()?;
        parse_hall_symbol(hall)
    }

    /// Resolves a 1-based PDB/mmCIF [`SymmetryCode`] (e.g. `3_655`) into `(SymOp, cell_shift)`.
    pub fn resolve_code(&self, code: SymmetryCode) -> Result<(SymOp, [i8; 3])> {
        let ops = self.operations()?;
        let idx = code.op_index.checked_sub(1).map(|i| i as usize);
        let op = idx.and_then(|i| ops.get(i).copied()).ok_or_else(|| {
            StructureError::InvalidValue {
                name: self.hm_symbol.clone(),
                category: "symmetry".to_owned(),
                field: "symmetry_code".to_owned(),
                value: code.to_string(),
                span: None,
            }
        })?;
        Ok((op, code.cell_shift))
    }

    /// Returns the crystal system, if the International Tables number is known or resolvable.
    pub fn crystal_system(&self) -> Option<CrystalSystem> {
        let num = self
            .it_number
            .or_else(|| lookup_hm(&self.hm_symbol).map(|e| e.it_number))
            .or_else(|| self.hall_symbol.as_deref().and_then(lookup_hall).map(|e| e.it_number))?;
        CrystalSystem::from_it_number(num)
    }

    /// Returns true if the space group contains a center of inversion (`R = -I`).
    pub fn is_centrosymmetric(&self) -> Result<bool> {
        Ok(self.operations()?.iter().any(|op| op.rot == SymOp::INVERSION.rot))
    }

    /// Returns true if every symmetry operation is proper (`det == +1`), i.e. one of the 65
    /// chiral (Sohncke) space groups compatible with biological macromolecules.
    pub fn is_sohncke(&self) -> Result<bool> {
        Ok(self.operations()?.iter().all(SymOp::is_proper))
    }

    /// Returns the lattice centering symbol (`'P'`, `'A'`, `'B'`, `'C'`, `'I'`, `'F'`, `'R'`,
    /// `'S'`, `'T'`, `'H'`).
    pub fn centering(&self) -> Result<char> {
        let hall = self.resolve_hall()?;
        let first = hall.split_whitespace().next().unwrap_or_default();
        let sym = first.strip_prefix('-').unwrap_or(first);
        sym.chars().next().map(|c| c.to_ascii_uppercase()).ok_or_else(|| invalid_hall(hall))
    }
}

// --- Hall Symbol Generator ----------------------------------------------------------------------

/// Parses any valid Hall symbol (Hall 1981; International Tables Vol. B §1.4) and generates the
/// complete closed list of [`SymOp`]s in canonical International Tables order.
pub fn parse_hall_symbol(hall: &str) -> Result<Vec<SymOp>> {
    let trimmed = hall.trim();
    if trimmed.is_empty() {
        return Err(invalid_hall(hall));
    }

    // 1. Split off optional trailing origin shift `( vx vy vz )` in twelfths.
    let (body, origin_shift) = if let Some((before, after)) = trimmed.split_once('(') {
        let inner = after.split_once(')').ok_or_else(|| invalid_hall(hall))?.0;
        let parts: Vec<&str> = inner.split_whitespace().collect();
        if parts.len() != 3 {
            return Err(invalid_hall(hall));
        }
        let vx: i8 = parts[0].parse().map_err(|_| invalid_hall(hall))?;
        let vy: i8 = parts[1].parse().map_err(|_| invalid_hall(hall))?;
        let vz: i8 = parts[2].parse().map_err(|_| invalid_hall(hall))?;
        (before.trim(), Some([vx, vy, vz]))
    } else {
        (trimmed, None)
    };

    let mut tokens = body.split_whitespace();
    let lattice_tok = tokens.next().ok_or_else(|| invalid_hall(hall))?;

    // 2. Leading `-` indicates centrosymmetry; the lattice letter defines centering translations.
    let (centrosymmetric, lattice_str) = match lattice_tok.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, lattice_tok),
    };
    if lattice_str.len() != 1 {
        return Err(invalid_hall(hall));
    }
    let lattice_char = lattice_str.as_bytes()[0].to_ascii_uppercase() as char;
    let centering = lattice_translations(lattice_char).ok_or_else(|| invalid_hall(hall))?;

    // 3. Parse generator tokens (`[ - ] N [ axis ] [ trans... ]`).
    let mut generators: Vec<SymOp> = Vec::new();
    let mut prev_n: Option<u8> = None;
    let mut prev_axis: char = 'z';

    for (idx, tok) in tokens.enumerate() {
        let (gen_op, n, axis) = parse_hall_generator(tok, idx, prev_n, prev_axis, hall)?;
        generators.push(gen_op);
        prev_n = Some(n);
        if matches!(axis, 'x' | 'y' | 'z' | '*') {
            prev_axis = axis;
        }
    }

    if centrosymmetric {
        generators.push(SymOp::INVERSION);
    }

    // 4. Close the primitive subgroup in canonical IT Vol. A order.
    let mut prim_ops: Vec<SymOp> = vec![SymOp::IDENTITY];
    for (g_idx, gen_op) in generators.iter().enumerate() {
        if g_idx == 0 && prim_ops.len() == 1 {
            let order = gen_op.order();
            let powers: &[u8] = match order {
                4 => &[0, 2, 1, 3],
                6 => &[0, 2, 4, 3, 5, 1],
                _ => &[],
            };
            if !powers.is_empty() {
                for &p in &powers[1..] {
                    let mut op = SymOp::IDENTITY;
                    for _ in 0..p {
                        op = op.compose(gen_op);
                    }
                    if !prim_ops.contains(&op) {
                        prim_ops.push(op);
                    }
                }
                continue;
            }
        }

        // For tetragonal dihedral groups (`4 2 2`, `P 4 21 2`, etc.), International Tables lists
        // `2_y` (`4² * 2_x`) before `2_x` so ops 5..8 follow `[-x,y,-z; x,-y,-z; y,x,-z; -y,-x,-z]`.
        let effective_gen = if g_idx == 1
            && prim_ops.len() == 4
            && gen_op.order() == 2
            && gen_op.rot == [[1, 0, 0], [0, -1, 0], [0, 0, -1]]
            && prim_ops[1].rot == [[-1, 0, 0], [0, -1, 0], [0, 0, 1]]
        {
            prim_ops[1].compose(gen_op)
        } else {
            *gen_op
        };

        // Multiply existing coset on the left by `effective_gen` first (preserves IT Vol. A order
        // for dihedral/trigonal groups such as `P 32 2 1`), then close to full group.
        let existing_len = prim_ops.len();
        for i in 0..existing_len {
            let prod = effective_gen.compose(&prim_ops[i]);
            if !prim_ops.contains(&prod) {
                prim_ops.push(prod);
            }
        }
        close_group(&mut prim_ops);
    }

    // 5. Apply lattice centering translations as the outer loop (IT Vol. A convention).
    let mut all_ops = Vec::with_capacity(centering.len() * prim_ops.len());
    for &cen in centering {
        let shift_op = SymOp::from_translation(cen);
        for op in &prim_ops {
            let combined = shift_op.compose(op);
            if !all_ops.contains(&combined) {
                all_ops.push(combined);
            }
        }
    }

    // 6. Apply optional Hall origin shift `( vx vy vz )` to every operation.
    if let Some(v) = origin_shift {
        for op in &mut all_ops {
            *op = op.shift_origin(v);
        }
    }

    Ok(all_ops)
}

/// Closes `ops` under composition until no new elements are produced.
fn close_group(ops: &mut Vec<SymOp>) {
    let mut i = 0;
    while i < ops.len() {
        let a = ops[i];
        let mut j = 0;
        while j < ops.len() {
            let prod = a.compose(&ops[j]);
            if !ops.contains(&prod) {
                ops.push(prod);
            }
            j += 1;
        }
        i += 1;
    }
}

/// Centering translations (in twelfths) for Hall lattice symbols.
fn lattice_translations(lattice: char) -> Option<&'static [[i8; 3]]> {
    const P: [[i8; 3]; 1] = [[0, 0, 0]];
    const A: [[i8; 3]; 2] = [[0, 0, 0], [0, 6, 6]];
    const B: [[i8; 3]; 2] = [[0, 0, 0], [6, 0, 6]];
    const C: [[i8; 3]; 2] = [[0, 0, 0], [6, 6, 0]];
    const I: [[i8; 3]; 2] = [[0, 0, 0], [6, 6, 6]];
    const R: [[i8; 3]; 3] = [[0, 0, 0], [8, 4, 4], [4, 8, 8]];
    const S: [[i8; 3]; 3] = [[0, 0, 0], [4, 4, 8], [8, 8, 4]];
    const T: [[i8; 3]; 3] = [[0, 0, 0], [4, 8, 4], [8, 4, 8]];
    const F: [[i8; 3]; 4] = [[0, 0, 0], [0, 6, 6], [6, 0, 6], [6, 6, 0]];
    const H: [[i8; 3]; 3] = [[0, 0, 0], [8, 4, 0], [4, 8, 0]];
    match lattice {
        'P' => Some(&P),
        'A' => Some(&A),
        'B' => Some(&B),
        'C' => Some(&C),
        'I' => Some(&I),
        'R' => Some(&R),
        'S' => Some(&S),
        'T' => Some(&T),
        'F' => Some(&F),
        'H' => Some(&H),
        _ => None,
    }
}

/// Parses one Hall generator token (`[ - ] N [ axis ] [ trans... ]`).
fn parse_hall_generator(
    tok: &str,
    idx: usize,
    prev_n: Option<u8>,
    prev_axis: char,
    full: &str,
) -> Result<(SymOp, u8, char)> {
    let bytes = tok.as_bytes();
    let mut i = 0;
    if bytes.is_empty() {
        return Err(invalid_hall(full));
    }

    let improper = if bytes[i] == b'-' {
        i += 1;
        true
    } else {
        false
    };
    if i >= bytes.len() {
        return Err(invalid_hall(full));
    }

    let n = match bytes[i] {
        b'1' => 1u8,
        b'2' => 2u8,
        b'3' => 3u8,
        b'4' => 4u8,
        b'6' => 6u8,
        _ => return Err(invalid_hall(full)),
    };
    i += 1;

    // Optional explicit axis (`x`, `y`, `z`, `'`, `"`, `*`).
    let explicit_axis = if i < bytes.len()
        && matches!(bytes[i], b'x' | b'y' | b'z' | b'\'' | b'"' | b'*')
    {
        let a = bytes[i] as char;
        i += 1;
        Some(a)
    } else {
        None
    };

    // Apply Hall (1981) Table 2 default axis rules when axis is omitted.
    let axis = explicit_axis.unwrap_or_else(|| {
        if n == 1 {
            'z'
        } else if idx == 0 {
            'z'
        } else if idx == 1 {
            if n == 2 && (matches!(prev_n, Some(3 | 6)) || prev_axis == '*') {
                '\''
            } else if n == 2 {
                match prev_axis {
                    'x' => 'y',
                    'y' => 'z',
                    _ => 'x',
                }
            } else if n == 3 {
                '*'
            } else {
                'z'
            }
        } else if idx == 2 && n == 3 {
            '*'
        } else {
            'x'
        }
    });

    let rot = hall_rotation_matrix(n, axis, prev_axis).ok_or_else(|| invalid_hall(full))?;

    // Accumulate translation letters (`a..w`, `d`, `n`) and screw digits (`1..5`).
    let mut trans = [0i32; 3];
    while i < bytes.len() {
        let b = bytes[i];
        i += 1;
        match b {
            b'a' => trans[0] += 6,
            b'b' => trans[1] += 6,
            b'c' => trans[2] += 6,
            b'n' => {
                trans[0] += 6;
                trans[1] += 6;
                trans[2] += 6;
            }
            b'u' => trans[0] += 3,
            b'v' => trans[1] += 3,
            b'w' => trans[2] += 3,
            b'd' => {
                trans[0] += 3;
                trans[1] += 3;
                trans[2] += 3;
            }
            b'1'..=b'5' => {
                let screw = (b - b'0') as i32;
                if screw >= n as i32 {
                    return Err(invalid_hall(full));
                }
                let ax_idx = match axis {
                    'x' => 0,
                    'y' => 1,
                    'z' => 2,
                    _ => return Err(invalid_hall(full)),
                };
                trans[ax_idx] += screw * (12 / n as i32);
            }
            _ => return Err(invalid_hall(full)),
        }
    }

    let mut op = SymOp::new(rot, [trans[0] as i8, trans[1] as i8, trans[2] as i8]);
    if improper {
        op = op.negate_rotation();
    }
    Ok((op, n, axis))
}

/// Exact integer rotation matrix for a Hall generator `(n, axis)` given the preceding axis.
fn hall_rotation_matrix(n: u8, axis: char, prev_axis: char) -> Option<[[i8; 3]; 3]> {
    match (n, axis) {
        (1, _) => Some([[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
        (2, 'x') => Some([[1, 0, 0], [0, -1, 0], [0, 0, -1]]),
        (2, 'y') => Some([[-1, 0, 0], [0, 1, 0], [0, 0, -1]]),
        (2, 'z') => Some([[-1, 0, 0], [0, -1, 0], [0, 0, 1]]),
        (2, '\'') => match prev_axis {
            'x' => Some([[-1, 0, 0], [0, 0, -1], [0, -1, 0]]),
            'y' => Some([[0, 0, -1], [0, -1, 0], [-1, 0, 0]]),
            _ => Some([[0, -1, 0], [-1, 0, 0], [0, 0, -1]]),
        },
        (2, '"') => match prev_axis {
            'x' => Some([[-1, 0, 0], [0, 0, 1], [0, 1, 0]]),
            'y' => Some([[0, 0, 1], [0, -1, 0], [1, 0, 0]]),
            _ => Some([[0, 1, 0], [1, 0, 0], [0, 0, -1]]),
        },
        (3, 'x') => Some([[1, 0, 0], [0, 0, -1], [0, 1, -1]]),
        (3, 'y') => Some([[-1, 0, 1], [0, 1, 0], [-1, 0, 0]]),
        (3, 'z') => Some([[0, -1, 0], [1, -1, 0], [0, 0, 1]]),
        (3, '*') => Some([[0, 0, 1], [1, 0, 0], [0, 1, 0]]),
        (4, 'x') => Some([[1, 0, 0], [0, 0, -1], [0, 1, 0]]),
        (4, 'y') => Some([[0, 0, 1], [0, 1, 0], [-1, 0, 0]]),
        (4, 'z') => Some([[0, -1, 0], [1, 0, 0], [0, 0, 1]]),
        (6, 'x') => Some([[1, 0, 0], [0, 1, -1], [0, 1, 0]]),
        (6, 'y') => Some([[0, 0, 1], [0, 1, 0], [-1, 0, 1]]),
        (6, 'z') => Some([[1, -1, 0], [1, 0, 0], [0, 0, 1]]),
        _ => None,
    }
}

fn invalid_hall(hall: &str) -> StructureError {
    StructureError::InvalidValue {
        name: "space_group".to_owned(),
        category: "symmetry".to_owned(),
        field: "hall_symbol".to_owned(),
        value: hall.to_owned(),
        span: None,
    }
}

// --- Lookup Helpers -----------------------------------------------------------------------------

/// Normalizes a Hermann–Mauguin symbol for comparison (strips spaces/underscores, uppercases).
fn normalize_hm(s: &str) -> String {
    s.chars()
        .filter(|c| !c.is_ascii_whitespace() && *c != '_')
        .map(|c| c.to_ascii_uppercase())
        .collect()
}

/// Looks up a Hermann–Mauguin symbol (accepting full, short, spaceless, and legacy PDB variants).
fn lookup_hm(hm: &str) -> Option<&'static SpaceGroupEntry> {
    let trimmed = hm.trim();
    if trimmed.is_empty() {
        return None;
    }
    // 1. Exact case-insensitive match on canonical H–M or alias first (prevents e.g. `P 2 1 1`
    //    from colliding with `P 21 1` if spaces carry meaning).
    for entry in SPACE_GROUP_TABLE {
        if entry.hm_symbol.eq_ignore_ascii_case(trimmed)
            || (!entry.alias.is_empty() && entry.alias.eq_ignore_ascii_case(trimmed))
        {
            return Some(entry);
        }
    }
    // 2. Spaceless normalized match (handles `"P212121"`, `"P1211"`, `"R3:H"`, `"H3"`, etc.).
    let norm = normalize_hm(trimmed);
    for entry in SPACE_GROUP_TABLE {
        if normalize_hm(entry.hm_symbol) == norm
            || (!entry.alias.is_empty() && normalize_hm(entry.alias) == norm)
        {
            return Some(entry);
        }
    }
    // 3. Fallback: if someone wrote `"R 3"` without `:H`/`:R`, PDB/mmCIF defaults to hexagonal `:H`.
    if norm.starts_with('R') && !norm.contains(':') {
        let hex_form = format!("{norm}:H");
        for entry in SPACE_GROUP_TABLE {
            if normalize_hm(entry.hm_symbol) == hex_form {
                return Some(entry);
            }
        }
    }
    None
}

/// Looks up a Hall symbol in [`SPACE_GROUP_TABLE`].
fn lookup_hall(hall: &str) -> Option<&'static SpaceGroupEntry> {
    let norm = hall.split_whitespace().collect::<Vec<_>>().join(" ");
    SPACE_GROUP_TABLE.iter().find(|e| e.hall_symbol.eq_ignore_ascii_case(&norm))
}

// --- Complete International Tables Vol. A Space-Group Table (1..=230 + Common PDB Settings) -----

const fn sg(
    it_number: u16,
    hm_symbol: &'static str,
    alias: &'static str,
    hall_symbol: &'static str,
    order: u16,
) -> SpaceGroupEntry {
    SpaceGroupEntry { it_number, hm_symbol, alias, hall_symbol, order }
}

/// Compact table of all 230 International Tables space groups plus standard alternate settings
/// (monoclinic cell/axis choices, orthorhombic permutations, rhombohedral `:H`/`H`/`:R`, and
/// centrosymmetric origin choices 1 & 2). Every entry's symmetry operations are generated on
/// demand from `hall_symbol` by [`parse_hall_symbol`].
pub const SPACE_GROUP_TABLE: &[SpaceGroupEntry] = &[
    // --- Triclinic (1–2) ---
    sg(1, "P 1", "", "P 1", 1),
    sg(2, "P -1", "", "-P 1", 2),
    // --- Monoclinic (3–15): unique axis b (standard) + common PDB/cell choices ---
    sg(3, "P 1 2 1", "P 2", "P 2y", 2),
    sg(3, "P 1 1 2", "", "P 2", 2),
    sg(3, "P 2 1 1", "", "P 2x", 2),
    sg(4, "P 1 21 1", "P 21", "P 2yb", 2),
    sg(4, "P 1 1 21", "", "P 2c", 2),
    sg(4, "P 21 1 1", "", "P 2xa", 2),
    sg(5, "C 1 2 1", "C 2", "C 2y", 4),
    sg(5, "A 1 2 1", "A 2", "A 2y", 4),
    sg(5, "I 1 2 1", "I 2", "I 2y", 4),
    sg(5, "A 1 1 2", "", "A 2", 4),
    sg(5, "B 1 1 2", "B 2", "B 2", 4),
    sg(6, "P 1 m 1", "P m", "P -2y", 2),
    sg(6, "P 1 1 m", "", "P -2", 2),
    sg(7, "P 1 c 1", "P c", "P -2yc", 2),
    sg(7, "P 1 n 1", "P n", "P -2yac", 2),
    sg(7, "P 1 a 1", "P a", "P -2ya", 2),
    sg(8, "C 1 m 1", "C m", "C -2y", 4),
    sg(8, "A 1 m 1", "A m", "A -2y", 4),
    sg(8, "I 1 m 1", "I m", "I -2y", 4),
    sg(9, "C 1 c 1", "C c", "C -2yc", 4),
    sg(9, "A 1 n 1", "A n", "A -2yac", 4),
    sg(9, "I 1 a 1", "I a", "I -2ya", 4),
    sg(10, "P 1 2/m 1", "P 2/m", "-P 2y", 4),
    sg(11, "P 1 21/m 1", "P 21/m", "-P 2yb", 4),
    sg(12, "C 1 2/m 1", "C 2/m", "-C 2y", 8),
    sg(12, "A 1 2/m 1", "A 2/m", "-A 2y", 8),
    sg(12, "I 1 2/m 1", "I 2/m", "-I 2y", 8),
    sg(13, "P 1 2/c 1", "P 2/c", "-P 2yc", 4),
    sg(13, "P 1 2/n 1", "P 2/n", "-P 2yac", 4),
    sg(13, "P 1 2/a 1", "P 2/a", "-P 2ya", 4),
    sg(14, "P 1 21/c 1", "P 21/c", "-P 2ybc", 4),
    sg(14, "P 1 21/n 1", "P 21/n", "-P 2yn", 4),
    sg(14, "P 1 21/a 1", "P 21/a", "-P 2yab", 4),
    sg(15, "C 1 2/c 1", "C 2/c", "-C 2yc", 8),
    sg(15, "A 1 2/n 1", "A 2/n", "-A 2yac", 8),
    sg(15, "I 1 2/a 1", "I 2/a", "-I 2ya", 8),
    // --- Orthorhombic (16–74) ---
    sg(16, "P 2 2 2", "", "P 2 2", 4),
    sg(17, "P 2 2 21", "", "P 2c 2", 4),
    sg(17, "P 21 2 2", "", "P 2 2a", 4),
    sg(17, "P 2 21 2", "", "P 2 2b", 4),
    sg(18, "P 21 21 2", "", "P 2 2ab", 4),
    sg(18, "P 2 21 21", "", "P 2bc 2", 4),
    sg(18, "P 21 2 21", "", "P 2ac 2ac", 4),
    sg(19, "P 21 21 21", "", "P 2ac 2ab", 4),
    sg(20, "C 2 2 21", "", "C 2c 2", 8),
    sg(20, "A 21 2 2", "", "A 2 2a", 8),
    sg(20, "B 2 21 2", "", "B 2 2b", 8),
    sg(21, "C 2 2 2", "", "C 2 2", 8),
    sg(21, "A 2 2 2", "", "A 2 2", 8),
    sg(21, "B 2 2 2", "", "B 2 2", 8),
    sg(22, "F 2 2 2", "", "F 2 2", 16),
    sg(23, "I 2 2 2", "", "I 2 2", 8),
    sg(24, "I 21 21 21", "", "I 2b 2c", 8),
    sg(25, "P m m 2", "", "P 2 -2", 4),
    sg(26, "P m c 21", "", "P 2c -2", 4),
    sg(27, "P c c 2", "", "P 2 -2c", 4),
    sg(28, "P m a 2", "", "P 2 -2a", 4),
    sg(29, "P c a 21", "", "P 2c -2ac", 4),
    sg(30, "P n c 2", "", "P 2 -2bc", 4),
    sg(31, "P m n 21", "", "P 2ac -2", 4),
    sg(32, "P b a 2", "", "P 2 -2ab", 4),
    sg(33, "P n a 21", "", "P 2c -2n", 4),
    sg(34, "P n n 2", "", "P 2 -2n", 4),
    sg(35, "C m m 2", "", "C 2 -2", 8),
    sg(36, "C m c 21", "", "C 2c -2", 8),
    sg(37, "C c c 2", "", "C 2 -2c", 8),
    sg(38, "A m m 2", "", "A 2 -2", 8),
    sg(39, "A b m 2", "A e m 2", "A 2 -2c", 8),
    sg(40, "A m a 2", "", "A 2 -2a", 8),
    sg(41, "A b a 2", "A e a 2", "A 2 -2ac", 8),
    sg(42, "F m m 2", "", "F 2 -2", 16),
    sg(43, "F d d 2", "", "F 2 -2d", 16),
    sg(44, "I m m 2", "", "I 2 -2", 8),
    sg(45, "I b a 2", "", "I 2 -2c", 8),
    sg(46, "I m a 2", "", "I 2 -2a", 8),
    sg(47, "P m m m", "", "-P 2 2", 8),
    sg(48, "P n n n :2", "P n n n", "-P 2ab 2bc", 8),
    sg(48, "P n n n :1", "", "P 2 2 -1n", 8),
    sg(49, "P c c m", "", "-P 2 2c", 8),
    sg(50, "P b a n :2", "P b a n", "-P 2ab 2b", 8),
    sg(50, "P b a n :1", "", "P 2 2 -1ab", 8),
    sg(51, "P m m a", "", "-P 2a 2a", 8),
    sg(52, "P n n a", "", "-P 2a 2bc", 8),
    sg(53, "P m n a", "", "-P 2ac 2", 8),
    sg(54, "P c c a", "", "-P 2a 2ac", 8),
    sg(55, "P b a m", "", "-P 2 2ab", 8),
    sg(56, "P c c n", "", "-P 2ab 2ac", 8),
    sg(57, "P b c m", "", "-P 2c 2b", 8),
    sg(58, "P n n m", "", "-P 2 2n", 8),
    sg(59, "P m m n :2", "P m m n", "-P 2ab 2a", 8),
    sg(59, "P m m n :1", "", "P 2 2ab -1ab", 8),
    sg(60, "P b c n", "", "-P 2n 2ab", 8),
    sg(61, "P b c a", "", "-P 2ac 2ab", 8),
    sg(62, "P n m a", "", "-P 2ac 2n", 8),
    sg(63, "C m c m", "", "-C 2c 2", 16),
    sg(64, "C m c a", "C m c e", "-C 2bc 2", 16),
    sg(65, "C m m m", "", "-C 2 2", 16),
    sg(66, "C c c m", "", "-C 2 2c", 16),
    sg(67, "C m m a", "C m m e", "-C 2b 2", 16),
    sg(68, "C c c a :2", "C c c a", "-C 2b 2bc", 16),
    sg(68, "C c c a :1", "C c c e :1", "C 2 2 -1bc", 16),
    sg(69, "F m m m", "", "-F 2 2", 32),
    sg(70, "F d d d :2", "F d d d", "-F 2uv 2vw", 32),
    sg(70, "F d d d :1", "", "F 2 2 -1d", 32),
    sg(71, "I m m m", "", "-I 2 2", 16),
    sg(72, "I b a m", "", "-I 2 2c", 16),
    sg(73, "I b c a", "", "-I 2b 2c", 16),
    sg(74, "I m m a", "", "-I 2b 2", 16),
    // --- Tetragonal (75–142) ---
    sg(75, "P 4", "", "P 4", 4),
    sg(76, "P 41", "", "P 4w", 4),
    sg(77, "P 42", "", "P 4c", 4),
    sg(78, "P 43", "", "P 4cw", 4),
    sg(79, "I 4", "", "I 4", 8),
    sg(80, "I 41", "", "I 4bw", 8),
    sg(81, "P -4", "", "P -4", 4),
    sg(82, "I -4", "", "I -4", 8),
    sg(83, "P 4/m", "", "-P 4", 8),
    sg(84, "P 42/m", "", "-P 4c", 8),
    sg(85, "P 4/n :2", "P 4/n", "-P 4a", 8),
    sg(85, "P 4/n :1", "", "P 4ab -1ab", 8),
    sg(86, "P 42/n :2", "P 42/n", "-P 4bc", 8),
    sg(86, "P 42/n :1", "", "P 4n -1n", 8),
    sg(87, "I 4/m", "", "-I 4", 16),
    sg(88, "I 41/a :2", "I 41/a", "-I 4ad", 16),
    sg(88, "I 41/a :1", "", "I 4bw -1bw", 16),
    sg(89, "P 4 2 2", "", "P 4 2", 8),
    sg(90, "P 4 21 2", "", "P 4ab 2ab", 8),
    sg(91, "P 41 2 2", "", "P 4w 2c", 8),
    sg(92, "P 41 21 2", "", "P 4abw 2nw", 8),
    sg(93, "P 42 2 2", "", "P 4c 2", 8),
    sg(94, "P 42 21 2", "", "P 4n 2n", 8),
    sg(95, "P 43 2 2", "", "P 4cw 2c", 8),
    sg(96, "P 43 21 2", "", "P 4nw 2abw", 8),
    sg(97, "I 4 2 2", "", "I 4 2", 16),
    sg(98, "I 41 2 2", "", "I 4bw 2bw", 16),
    sg(99, "P 4 m m", "", "P 4 -2", 8),
    sg(100, "P 4 b m", "", "P 4 -2ab", 8),
    sg(101, "P 42 c m", "", "P 4c -2c", 8),
    sg(102, "P 42 n m", "", "P 4n -2n", 8),
    sg(103, "P 4 c c", "", "P 4 -2c", 8),
    sg(104, "P 4 n c", "", "P 4 -2n", 8),
    sg(105, "P 42 m c", "", "P 4c -2", 8),
    sg(106, "P 42 b c", "", "P 4c -2ab", 8),
    sg(107, "I 4 m m", "", "I 4 -2", 16),
    sg(108, "I 4 c m", "", "I 4 -2c", 16),
    sg(109, "I 41 m d", "", "I 4bw -2", 16),
    sg(110, "I 41 c d", "", "I 4bw -2c", 16),
    sg(111, "P -4 2 m", "", "P -4 2", 8),
    sg(112, "P -4 2 c", "", "P -4 2c", 8),
    sg(113, "P -4 21 m", "", "P -4 2ab", 8),
    sg(114, "P -4 21 c", "", "P -4 2n", 8),
    sg(115, "P -4 m 2", "", "P -4 -2", 8),
    sg(116, "P -4 c 2", "", "P -4 -2c", 8),
    sg(117, "P -4 b 2", "", "P -4 -2ab", 8),
    sg(118, "P -4 n 2", "", "P -4 -2n", 8),
    sg(119, "I -4 m 2", "", "I -4 -2", 16),
    sg(120, "I -4 c 2", "", "I -4 -2c", 16),
    sg(121, "I -4 2 m", "", "I -4 2", 16),
    sg(122, "I -4 2 d", "", "I -4 2bw", 16),
    sg(123, "P 4/m m m", "", "-P 4 2", 16),
    sg(124, "P 4/m c c", "", "-P 4 2c", 16),
    sg(125, "P 4/n b m :2", "P 4/n b m", "-P 4a 2b", 16),
    sg(125, "P 4/n b m :1", "", "P 4 2 -1ab", 16),
    sg(126, "P 4/n n c :2", "P 4/n n c", "-P 4a 2bc", 16),
    sg(126, "P 4/n n c :1", "", "P 4 2 -1n", 16),
    sg(127, "P 4/m b m", "", "-P 4 2ab", 16),
    sg(128, "P 4/m n c", "", "-P 4 2n", 16),
    sg(129, "P 4/n m m :2", "P 4/n m m", "-P 4a 2a", 16),
    sg(129, "P 4/n m m :1", "", "P 4ab 2ab -1ab", 16),
    sg(130, "P 4/n c c :2", "P 4/n c c", "-P 4a 2ac", 16),
    sg(130, "P 4/n c c :1", "", "P 4ab 2n -1ab", 16),
    sg(131, "P 42/m m c", "", "-P 4c 2", 16),
    sg(132, "P 42/m c m", "", "-P 4c 2c", 16),
    sg(133, "P 42/n b c :2", "P 42/n b c", "-P 4ac 2b", 16),
    sg(133, "P 42/n b c :1", "", "P 4n 2c -1n", 16),
    sg(134, "P 42/n n m :2", "P 42/n n m", "-P 4ac 2bc", 16),
    sg(134, "P 42/n n m :1", "", "P 4n 2 -1n", 16),
    sg(135, "P 42/m b c", "", "-P 4c 2ab", 16),
    sg(136, "P 42/m n m", "", "-P 4n 2n", 16),
    sg(137, "P 42/n m c :2", "P 42/n m c", "-P 4ac 2a", 16),
    sg(137, "P 42/n m c :1", "", "P 4n 2n -1n", 16),
    sg(138, "P 42/n c m :2", "P 42/n c m", "-P 4ac 2ac", 16),
    sg(138, "P 42/n c m :1", "", "P 4n 2ab -1n", 16),
    sg(139, "I 4/m m m", "", "-I 4 2", 32),
    sg(140, "I 4/m c m", "", "-I 4 2c", 32),
    sg(141, "I 41/a m d :2", "I 41/a m d", "-I 4bd 2", 32),
    sg(141, "I 41/a m d :1", "", "I 4bw 2bw -1bw", 32),
    sg(142, "I 41/a c d :2", "I 41/a c d", "-I 4bd 2c", 32),
    sg(142, "I 41/a c d :1", "", "I 4bw 2aw -1bw", 32),
    // --- Trigonal (143–167): hexagonal (:H / H) & rhombohedral (:R) settings ---
    sg(143, "P 3", "", "P 3", 3),
    sg(144, "P 31", "", "P 31", 3),
    sg(145, "P 32", "", "P 32", 3),
    sg(146, "R 3 :H", "H 3", "R 3", 9),
    sg(146, "R 3 :R", "", "P 3*", 3),
    sg(147, "P -3", "", "-P 3", 6),
    sg(148, "R -3 :H", "H -3", "-R 3", 18),
    sg(148, "R -3 :R", "", "-P 3*", 6),
    sg(149, "P 3 1 2", "", "P 3 2", 6),
    sg(150, "P 3 2 1", "", "P 3 2\"", 6),
    sg(151, "P 31 1 2", "", "P 31 2 (0 0 4)", 6),
    sg(152, "P 31 2 1", "", "P 31 2\"", 6),
    sg(153, "P 32 1 2", "", "P 32 2 (0 0 2)", 6),
    sg(154, "P 32 2 1", "", "P 32 2\"", 6),
    sg(155, "R 3 2 :H", "H 3 2", "R 3 2\"", 18),
    sg(155, "R 3 2 :R", "", "P 3* 2", 6),
    sg(156, "P 3 m 1", "", "P 3 -2\"", 6),
    sg(157, "P 3 1 m", "", "P 3 -2", 6),
    sg(158, "P 3 c 1", "", "P 3 -2\"c", 6),
    sg(159, "P 3 1 c", "", "P 3 -2c", 6),
    sg(160, "R 3 m :H", "H 3 m", "R 3 -2\"", 18),
    sg(160, "R 3 m :R", "", "P 3* -2", 6),
    sg(161, "R 3 c :H", "H 3 c", "R 3 -2\"c", 18),
    sg(161, "R 3 c :R", "", "P 3* -2n", 6),
    sg(162, "P -3 1 m", "", "-P 3 2", 12),
    sg(163, "P -3 1 c", "", "-P 3 2c", 12),
    sg(164, "P -3 m 1", "", "-P 3 2\"", 12),
    sg(165, "P -3 c 1", "", "-P 3 2\"c", 12),
    sg(166, "R -3 m :H", "H -3 m", "-R 3 2\"", 36),
    sg(166, "R -3 m :R", "", "-P 3* 2", 12),
    sg(167, "R -3 c :H", "H -3 c", "-R 3 2\"c", 36),
    sg(167, "R -3 c :R", "", "-P 3* 2n", 12),
    // --- Hexagonal (168–194) ---
    sg(168, "P 6", "", "P 6", 6),
    sg(169, "P 61", "", "P 61", 6),
    sg(170, "P 65", "", "P 65", 6),
    sg(171, "P 62", "", "P 62", 6),
    sg(172, "P 64", "", "P 64", 6),
    sg(173, "P 63", "", "P 6c", 6),
    sg(174, "P -6", "", "P -6", 6),
    sg(175, "P 6/m", "", "-P 6", 12),
    sg(176, "P 63/m", "", "-P 6c", 12),
    sg(177, "P 6 2 2", "", "P 6 2", 12),
    sg(178, "P 61 2 2", "", "P 61 2 (0 0 5)", 12),
    sg(179, "P 65 2 2", "", "P 65 2 (0 0 1)", 12),
    sg(180, "P 62 2 2", "", "P 62 2 (0 0 4)", 12),
    sg(181, "P 64 2 2", "", "P 64 2 (0 0 2)", 12),
    sg(182, "P 63 2 2", "", "P 6c 2c", 12),
    sg(183, "P 6 m m", "", "P 6 -2", 12),
    sg(184, "P 6 c c", "", "P 6 -2c", 12),
    sg(185, "P 63 c m", "", "P 6c -2", 12),
    sg(186, "P 63 m c", "", "P 6c -2c", 12),
    sg(187, "P -6 m 2", "", "P -6 2", 12),
    sg(188, "P -6 c 2", "", "P -6c 2", 12),
    sg(189, "P -6 2 m", "", "P -6 -2", 12),
    sg(190, "P -6 2 c", "", "P -6c -2c", 12),
    sg(191, "P 6/m m m", "", "-P 6 2", 24),
    sg(192, "P 6/m c c", "", "-P 6 2c", 24),
    sg(193, "P 63/m c m", "", "-P 6c 2", 24),
    sg(194, "P 63/m m c", "", "-P 6c 2c", 24),
    // --- Cubic (195–230) ---
    sg(195, "P 2 3", "", "P 2 2 3", 12),
    sg(196, "F 2 3", "", "F 2 2 3", 48),
    sg(197, "I 2 3", "", "I 2 2 3", 24),
    sg(198, "P 21 3", "", "P 2ac 2ab 3", 12),
    sg(199, "I 21 3", "", "I 2b 2c 3", 24),
    sg(200, "P m -3", "P m 3", "-P 2 2 3", 24),
    sg(201, "P n -3 :2", "P n -3", "-P 2ab 2bc 3", 24),
    sg(201, "P n -3 :1", "P n 3", "P 2 2 3 -1n", 24),
    sg(202, "F m -3", "F m 3", "-F 2 2 3", 96),
    sg(203, "F d -3 :2", "F d -3", "-F 2uv 2vw 3", 96),
    sg(203, "F d -3 :1", "F d 3", "F 2 2 3 -1d", 96),
    sg(204, "I m -3", "I m 3", "-I 2 2 3", 48),
    sg(205, "P a -3", "P a 3", "-P 2ac 2ab 3", 24),
    sg(206, "I a -3", "I a 3", "-I 2b 2c 3", 48),
    sg(207, "P 4 3 2", "", "P 4 2 3", 24),
    sg(208, "P 42 3 2", "", "P 4n 2 3", 24),
    sg(209, "F 4 3 2", "", "F 4 2 3", 96),
    sg(210, "F 41 3 2", "", "F 4d 2 3", 96),
    sg(211, "I 4 3 2", "", "I 4 2 3", 48),
    sg(212, "P 43 3 2", "", "P 4acd 2ab 3", 24),
    sg(213, "P 41 3 2", "", "P 4bd 2ab 3", 24),
    sg(214, "I 41 3 2", "", "I 4bd 2c 3", 48),
    sg(215, "P -4 3 m", "", "P -4 2 3", 24),
    sg(216, "F -4 3 m", "", "F -4 2 3", 96),
    sg(217, "I -4 3 m", "", "I -4 2 3", 48),
    sg(218, "P -4 3 n", "", "P -4n 2 3", 24),
    sg(219, "F -4 3 c", "", "F -4c 2 3", 96),
    sg(220, "I -4 3 d", "", "I -4bd 2c 3", 48),
    sg(221, "P m -3 m", "P m 3 m", "-P 4 2 3", 48),
    sg(222, "P n -3 n :2", "P n -3 n", "-P 4a 2bc 3", 48),
    sg(222, "P n -3 n :1", "P n 3 n", "P 4 2 3 -1n", 48),
    sg(223, "P m -3 n", "P m 3 n", "-P 4n 2 3", 48),
    sg(224, "P n -3 m :2", "P n -3 m", "-P 4n 2 3 (6 6 6)", 48),
    sg(224, "P n -3 m :1", "P n 3 m", "P 4n 2 3 -1n", 48),
    sg(225, "F m -3 m", "F m 3 m", "-F 4 2 3", 192),
    sg(226, "F m -3 c", "F m 3 c", "-F 4c 2 3", 192),
    sg(227, "F d -3 m :2", "F d -3 m", "-F 4vw 2vw 3", 192),
    sg(227, "F d -3 m :1", "F d 3 m", "F 4d 2 3 -1d", 192),
    sg(228, "F d -3 c :2", "F d -3 c", "-F 4ud 2vw 3", 192),
    sg(228, "F d -3 c :1", "F d 3 c", "F 4d 2 3 -1cd", 192),
    sg(229, "I m -3 m", "I m 3 m", "-I 4 2 3", 96),
    sg(230, "I a -3 d", "I a 3 d", "-I 4bd 2c 3", 96),
];

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use super::*;

    /// The exact 65 chiral (Sohncke) space-group IT numbers from International Tables Vol. A.
    const SOHNCKE_NUMBERS: &[u16] = &[
        1, 3, 4, 5, 16, 17, 18, 19, 20, 21, 22, 23, 24, 75, 76, 77, 78, 79, 80, 89, 90, 91, 92, 93,
        94, 95, 96, 97, 98, 143, 144, 145, 146, 149, 150, 151, 152, 153, 154, 155, 168, 169, 170,
        171, 172, 173, 177, 178, 179, 180, 181, 182, 195, 196, 197, 198, 199, 207, 208, 209, 210,
        211, 212, 213, 214,
    ];

    #[test]
    fn all_230_space_groups_satisfy_group_axioms_and_it_invariants() {
        let mut seen_numbers = HashSet::new();
        let mut sohncke_found = Vec::new();
        let mut centro_count = 0usize;

        for entry in SPACE_GROUP_TABLE {
            let ops = parse_hall_symbol(entry.hall_symbol)
                .unwrap_or_else(|e| panic!("IT #{} ({}) failed: {e}", entry.it_number, entry.hm_symbol));

            // 1. Exact group order from International Tables Vol. A.
            assert_eq!(
                ops.len(),
                entry.order as usize,
                "IT #{} ({}, Hall {:?}): expected order {}, got {}",
                entry.it_number,
                entry.hm_symbol,
                entry.hall_symbol,
                entry.order,
                ops.len()
            );

            // 2. Identity at index 0, all det == ±1, no duplicates.
            assert_eq!(ops[0], SymOp::IDENTITY, "IT #{} missing identity at 0", entry.it_number);
            let set: HashSet<SymOp> = ops.iter().copied().collect();
            assert_eq!(set.len(), ops.len(), "IT #{} has duplicate ops", entry.it_number);

            // 3. Exact group axioms: closure & inverse membership.
            for &a in &ops {
                assert_eq!(a.det().abs(), 1, "IT #{} det != ±1", entry.it_number);
                assert!(set.contains(&a.inverse()), "IT #{} missing inverse", entry.it_number);
                for &b in &ops {
                    assert!(
                        set.contains(&a.compose(&b)),
                        "IT #{} ({}) not closed under compose",
                        entry.it_number,
                        entry.hm_symbol
                    );
                }
            }

            // 4. Lookup round-trips for HM, alias, and Hall.
            assert!(SpaceGroup::from_hm(entry.hm_symbol).is_some(), "{}", entry.hm_symbol);
            if !entry.alias.is_empty() {
                assert!(SpaceGroup::from_hm(entry.alias).is_some(), "{}", entry.alias);
            }
            assert!(SpaceGroup::from_hall(entry.hall_symbol).is_ok(), "{}", entry.hall_symbol);

            if seen_numbers.insert(entry.it_number) {
                if ops.iter().all(SymOp::is_proper) {
                    sohncke_found.push(entry.it_number);
                }
                if ops.iter().any(|op| op.rot == SymOp::INVERSION.rot) {
                    centro_count += 1;
                }
            }
        }

        // Every single IT number 1..=230 must be present.
        assert_eq!(seen_numbers.len(), 230);
        for n in 1..=230u16 {
            assert!(seen_numbers.contains(&n), "missing IT space group #{n}");
            assert!(SpaceGroup::from_number(n).is_some(), "from_number({n}) failed");
        }

        // Exact crystallographic counts: 65 Sohncke (chiral) groups and 92 centrosymmetric groups.
        sohncke_found.sort_unstable();
        assert_eq!(sohncke_found, SOHNCKE_NUMBERS);
        assert_eq!(centro_count, 92);
    }

    #[test]
    fn canonical_operator_indices_match_pdb_examples() {
        // 3ERZ (`P 4 21 2`, IT #90): verify exact operator numbering against 3ERZ.cif.
        let p4212 = SpaceGroup::from_hm("P 4 21 2").unwrap();
        let ops = p4212.operations().unwrap();
        assert_eq!(ops.len(), 8);
        assert_eq!(ops[0].to_triplet(), "x, y, z");
        assert_eq!(ops[1].to_triplet(), "-x, -y, z");
        assert_eq!(ops[2].to_triplet(), "-y+1/2, x+1/2, z");
        assert_eq!(ops[3].to_triplet(), "y+1/2, -x+1/2, z");
        assert_eq!(ops[4].to_triplet(), "-x+1/2, y+1/2, -z");
        assert_eq!(ops[5].to_triplet(), "x+1/2, -y+1/2, -z");
        assert_eq!(ops[6].to_triplet(), "y, x, -z");
        assert_eq!(ops[7].to_triplet(), "-y, -x, -z");

        // 7XE6 (`P 32 2 1`, IT #154): verify op #3 and op #5.
        let p3221 = SpaceGroup::from_hm("P 32 2 1").unwrap();
        let ops = p3221.operations().unwrap();
        assert_eq!(ops.len(), 6);
        assert_eq!(ops[2].to_triplet(), "-x+y, -x, z+1/3");
        assert_eq!(ops[4].to_triplet(), "x-y, -y, -z+1/3");

        // 1TRZ (`H 3`, IT #146): 9 operations, first 3 are primitive 3-fold around z.
        let h3 = SpaceGroup::from_hm("H 3").unwrap();
        assert_eq!(h3.it_number, Some(146));
        assert_eq!(h3.crystal_system(), Some(CrystalSystem::Trigonal));
        assert!(h3.is_sohncke().unwrap());
        assert!(!h3.is_centrosymmetric().unwrap());
        let ops = h3.operations().unwrap();
        assert_eq!(ops.len(), 9);
        assert_eq!(ops[0].to_triplet(), "x, y, z");
        assert_eq!(ops[1].to_triplet(), "-y, x-y, z");
        assert_eq!(ops[2].to_triplet(), "-x+y, -x, z");
    }

    #[test]
    fn flexible_hm_and_arbitrary_hall_parsing() {
        assert_eq!(SpaceGroup::from_hm("P212121").unwrap().it_number, Some(19));
        assert_eq!(SpaceGroup::from_hm("P 21").unwrap().it_number, Some(4));
        assert_eq!(SpaceGroup::from_hm("P 1 21 1").unwrap().it_number, Some(4));
        assert_eq!(SpaceGroup::from_hm("C 2").unwrap().it_number, Some(5));
        assert_eq!(SpaceGroup::from_hm("R 3").unwrap().hall_symbol.as_deref(), Some("R 3"));
        assert_eq!(SpaceGroup::from_hm("R 3 :R").unwrap().hall_symbol.as_deref(), Some("P 3*"));

        // Arbitrary Hall symbol not listed verbatim in table still parses cleanly.
        let custom = SpaceGroup::from_hall("P 2ac 2ab (1 2 3)").unwrap();
        assert_eq!(custom.operations().unwrap().len(), 4);
    }
}
