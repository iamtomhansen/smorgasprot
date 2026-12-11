//! Exact rational crystallographic symmetry operations ([`SymOp`]) and PDB/mmCIF symmetry partner
//! codes ([`SymmetryCode`]).
//!
//! ## Summary
//! Represents every crystallographic symmetry operator in fractional coordinates as an integer
//! 3 × 3 rotation matrix `rot: [[i8; 3]; 3]` (`det = ±1`) paired with an exact rational
//! translation vector in twelfths (`trans_twelfths: [i8; 3]`, where each component represents
//! `t / 12`). Supports exact composition, inversion, origin shifts, triplet parsing/formatting
//! (`"-y, x-y, z+1/3"`), and Cartesian `DMat4` conversion via [`UnitCell`].
//!
//! ## Considerations
//! - **Twelfths basis**: The least common multiple of crystallographic screw/glide/centering
//!   denominators (2, 3, 4, 6) is 12, so every standard and non-standard space-group operation
//!   composes and inverts with zero floating-point drift.
//! - **Unit-cell modulo vs. lattice shifts**: Space-group operators are normalized modulo 1 unit
//!   cell (`trans_twelfths[i] ∈ 0..12`). Explicit lattice shifts from [`SymmetryCode`] (e.g.
//!   `3_655` → shift `[+1, 0, 0]`) are applied via `*_shifted` helpers so `i8` storage never
//!   overflows even across distant unit cells.
//!
//! ## References
//! - Hahn, T. (Ed.) (2005). International Tables for Crystallography, Volume A: Space-Group
//!   Symmetry. https://doi.org/10.1107/97809553602060000100

use std::fmt;

use glam::{DMat4, DVec3, DVec4};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::crystal::UnitCell;
use crate::error::{Result, StructureError};

/// Denominator for exact crystallographic fractional translations (`lcm(2, 3, 4, 6) = 12`).
pub const TRANS_DENOM: i32 = 12;

/// Exact rational crystallographic symmetry operation in fractional coordinates:
/// `x' = rot * x + trans_twelfths / 12`.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct SymOp {
    /// Integer 3 × 3 rotation matrix (row-major).
    pub rot: [[i8; 3]; 3],
    /// Fractional translation vector in units of `1/12` (normalized to `0..12` for space-group
    /// operations).
    pub trans_twelfths: [i8; 3],
}

impl SymOp {
    /// The identity symmetry operation `(x, y, z)`.
    pub const IDENTITY: Self = Self {
        rot: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        trans_twelfths: [0, 0, 0],
    };

    /// Crystallographic inversion through the origin `(-x, -y, -z)`.
    pub const INVERSION: Self = Self {
        rot: [[-1, 0, 0], [0, -1, 0], [0, 0, -1]],
        trans_twelfths: [0, 0, 0],
    };

    /// Creates a [`SymOp`] normalized modulo 1 unit cell (`trans_twelfths[i] ∈ 0..12`).
    #[inline]
    pub const fn new(rot: [[i8; 3]; 3], trans_twelfths: [i8; 3]) -> Self {
        Self {
            rot,
            trans_twelfths: [
                wrap12(trans_twelfths[0] as i32),
                wrap12(trans_twelfths[1] as i32),
                wrap12(trans_twelfths[2] as i32),
            ],
        }
    }

    /// Creates a pure fractional translation (in twelfths, wrapped into `0..12`).
    #[inline]
    pub const fn from_translation(trans_twelfths: [i8; 3]) -> Self {
        Self::new(Self::IDENTITY.rot, trans_twelfths)
    }

    /// Returns a copy with `trans_twelfths` wrapped into `0..12`.
    #[inline]
    pub const fn wrap_unit_cell(&self) -> Self {
        Self::new(self.rot, self.trans_twelfths)
    }

    /// Exact determinant of the integer rotation matrix (`+1` proper, `-1` improper).
    #[inline]
    pub const fn det(&self) -> i8 {
        let r = &self.rot;
        let d = (r[0][0] as i32)
            * ((r[1][1] as i32) * (r[2][2] as i32) - (r[1][2] as i32) * (r[2][1] as i32))
            - (r[0][1] as i32)
                * ((r[1][0] as i32) * (r[2][2] as i32) - (r[1][2] as i32) * (r[2][0] as i32))
            + (r[0][2] as i32)
                * ((r[1][0] as i32) * (r[2][1] as i32) - (r[1][1] as i32) * (r[2][0] as i32));
        d as i8
    }

    /// True if this operation preserves handedness (`det == +1`: rotation or screw axis).
    #[inline]
    pub const fn is_proper(&self) -> bool {
        self.det() == 1
    }

    /// True if this operation is the exact identity `(x, y, z)`.
    #[inline]
    pub const fn is_identity(&self) -> bool {
        self.rot[0][0] == 1
            && self.rot[0][1] == 0
            && self.rot[0][2] == 0
            && self.rot[1][0] == 0
            && self.rot[1][1] == 1
            && self.rot[1][2] == 0
            && self.rot[2][0] == 0
            && self.rot[2][1] == 0
            && self.rot[2][2] == 1
            && self.trans_twelfths[0] == 0
            && self.trans_twelfths[1] == 0
            && self.trans_twelfths[2] == 0
    }

    /// Negates the rotation matrix (`R → -R`), keeping translation unchanged (used by Hall
    /// rotoinversion generators such as `-2`, `-3`, `-4`, `-6`, `-1`).
    #[inline]
    pub const fn negate_rotation(&self) -> Self {
        let r = &self.rot;
        Self {
            rot: [
                [-r[0][0], -r[0][1], -r[0][2]],
                [-r[1][0], -r[1][1], -r[1][2]],
                [-r[2][0], -r[2][1], -r[2][2]],
            ],
            trans_twelfths: self.trans_twelfths,
        }
    }

    /// Exact composition `self ∘ rhs` (`x ↦ self(rhs(x))`), with translation wrapped modulo 1
    /// unit cell (`0..12`).
    pub const fn compose(&self, rhs: &Self) -> Self {
        let mut rot = [[0i8; 3]; 3];
        let mut trans = [0i8; 3];
        let mut i = 0;
        while i < 3 {
            let mut j = 0;
            while j < 3 {
                let sum = (self.rot[i][0] as i32) * (rhs.rot[0][j] as i32)
                    + (self.rot[i][1] as i32) * (rhs.rot[1][j] as i32)
                    + (self.rot[i][2] as i32) * (rhs.rot[2][j] as i32);
                rot[i][j] = sum as i8;
                j += 1;
            }
            let t = (self.rot[i][0] as i32) * (rhs.trans_twelfths[0] as i32)
                + (self.rot[i][1] as i32) * (rhs.trans_twelfths[1] as i32)
                + (self.rot[i][2] as i32) * (rhs.trans_twelfths[2] as i32)
                + (self.trans_twelfths[i] as i32);
            trans[i] = wrap12(t);
            i += 1;
        }
        Self { rot, trans_twelfths: trans }
    }

    /// Exact inverse `self⁻¹` modulo 1 unit cell, computed via integer adjugate (valid for any
    /// crystallographic matrix with `det = ±1`).
    pub const fn inverse(&self) -> Self {
        let r = &self.rot;
        let d = self.det() as i32;
        // Adjugate (transpose of cofactor matrix) divided by det (±1).
        let inv_rot = [
            [
                (((r[1][1] as i32) * (r[2][2] as i32) - (r[1][2] as i32) * (r[2][1] as i32)) * d)
                    as i8,
                (((r[0][2] as i32) * (r[2][1] as i32) - (r[0][1] as i32) * (r[2][2] as i32)) * d)
                    as i8,
                (((r[0][1] as i32) * (r[1][2] as i32) - (r[0][2] as i32) * (r[1][1] as i32)) * d)
                    as i8,
            ],
            [
                (((r[1][2] as i32) * (r[2][0] as i32) - (r[1][0] as i32) * (r[2][2] as i32)) * d)
                    as i8,
                (((r[0][0] as i32) * (r[2][2] as i32) - (r[0][2] as i32) * (r[2][0] as i32)) * d)
                    as i8,
                (((r[0][2] as i32) * (r[1][0] as i32) - (r[0][0] as i32) * (r[1][2] as i32)) * d)
                    as i8,
            ],
            [
                (((r[1][0] as i32) * (r[2][1] as i32) - (r[1][1] as i32) * (r[2][0] as i32)) * d)
                    as i8,
                (((r[0][1] as i32) * (r[2][0] as i32) - (r[0][0] as i32) * (r[2][1] as i32)) * d)
                    as i8,
                (((r[0][0] as i32) * (r[1][1] as i32) - (r[0][1] as i32) * (r[1][0] as i32)) * d)
                    as i8,
            ],
        ];
        let mut inv_t = [0i8; 3];
        let mut i = 0;
        while i < 3 {
            let t = -((inv_rot[i][0] as i32) * (self.trans_twelfths[0] as i32)
                + (inv_rot[i][1] as i32) * (self.trans_twelfths[1] as i32)
                + (inv_rot[i][2] as i32) * (self.trans_twelfths[2] as i32));
            inv_t[i] = wrap12(t);
            i += 1;
        }
        Self { rot: inv_rot, trans_twelfths: inv_t }
    }

    /// Applies a Hall origin shift `v = v_twelfths / 12` (`x_new = x_old + v`):
    /// `t' = (t + (I - R) * v) mod 12`.
    pub const fn shift_origin(&self, v_twelfths: [i8; 3]) -> Self {
        let mut t = [0i8; 3];
        let mut i = 0;
        while i < 3 {
            let rv = (self.rot[i][0] as i32) * (v_twelfths[0] as i32)
                + (self.rot[i][1] as i32) * (v_twelfths[1] as i32)
                + (self.rot[i][2] as i32) * (v_twelfths[2] as i32);
            t[i] = wrap12((self.trans_twelfths[i] as i32) + (v_twelfths[i] as i32) - rv);
            i += 1;
        }
        Self { rot: self.rot, trans_twelfths: t }
    }

    /// Smallest positive integer `k` such that `self^k == IDENTITY` (modulo unit cell), capped at
    /// 12.
    pub fn order(&self) -> u8 {
        let mut acc = *self;
        for k in 1..=12u8 {
            if acc.is_identity() {
                return k;
            }
            acc = acc.compose(self);
        }
        12
    }

    /// Applies this symmetry operation to fractional coordinates `frac`.
    #[inline]
    pub fn apply_frac(&self, frac: DVec3) -> DVec3 {
        self.apply_frac_shifted(frac, [0, 0, 0])
    }

    /// Applies this symmetry operation plus an integer unit-cell lattice shift `(Δa, Δb, Δc)` to
    /// fractional coordinates `frac`.
    #[inline]
    pub fn apply_frac_shifted(&self, frac: DVec3, cell_shift: [i8; 3]) -> DVec3 {
        let r = &self.rot;
        let t = &self.trans_twelfths;
        let x = r[0][0] as f64 * frac.x
            + r[0][1] as f64 * frac.y
            + r[0][2] as f64 * frac.z
            + t[0] as f64 / 12.0
            + cell_shift[0] as f64;
        let y = r[1][0] as f64 * frac.x
            + r[1][1] as f64 * frac.y
            + r[1][2] as f64 * frac.z
            + t[1] as f64 / 12.0
            + cell_shift[1] as f64;
        let z = r[2][0] as f64 * frac.x
            + r[2][1] as f64 * frac.y
            + r[2][2] as f64 * frac.z
            + t[2] as f64 / 12.0
            + cell_shift[2] as f64;
        DVec3::new(x, y, z)
    }

    /// Converts this operation into a 4 × 4 Cartesian rigid-body matrix using `unit_cell`:
    /// `M_cart = F2C * M_frac * C2F`.
    #[inline]
    pub fn to_dmat4(&self, unit_cell: &UnitCell) -> DMat4 {
        self.to_dmat4_shifted(unit_cell, [0, 0, 0])
    }

    /// Converts this operation plus an integer lattice shift into a 4 × 4 Cartesian matrix.
    pub fn to_dmat4_shifted(&self, unit_cell: &UnitCell, cell_shift: [i8; 3]) -> DMat4 {
        let f2c = DMat4::from_mat3(unit_cell.frac_to_cart_matrix());
        let c2f = DMat4::from_mat3(unit_cell.cart_to_frac_matrix());
        let r = &self.rot;
        let t = [
            self.trans_twelfths[0] as f64 / 12.0 + cell_shift[0] as f64,
            self.trans_twelfths[1] as f64 / 12.0 + cell_shift[1] as f64,
            self.trans_twelfths[2] as f64 / 12.0 + cell_shift[2] as f64,
        ];
        // DMat4::from_cols takes column vectors.
        let m_frac = DMat4::from_cols(
            DVec4::new(r[0][0] as f64, r[1][0] as f64, r[2][0] as f64, 0.0),
            DVec4::new(r[0][1] as f64, r[1][1] as f64, r[2][1] as f64, 0.0),
            DVec4::new(r[0][2] as f64, r[1][2] as f64, r[2][2] as f64, 0.0),
            DVec4::new(t[0], t[1], t[2], 1.0),
        );
        f2c * m_frac * c2f
    }

    /// Applies this operation directly to Cartesian coordinates `cart` (Å) using `unit_cell`.
    #[inline]
    pub fn apply_cart(&self, unit_cell: &UnitCell, cart: DVec3) -> DVec3 {
        self.apply_cart_shifted(unit_cell, cart, [0, 0, 0])
    }

    /// Applies this operation plus `cell_shift` to Cartesian coordinates `cart` (Å).
    #[inline]
    pub fn apply_cart_shifted(
        &self,
        unit_cell: &UnitCell,
        cart: DVec3,
        cell_shift: [i8; 3],
    ) -> DVec3 {
        let frac = unit_cell.cart_to_frac_matrix() * cart;
        let shifted = self.apply_frac_shifted(frac, cell_shift);
        unit_cell.frac_to_cart_matrix() * shifted
    }

    /// Parses a crystallographic triplet string (e.g. `"-y, x-y, z+1/3"`, `"1/2-x, -y, 1/2+z"`,
    /// `"x,y,z"`), normalizing translations modulo 1 unit cell (`0..12`).
    pub fn parse_triplet(triplet: &str) -> Result<Self> {
        let parts: Vec<&str> = triplet.split(',').collect();
        if parts.len() != 3 {
            return Err(StructureError::InvalidValue {
                name: "symop".to_owned(),
                category: "symmetry".to_owned(),
                field: "triplet".to_owned(),
                value: triplet.to_owned(),
                span: None,
            });
        }
        let mut rot = [[0i8; 3]; 3];
        let mut trans = [0i8; 3];
        for (axis, part) in parts.iter().enumerate() {
            let (row, t) = parse_triplet_axis(part, triplet)?;
            rot[axis] = row;
            trans[axis] = wrap12(t);
        }
        let op = Self { rot, trans_twelfths: trans };
        if op.det().abs() != 1 {
            return Err(StructureError::InvalidValue {
                name: "symop".to_owned(),
                category: "symmetry".to_owned(),
                field: "triplet".to_owned(),
                value: triplet.to_owned(),
                span: None,
            });
        }
        Ok(op)
    }

    /// Formats this operation as a canonical crystallographic triplet string (e.g.
    /// `"-y, x-y, z+1/3"`).
    pub fn to_triplet(&self) -> String {
        let mut out = String::new();
        for axis in 0..3 {
            if axis > 0 {
                out.push_str(", ");
            }
            format_triplet_axis(&mut out, self.rot[axis], self.trans_twelfths[axis]);
        }
        out
    }
}

impl fmt::Display for SymOp {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_triplet())
    }
}

/// Wraps an integer number of twelfths into `0..12`.
#[inline]
pub(crate) const fn wrap12(v: i32) -> i8 {
    let r = v % TRANS_DENOM;
    (if r < 0 { r + TRANS_DENOM } else { r }) as i8
}

/// Parses one axis expression of a triplet (e.g. `"1/2-x+y"`, `"-z+2/3"`, `"0.5+y"`).
fn parse_triplet_axis(expr: &str, full: &str) -> Result<([i8; 3], i32)> {
    let compact: String = expr.chars().filter(|c| !c.is_ascii_whitespace()).collect();
    if compact.is_empty() {
        return Err(invalid_triplet(full));
    }

    let bytes = compact.as_bytes();
    let mut i = 0;
    let mut row = [0i8; 3];
    let mut trans_twelfths = 0i32;

    while i < bytes.len() {
        // 1. Optional leading sign.
        let sign = match bytes[i] {
            b'+' => {
                i += 1;
                1i32
            }
            b'-' => {
                i += 1;
                -1i32
            }
            _ => 1i32,
        };
        if i >= bytes.len() {
            return Err(invalid_triplet(full));
        }

        // 2. Variable term (`x`, `y`, `z`) or numeric translation term (`1/2`, `0.5`, `1`).
        match bytes[i].to_ascii_lowercase() {
            b'x' => {
                row[0] += sign as i8;
                i += 1;
            }
            b'y' => {
                row[1] += sign as i8;
                i += 1;
            }
            b'z' => {
                row[2] += sign as i8;
                i += 1;
            }
            b'0'..=b'9' | b'.' => {
                let start = i;
                while i < bytes.len() && !matches!(bytes[i], b'+' | b'-') {
                    i += 1;
                }
                let token = &compact[start..i];
                trans_twelfths += sign * parse_twelfths(token, full)?;
            }
            _ => return Err(invalid_triplet(full)),
        }
    }

    Ok((row, trans_twelfths))
}

/// Parses a rational or decimal translation token (e.g. `"1/3"`, `"2/3"`, `"1/2"`, `"0.25"`,
/// `"1"`) into an exact integer multiple of `1/12`.
fn parse_twelfths(token: &str, full: &str) -> Result<i32> {
    if let Some((num_s, den_s)) = token.split_once('/') {
        let num: i32 = num_s.parse().map_err(|_| invalid_triplet(full))?;
        let den: i32 = den_s.parse().map_err(|_| invalid_triplet(full))?;
        if den <= 0 || TRANS_DENOM % den != 0 {
            return Err(invalid_triplet(full));
        }
        return Ok(num * (TRANS_DENOM / den));
    }
    if let Ok(int_val) = token.parse::<i32>() {
        return Ok(int_val * TRANS_DENOM);
    }
    let f: f64 = token.parse().map_err(|_| invalid_triplet(full))?;
    let scaled = f * TRANS_DENOM as f64;
    let rounded = scaled.round();
    if (scaled - rounded).abs() <= 0.02 {
        Ok(rounded as i32)
    } else {
        Err(invalid_triplet(full))
    }
}

/// Formats one axis row + translation into canonical triplet form (e.g. `"-y"`, `"x-y+1/3"`).
fn format_triplet_axis(out: &mut String, row: [i8; 3], trans_twelfths: i8) {
    const VARS: [char; 3] = ['x', 'y', 'z'];
    let mut has_term = false;
    for (coef, var) in row.into_iter().zip(VARS) {
        if coef == 0 {
            continue;
        }
        if coef > 0 {
            if has_term {
                out.push('+');
            }
            if coef != 1 {
                out.push_str(&coef.to_string());
            }
        } else {
            out.push('-');
            if coef != -1 {
                out.push_str(&(-coef).to_string());
            }
        }
        out.push(var);
        has_term = true;
    }

    let t = wrap12(trans_twelfths as i32) as i32;
    if t != 0 || !has_term {
        if t == 0 {
            out.push('0');
        } else {
            if has_term {
                out.push('+');
            }
            let g = gcd(t, TRANS_DENOM);
            let num = t / g;
            let den = TRANS_DENOM / g;
            if den == 1 {
                out.push_str(&num.to_string());
            } else {
                out.push_str(&format!("{num}/{den}"));
            }
        }
    }
}

/// Greatest common divisor for small positive integers.
const fn gcd(mut a: i32, mut b: i32) -> i32 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn invalid_triplet(value: &str) -> StructureError {
    StructureError::InvalidValue {
        name: "symop".to_owned(),
        category: "symmetry".to_owned(),
        field: "triplet".to_owned(),
        value: value.to_owned(),
        span: None,
    }
}

/// PDB/mmCIF crystallographic symmetry partner code (`n_ijk`, e.g. `1_555` = identity).
///
/// `op_index` is 1-based into the space group's symmetry-operator list; `cell_shift` is
/// `[i - 5, j - 5, k - 5]` in unit-cell translations.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct SymmetryCode {
    /// 1-based symmetry operator index (`1` = identity).
    pub op_index: u16,
    /// Unit-cell lattice shift `(Δa, Δb, Δc)` relative to `555`.
    pub cell_shift: [i8; 3],
}

impl SymmetryCode {
    /// Identity symmetry code (`1_555`: operator 1, zero lattice shift).
    pub const IDENTITY: Self = Self { op_index: 1, cell_shift: [0, 0, 0] };

    /// Returns true if this code is the ASU identity (`1_555`).
    #[inline]
    pub const fn is_identity(self) -> bool {
        self.op_index == 1
            && self.cell_shift[0] == 0
            && self.cell_shift[1] == 0
            && self.cell_shift[2] == 0
    }

    /// Parses a PDB/mmCIF symmetry partner string (`"1_555"`, `"3_655"`, `"12_456"`, or compact
    /// PDB `"1555"`, `"2655"`). Returns `None` if malformed.
    pub fn parse(s: &str) -> Option<Self> {
        let s = s.trim();
        let (op_str, shift_str) = if let Some((op, shift)) = s.split_once('_') {
            (op, shift)
        } else if s.len() >= 4 {
            (&s[..s.len() - 3], &s[s.len() - 3..])
        } else {
            return None;
        };

        if shift_str.len() != 3 {
            return None;
        }
        let op_index: u16 = op_str.parse().ok()?;
        if op_index == 0 {
            return None;
        }
        let bytes = shift_str.as_bytes();
        let digit = |b: u8| b.is_ascii_digit().then(|| (b - b'0') as i8 - 5);
        let cell_shift = [digit(bytes[0])?, digit(bytes[1])?, digit(bytes[2])?];
        Some(Self { op_index, cell_shift })
    }
}

impl Default for SymmetryCode {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl fmt::Display for SymmetryCode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}_{}{}{}",
            self.op_index,
            self.cell_shift[0] + 5,
            self.cell_shift[1] + 5,
            self.cell_shift[2] + 5,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_and_round_trips_triplets() {
        for (input, canonical, expected_order) in [
            ("x, y, z", "x, y, z", 1),
            ("-y, x-y, z+2/3", "-y, x-y, z+2/3", 3),
            ("1/2-x, -y, 1/2+z", "-x+1/2, -y, z+1/2", 2),
            ("-x+y, -x, z+1/3", "-x+y, -x, z+1/3", 3),
            ("x-y, x, z+1/6", "x-y, x, z+1/6", 6),
            ("-y+0.5, x+0.5, z", "-y+1/2, x+1/2, z", 4),
            ("-x, -y, -z", "-x, -y, -z", 2),
        ] {
            let op = SymOp::parse_triplet(input).expect(input);
            assert_eq!(op.to_triplet(), canonical);
            assert_eq!(op.order(), expected_order);
            assert_eq!(SymOp::parse_triplet(&op.to_triplet()).unwrap(), op);
            assert_eq!(op.compose(&op.inverse()), SymOp::IDENTITY);
            assert_eq!(op.inverse().compose(&op), SymOp::IDENTITY);
        }
    }

    #[test]
    fn parses_and_formats_symmetry_codes() {
        assert_eq!(SymmetryCode::parse("1_555"), Some(SymmetryCode::IDENTITY));
        assert_eq!(SymmetryCode::IDENTITY.to_string(), "1_555");
        let code = SymmetryCode::parse("12_456").unwrap();
        assert_eq!(code.op_index, 12);
        assert_eq!(code.cell_shift, [-1, 0, 1]);
        assert_eq!(code.to_string(), "12_456");
        assert_eq!(SymmetryCode::parse("2655").unwrap().to_string(), "2_655");
        assert_eq!(SymmetryCode::parse("0_555"), None);
    }

    #[test]
    fn to_dmat4_matches_apply_cart() {
        let uc = UnitCell::new(59.999, 59.999, 97.101, 90.0, 90.0, 120.0);
        let op = SymOp::parse_triplet("-x+y, -x, z+1/3").unwrap();
        let p = DVec3::new(41.31953, -12.66835, -4.7545);
        let via_apply = op.apply_cart_shifted(&uc, p, [1, 0, 0]);
        let via_mat = op.to_dmat4_shifted(&uc, [1, 0, 0]).transform_point3(p);
        assert!((via_apply - via_mat).length() < 1e-10);
    }
}
