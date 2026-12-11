//! Canonical IUPAC chemical element representation.
//!
//! ## Summary
//! Provides a compact, 1-byte (`#[repr(u8)]`) [`Element`] enum covering all 118 IUPAC elements
//! (`H = 1` through `Og = 118`) plus [`Element::Unknown`] (`0`) for placeholder records such as
//! `X` in `UNL`/`ASX`. Lookups by symbol ([`Element::from_symbol`]) and atomic number
//! ([`Element::from_atomic_number`]) are zero-allocation and O(1)/table-driven.
//!
//! ## Considerations
//! - **Opinion-free physical identity only**: Atomic number, official IUPAC symbol, and English
//!   element name are objective facts and live here. Model-dependent properties—van der Waals
//!   radii (Alvarez 2013 vs. Bondi 1964 vs. Tsai 1999), covalent radii, electronegativity scales,
//!   and atom typing—are deliberately excluded and belong in downstream chemistry crates.
//! - **Isotopes**: Deuterium (`"D"`) and tritium (`"T"`) currently map to [`Element::H`] in
//!   [`Element::from_symbol`]. If neutron-diffraction or mass-spectrometry use cases later need
//!   explicit isotope tracking, mass number should live as an optional field or side-table rather
//!   than duplicating element variants.
//!
//! ## References
//! - IUPAC Periodic Table of the Elements (2022): https://iupac.org/what-we-do/periodic-table-of-elements/
//!
//! ## TODO
//! - Add standard IUPAC atomic weights if needed by downstream mass/center-of-mass utilities.
//! - Evaluate optional isotope / mass-number tracking for neutron diffraction (`D`).

use std::fmt;
use std::str::FromStr;

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

/// Macro generating the `#[repr(u8)]` [`Element`] enum and its `symbol`, `name`,
/// `from_atomic_number`, and `from_symbol` lookup tables from a single source of truth.
macro_rules! define_elements {
    ( $( $z:literal => $variant:ident ($sym:literal, $name:literal) ),+ $(,)? ) => {
        /// Chemical element from the IUPAC periodic table (`#[repr(u8)]`, 1 byte per atom).
        ///
        /// The discriminant equals the atomic number Z (`1..=118`), with [`Element::Unknown`]
        /// represented as `0`.
        #[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
        #[repr(u8)]
        #[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
        pub enum Element {
            /// Placeholder or unrecognized element (e.g. `X` in `UNL`, `ASX`, `GLX`).
            #[default]
            Unknown = 0,
            $(
                #[doc = concat!($name, " (", $sym, "), Z = ", stringify!($z), ".")]
                $variant = $z,
            )+
        }

        impl Element {
            /// All 118 IUPAC elements ordered by atomic number (`index = Z - 1`).
            pub const ALL: [Self; 118] = [ $( Self::$variant ),+ ];

            /// Returns the atomic number Z (`1..=118`), or `0` for [`Element::Unknown`].
            #[inline]
            pub const fn atomic_number(self) -> u8 {
                self as u8
            }

            /// Returns true if this is a recognized IUPAC element (not [`Element::Unknown`]).
            #[inline]
            pub const fn is_known(self) -> bool {
                !matches!(self, Self::Unknown)
            }

            /// Returns true if this element is a metallic element on the IUPAC periodic table
            /// (alkali, alkaline earth, transition, lanthanide, actinide, and post-transition
            /// metals; metalloids B, Si, Ge, As, Sb, Te are excluded, and Po follows
            /// `POLONIUM_IS_METAL`).
            #[inline]
            pub const fn is_metal(self) -> bool {
                matches!(
                    self.atomic_number(),
                    3 | 4
                        | 11..=13
                        | 19..=31
                        | 37..=50
                        | 55..=83
                        | 87..=116
                ) || (POLONIUM_IS_METAL && self.atomic_number() == 84)
            }

            /// Looks up an element by its atomic number Z ∈ [1, 118].
            #[inline]
            pub const fn from_atomic_number(z: u8) -> Option<Self> {
                match z {
                    $( $z => Some(Self::$variant), )+
                    _ => None,
                }
            }

            /// Returns the official IUPAC element symbol (e.g. `"C"`, `"Zn"`), or `"X"` for
            /// [`Element::Unknown`].
            #[inline]
            pub const fn symbol(self) -> &'static str {
                match self {
                    Self::Unknown => "X",
                    $( Self::$variant => $sym, )+
                }
            }

            /// Returns the official IUPAC English element name (e.g. `"Carbon"`, `"Zinc"`).
            #[inline]
            pub const fn name(self) -> &'static str {
                match self {
                    Self::Unknown => "Unknown",
                    $( Self::$variant => $name, )+
                }
            }

            /// Parses an element symbol (trimmed, ASCII case-insensitive).
            ///
            /// Resolves non-IUPAC aliases (`"D"`/`"T"` → `H`, `"X"`/`"?"` → `Unknown`). Returns
            /// `None` for unrecognized strings.
            pub fn from_symbol(symbol: &str) -> Option<Self> {
                let s = symbol.trim();
                if s.is_empty() || s.len() > 3 || !s.is_ascii() {
                    return None;
                }
                let mut buf = [0u8; 3];
                for (dst, src) in buf.iter_mut().zip(s.bytes()) {
                    *dst = src.to_ascii_uppercase();
                }
                let upper = std::str::from_utf8(&buf[..s.len()]).ok()?;
                if let Some(&(_, aliased)) =
                    SYMBOL_ALIASES.iter().find(|&&(alias, _)| alias == upper)
                {
                    return Some(aliased);
                }
                Self::ALL
                    .iter()
                    .copied()
                    .find(|e| e.symbol().eq_ignore_ascii_case(upper))
            }
        }
    };
}

/// Whether polonium (Z = 84) is classified as a metal in [`Element::is_metal`] (post-transition
/// metal per IUPAC vs. metalloid boundary in some older periodic tables).
const POLONIUM_IS_METAL: bool = true;

/// Non-IUPAC element symbol aliases recognized by [`Element::from_symbol`] (uppercase keys).
const SYMBOL_ALIASES: [(&str, Element); 4] = [
    ("D", Element::H),
    ("T", Element::H),
    ("X", Element::Unknown),
    ("?", Element::Unknown),
];

define_elements! {
    1   => H  ("H",  "Hydrogen"),
    2   => He ("He", "Helium"),
    3   => Li ("Li", "Lithium"),
    4   => Be ("Be", "Beryllium"),
    5   => B  ("B",  "Boron"),
    6   => C  ("C",  "Carbon"),
    7   => N  ("N",  "Nitrogen"),
    8   => O  ("O",  "Oxygen"),
    9   => F  ("F",  "Fluorine"),
    10  => Ne ("Ne", "Neon"),
    11  => Na ("Na", "Sodium"),
    12  => Mg ("Mg", "Magnesium"),
    13  => Al ("Al", "Aluminium"),
    14  => Si ("Si", "Silicon"),
    15  => P  ("P",  "Phosphorus"),
    16  => S  ("S",  "Sulfur"),
    17  => Cl ("Cl", "Chlorine"),
    18  => Ar ("Ar", "Argon"),
    19  => K  ("K",  "Potassium"),
    20  => Ca ("Ca", "Calcium"),
    21  => Sc ("Sc", "Scandium"),
    22  => Ti ("Ti", "Titanium"),
    23  => V  ("V",  "Vanadium"),
    24  => Cr ("Cr", "Chromium"),
    25  => Mn ("Mn", "Manganese"),
    26  => Fe ("Fe", "Iron"),
    27  => Co ("Co", "Cobalt"),
    28  => Ni ("Ni", "Nickel"),
    29  => Cu ("Cu", "Copper"),
    30  => Zn ("Zn", "Zinc"),
    31  => Ga ("Ga", "Gallium"),
    32  => Ge ("Ge", "Germanium"),
    33  => As ("As", "Arsenic"),
    34  => Se ("Se", "Selenium"),
    35  => Br ("Br", "Bromine"),
    36  => Kr ("Kr", "Krypton"),
    37  => Rb ("Rb", "Rubidium"),
    38  => Sr ("Sr", "Strontium"),
    39  => Y  ("Y",  "Yttrium"),
    40  => Zr ("Zr", "Zirconium"),
    41  => Nb ("Nb", "Niobium"),
    42  => Mo ("Mo", "Molybdenum"),
    43  => Tc ("Tc", "Technetium"),
    44  => Ru ("Ru", "Ruthenium"),
    45  => Rh ("Rh", "Rhodium"),
    46  => Pd ("Pd", "Palladium"),
    47  => Ag ("Ag", "Silver"),
    48  => Cd ("Cd", "Cadmium"),
    49  => In ("In", "Indium"),
    50  => Sn ("Sn", "Tin"),
    51  => Sb ("Sb", "Antimony"),
    52  => Te ("Te", "Tellurium"),
    53  => I  ("I",  "Iodine"),
    54  => Xe ("Xe", "Xenon"),
    55  => Cs ("Cs", "Caesium"),
    56  => Ba ("Ba", "Barium"),
    57  => La ("La", "Lanthanum"),
    58  => Ce ("Ce", "Cerium"),
    59  => Pr ("Pr", "Praseodymium"),
    60  => Nd ("Nd", "Neodymium"),
    61  => Pm ("Pm", "Promethium"),
    62  => Sm ("Sm", "Samarium"),
    63  => Eu ("Eu", "Europium"),
    64  => Gd ("Gd", "Gadolinium"),
    65  => Tb ("Tb", "Terbium"),
    66  => Dy ("Dy", "Dysprosium"),
    67  => Ho ("Ho", "Holmium"),
    68  => Er ("Er", "Erbium"),
    69  => Tm ("Tm", "Thulium"),
    70  => Yb ("Yb", "Ytterbium"),
    71  => Lu ("Lu", "Lutetium"),
    72  => Hf ("Hf", "Hafnium"),
    73  => Ta ("Ta", "Tantalum"),
    74  => W  ("W",  "Tungsten"),
    75  => Re ("Re", "Rhenium"),
    76  => Os ("Os", "Osmium"),
    77  => Ir ("Ir", "Iridium"),
    78  => Pt ("Pt", "Platinum"),
    79  => Au ("Au", "Gold"),
    80  => Hg ("Hg", "Mercury"),
    81  => Tl ("Tl", "Thallium"),
    82  => Pb ("Pb", "Lead"),
    83  => Bi ("Bi", "Bismuth"),
    84  => Po ("Po", "Polonium"),
    85  => At ("At", "Astatine"),
    86  => Rn ("Rn", "Radon"),
    87  => Fr ("Fr", "Francium"),
    88  => Ra ("Ra", "Radium"),
    89  => Ac ("Ac", "Actinium"),
    90  => Th ("Th", "Thorium"),
    91  => Pa ("Pa", "Protactinium"),
    92  => U  ("U",  "Uranium"),
    93  => Np ("Np", "Neptunium"),
    94  => Pu ("Pu", "Plutonium"),
    95  => Am ("Am", "Americium"),
    96  => Cm ("Cm", "Curium"),
    97  => Bk ("Bk", "Berkelium"),
    98  => Cf ("Cf", "Californium"),
    99  => Es ("Es", "Einsteinium"),
    100 => Fm ("Fm", "Fermium"),
    101 => Md ("Md", "Mendelevium"),
    102 => No ("No", "Nobelium"),
    103 => Lr ("Lr", "Lawrencium"),
    104 => Rf ("Rf", "Rutherfordium"),
    105 => Db ("Db", "Dubnium"),
    106 => Sg ("Sg", "Seaborgium"),
    107 => Bh ("Bh", "Bohrium"),
    108 => Hs ("Hs", "Hassium"),
    109 => Mt ("Mt", "Meitnerium"),
    110 => Ds ("Ds", "Darmstadtium"),
    111 => Rg ("Rg", "Roentgenium"),
    112 => Cn ("Cn", "Copernicium"),
    113 => Nh ("Nh", "Nihonium"),
    114 => Fl ("Fl", "Flerovium"),
    115 => Mc ("Mc", "Moscovium"),
    116 => Lv ("Lv", "Livermorium"),
    117 => Ts ("Ts", "Tennessine"),
    118 => Og ("Og", "Oganesson"),
}

impl fmt::Display for Element {
    #[inline]
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.symbol())
    }
}

/// Error returned when parsing a string into an [`Element`] via [`FromStr`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParseElementError {
    pub input: String,
}

impl fmt::Display for ParseElementError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "unrecognized element symbol: {:?}", self.input)
    }
}

impl std::error::Error for ParseElementError {}

impl FromStr for Element {
    type Err = ParseElementError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::from_symbol(s).ok_or_else(|| ParseElementError { input: s.to_owned() })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn size_is_one_byte() {
        assert_eq!(std::mem::size_of::<Element>(), 1);
    }

    #[test]
    fn all_elements_round_trip_z_and_symbol() {
        assert_eq!(Element::Unknown.atomic_number(), 0);
        assert_eq!(Element::from_atomic_number(0), None);
        assert_eq!(Element::from_atomic_number(119), None);

        for (i, &el) in Element::ALL.iter().enumerate() {
            let z = (i + 1) as u8;
            assert_eq!(el.atomic_number(), z);
            assert_eq!(Element::from_atomic_number(z), Some(el));
            assert_eq!(Element::from_symbol(el.symbol()), Some(el));
            assert_eq!(Element::from_symbol(&el.symbol().to_ascii_lowercase()), Some(el));
            assert_eq!(Element::from_symbol(&el.symbol().to_ascii_uppercase()), Some(el));
            assert!(el.is_known());
        }
    }

    #[test]
    fn isotopes_and_placeholders() {
        assert_eq!(Element::from_symbol("D"), Some(Element::H));
        assert_eq!(Element::from_symbol("t"), Some(Element::H));
        assert_eq!(Element::from_symbol("X"), Some(Element::Unknown));
        assert_eq!(Element::from_symbol(" zn "), Some(Element::Zn));
        assert_eq!(Element::from_symbol("ZZ"), None);
        assert_eq!(Element::from_symbol(""), None);
    }
}
