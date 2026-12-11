//! Atomic van der Waals and covalent radius parameterizations.
//!
//! ## Summary
//! Defines [`VdwRadiusModel`] and provides published elemental radius lookup tables:
//! [`alvarez_vdw_radius_a`] (Alvarez, 2013) and [`pyykko_covalent_single_a`] (Pyykkö & Atsumi,
//! 2009).
//!
//! ## Considerations
//! Radii are model-dependent biophysical parameters and therefore live in `smorgasprot-core`
//! rather than on `smorgasprot_structure::Element`.
//!
//! ## References
//! - Alvarez, S. (2013). A cartography of the van der Waals territories.
//!   https://doi.org/10.1039/c3dt50599e
//! - Pyykkö, P., Atsumi, M. (2009). Molecular single-bond covalent radii for elements 1–118.
//!   https://doi.org/10.1002/chem.200800987
//! - Tsai, J., Taylor, R., Chothia, C., Gerstein, M. (1999). The packing density in proteins:
//!   standard radii and volumes. https://doi.org/10.1006/jmbi.1999.2829
//! - Bondi, A. (1964). van der Waals volumes and radii.
//!   https://doi.org/10.1021/j100785a001
//!
//! ## TODO
//! - Add Tsai (1999) group radii and Bondi (1964) elemental radii tables and wire
//!   [`VdwRadiusModel`] through SASA, surfaces, clashes, and cavities.

use smorgasprot_structure::Element;

/// Atomic radius parameterization used for spatial analysis.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum VdwRadiusModel {
    /// Element-based radii (Alvarez, 2013).
    #[default]
    Alvarez2013,

    /// Protein-oriented atomic group radii (Tsai et al., 1999).
    Tsai1999,

    /// Classical elemental radii (Bondi, 1964).
    Bondi1964,
}

/// Van der Waals radii in Ångströms from Alvarez (2013), Table 2, indexed by `Z - 1` (`1..=118`).
/// `None` denotes elements without a published Alvarez (2013) value.
const ALVAREZ_2013_VDW_A: [Option<f32>; 118] = [
    // Period 1 (H–He)
    Some(1.20), Some(1.43),
    // Period 2 (Li–Ne)
    Some(2.12), Some(1.98), Some(1.91), Some(1.77), Some(1.66), Some(1.50), Some(1.46), Some(1.58),
    // Period 3 (Na–Ar)
    Some(2.50), Some(2.51), Some(2.25), Some(2.19), Some(1.90), Some(1.89), Some(1.82), Some(1.83),
    // Period 4 (K–Kr)
    Some(2.73), Some(2.62), Some(2.58), Some(2.46), Some(2.42), Some(2.45), Some(2.45), Some(2.44),
    Some(2.40), Some(2.40), Some(2.38), Some(2.39), Some(2.32), Some(2.29), Some(1.88), Some(1.82),
    Some(1.86), Some(2.25),
    // Period 5 (Rb–Xe)
    Some(3.21), Some(2.84), Some(2.75), Some(2.52), Some(2.56), Some(2.45), Some(2.44), Some(2.46),
    Some(2.44), Some(2.15), Some(2.53), Some(2.49), Some(2.43), Some(2.42), Some(2.47), Some(1.99),
    Some(2.04), Some(2.06),
    // Period 6 (Cs–Rn)
    Some(3.48), Some(3.03), Some(2.98), Some(2.88), Some(2.92), Some(2.95), None,       Some(2.90),
    Some(2.87), Some(2.83), Some(2.79), Some(2.87), Some(2.81), Some(2.83), Some(2.79), Some(2.80),
    Some(2.74), Some(2.63), Some(2.53), Some(2.57), Some(2.49), Some(2.48), Some(2.41), Some(2.29),
    Some(2.32), Some(2.45), Some(2.47), Some(2.60), Some(2.54), None,       None,       None,
    // Period 7 (Fr–Og)
    None,       None,       Some(2.80), Some(2.93), Some(2.88), Some(2.71), Some(2.82), Some(2.81),
    Some(2.83), Some(3.05), Some(3.40), Some(3.05), Some(2.70), None,       None,       None,
    None,       None,       None,       None,       None,       None,       None,       None,
    None,       None,       None,       None,       None,       None,       None,       None,
];

/// Self-consistent single-bond covalent radii in Ångströms from Pyykkö & Atsumi (2009), indexed
/// by `Z - 1` (`1..=118`).
const PYYKKO_2009_COVALENT_SINGLE_A: [f32; 118] = [
    // Period 1 (H–He)
    0.32, 0.46,
    // Period 2 (Li–Ne)
    1.33, 1.02, 0.85, 0.75, 0.71, 0.63, 0.64, 0.67,
    // Period 3 (Na–Ar)
    1.55, 1.39, 1.26, 1.16, 1.11, 1.03, 0.99, 0.96,
    // Period 4 (K–Kr)
    1.96, 1.71, 1.48, 1.36, 1.34, 1.22, 1.19, 1.16,
    1.11, 1.10, 1.12, 1.18, 1.24, 1.21, 1.21, 1.16,
    1.14, 1.17,
    // Period 5 (Rb–Xe)
    2.10, 1.85, 1.63, 1.54, 1.47, 1.38, 1.28, 1.25,
    1.25, 1.20, 1.28, 1.36, 1.42, 1.40, 1.40, 1.36,
    1.33, 1.31,
    // Period 6 (Cs–Rn)
    2.32, 1.96, 1.80, 1.63, 1.76, 1.74, 1.73, 1.72,
    1.68, 1.69, 1.68, 1.67, 1.66, 1.65, 1.64, 1.70,
    1.62, 1.52, 1.46, 1.37, 1.31, 1.29, 1.22, 1.23,
    1.24, 1.33, 1.44, 1.44, 1.51, 1.45, 1.47, 1.42,
    // Period 7 (Fr–Og)
    2.23, 2.01, 1.86, 1.75, 1.69, 1.70, 1.71, 1.72,
    1.66, 1.66, 1.68, 1.68, 1.65, 1.67, 1.73, 1.76,
    1.61, 1.57, 1.49, 1.43, 1.41, 1.34, 1.29, 1.28,
    1.21, 1.22, 1.36, 1.43, 1.62, 1.75, 1.65, 1.57,
];

/// Returns the Alvarez (2013) van der Waals radius (Å) for `element`, or `None` for
/// [`Element::Unknown`] and unmeasured elements.
#[inline]
pub const fn alvarez_vdw_radius_a(element: Element) -> Option<f32> {
    let z = element.atomic_number() as usize;
    if z == 0 || z > ALVAREZ_2013_VDW_A.len() {
        None
    } else {
        ALVAREZ_2013_VDW_A[z - 1]
    }
}

/// Returns the Pyykkö & Atsumi (2009) single-bond covalent radius (Å) for `element`, or `None` for
/// [`Element::Unknown`].
#[inline]
pub const fn pyykko_covalent_single_a(element: Element) -> Option<f32> {
    let z = element.atomic_number() as usize;
    if z == 0 || z > PYYKKO_2009_COVALENT_SINGLE_A.len() {
        None
    } else {
        Some(PYYKKO_2009_COVALENT_SINGLE_A[z - 1])
    }
}