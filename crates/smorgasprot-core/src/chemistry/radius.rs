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