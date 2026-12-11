//! Composable, read-only views and deterministic conformer/frame queries over [`Structure`].
//!
//! ## Summary
//! [`StructureView`] lets callers layer opinion-free atom and frame filters with boolean logic
//! without mutating or copying the underlying [`Structure`]:
//! - **Frames**: [`StructureView::first_frame`], [`StructureView::frame`], [`StructureView::select_frames`].
//! - **Conformers**: [`StructureView::primary_conformer`], [`StructureView::alt_loc`].
//! - **Boolean atom algebra**: [`StructureView::filter_atoms`], [`StructureView::and_atom_mask`],
//!   [`StructureView::or_atom_mask`], [`StructureView::not_atoms`].
//! - **Convenience**: [`StructureView::simple`] (`first_frame().primary_conformer()`).
//! - **Materialization**: [`StructureView::to_structure`] produces a standalone, compacted
//!   [`Structure`] with remapped bonds and connections.
//!
//! ## Considerations
//! - **Opinion-free**: Primary conformer selection is purely numerical and deterministic:
//!   atoms with `alt_loc == None` are always kept; for each `(residue, atom_name)` group with
//!   alternate locations, the atom with the highest occupancy in the reference frame wins,
//!   breaking ties alphabetically (`'A' < 'B'`), then by file order (`AtomIdx`).
//! - **Order-independent stacking**: `.primary_conformer().first_frame()` and
//!   `.first_frame().primary_conformer()` produce identical atom and frame selections.

use std::collections::HashMap;

use crate::edit;
use crate::model::{Atom, AtomIdx, Chain, Frame, FrameIdx, Residue, ResidueIdx, Structure};

impl Structure {
    /// Starts a composable, read-only [`StructureView`] covering all atoms and all frames.
    #[inline]
    pub fn view(&self) -> StructureView<'_> {
        StructureView {
            structure: self,
            atom_mask: None,
            frame_indices: None,
        }
    }

    /// Computes a deterministic, opinion-free primary-conformer mask (1:1 with [`Self::atoms`])
    /// using occupancies from `frame_idx`.
    ///
    /// - Every atom with `alt_loc == None` is retained (`true`).
    /// - Within each residue, for every atom name that has alternate conformations
    ///   (`alt_loc == Some(_)`), only the single atom with the highest occupancy in `frame_idx`
    ///   is retained; ties break alphabetically (`'A' < 'B'`), then by lower [`AtomIdx`].
    /// - If `frame_idx` is out of range (e.g. a topology-only structure with no frames),
    ///   occupancies default to `1.0` so ties break alphabetically (`'A' < 'B'`).
    pub fn primary_conformer_mask(&self, frame_idx: FrameIdx) -> Vec<bool> {
        let occupancies = self
            .frames
            .get(frame_idx.0 as usize)
            .map(|f| f.occupancies.as_slice());
        let mut mask = vec![false; self.atoms.len()];

        // Track best candidate per atom name within the current residue:
        // (atom_idx, occupancy, alt_loc_char).
        let mut best_by_name: HashMap<&str, (usize, f32, char)> = HashMap::new();

        for res in &self.residues {
            best_by_name.clear();
            for atom in self.residue_atoms(res.idx) {
                let i = atom.idx.0 as usize;
                let Some(alt) = atom.alt_loc else {
                    mask[i] = true;
                    continue;
                };
                let occ = occupancies.and_then(|o| o.get(i).copied()).unwrap_or(1.0);
                let occ = if occ.is_finite() { occ } else { f32::NEG_INFINITY };

                best_by_name
                    .entry(atom.name.as_str())
                    .and_modify(|best| {
                        let better = occ > best.1
                            || (occ == best.1 && (alt < best.2 || (alt == best.2 && i < best.0)));
                        if better {
                            *best = (i, occ, alt);
                        }
                    })
                    .or_insert((i, occ, alt));
            }
            for &(winner_idx, _, _) in best_by_name.values() {
                mask[winner_idx] = true;
            }
        }

        mask
    }
}

/// A lightweight, composable, read-only view over a subset of atoms and frames in a [`Structure`].
///
/// Filter methods return a new [`StructureView`] and compose with logical AND (unless explicitly
/// using [`Self::or_atom_mask`] or [`Self::not_atoms`]).
#[derive(Clone, Debug)]
pub struct StructureView<'a> {
    structure: &'a Structure,
    /// `None` means all atoms are included; `Some(mask)` is 1:1 with `structure.atoms`.
    atom_mask: Option<Vec<bool>>,
    /// `None` means all frames are included; `Some(frames)` lists selected frames in order.
    frame_indices: Option<Vec<FrameIdx>>,
}

impl<'a> StructureView<'a> {
    /// Returns the underlying [`Structure`].
    #[inline]
    pub fn structure(&self) -> &'a Structure {
        self.structure
    }

    // --- Frame filters --------------------------------------------------------------------------

    /// Restricts the view to the first frame (`FrameIdx(0)`), intersecting with any existing frame
    /// selection.
    pub fn first_frame(self) -> Self {
        if self.structure.frames.is_empty() {
            return Self { frame_indices: Some(Vec::new()), ..self };
        }
        self.frame(FrameIdx(0))
    }

    /// Restricts the view to a single frame `idx`, intersecting with any existing frame selection.
    pub fn frame(mut self, idx: FrameIdx) -> Self {
        let valid = (idx.0 as usize) < self.structure.frames.len();
        self.frame_indices = Some(match self.frame_indices {
            None if valid => vec![idx],
            None => Vec::new(),
            Some(existing) if valid && existing.contains(&idx) => vec![idx],
            Some(_) => Vec::new(),
        });
        self
    }

    /// Restricts the view to frames present in `indices`, intersecting with any existing frame
    /// selection while preserving order and deduplicating.
    pub fn select_frames(mut self, indices: impl IntoIterator<Item = FrameIdx>) -> Self {
        let n_frames = self.structure.frames.len();
        let mut requested = Vec::new();
        for idx in indices {
            if (idx.0 as usize) < n_frames && !requested.contains(&idx) {
                requested.push(idx);
            }
        }
        self.frame_indices = Some(match self.frame_indices {
            None => requested,
            Some(existing) => existing
                .into_iter()
                .filter(|idx| requested.contains(idx))
                .collect(),
        });
        self
    }

    // --- Conformer & atom filters ---------------------------------------------------------------

    /// Restricts atoms to the deterministic primary conformer (highest occupancy per
    /// `(residue, atom_name)`, `'A' < 'B'` tie-break, always keeping `alt_loc == None`).
    ///
    /// Uses the first frame currently selected by the view (or `FrameIdx(0)` if no frames exist).
    pub fn primary_conformer(self) -> Self {
        let ref_frame = self
            .frame_indices
            .as_ref()
            .and_then(|fs| fs.first().copied())
            .unwrap_or(FrameIdx(0));
        self.primary_conformer_for(ref_frame)
    }

    /// Restricts atoms to the deterministic primary conformer evaluated using `frame_idx`'s
    /// occupancies.
    pub fn primary_conformer_for(self, frame_idx: FrameIdx) -> Self {
        let mask = self.structure.primary_conformer_mask(frame_idx);
        self.and_atom_mask(&mask)
    }

    /// Restricts atoms to those with `alt_loc == None || alt_loc == Some(alt)` (e.g. `'A'` or
    /// `'B'`).
    pub fn alt_loc(self, alt: char) -> Self {
        self.filter_atoms(|atom, _, _| atom.alt_loc.is_none() || atom.alt_loc == Some(alt))
    }

    /// Convenience shorthand for `self.first_frame().primary_conformer()`.
    pub fn simple(self) -> Self {
        self.first_frame().primary_conformer()
    }

    /// Intersects the current atom selection with an arbitrary predicate over `(Atom, Residue, Chain)`.
    pub fn filter_atoms(mut self, mut pred: impl FnMut(&Atom, &Residue, &Chain) -> bool) -> Self {
        let mut mask = self
            .atom_mask
            .take()
            .unwrap_or_else(|| vec![true; self.structure.atoms.len()]);
        for chain in &self.structure.chains {
            for res in self.structure.chain_residues(chain.idx) {
                for atom in self.structure.residue_atoms(res.idx) {
                    let i = atom.idx.0 as usize;
                    if mask[i] && !pred(atom, res, chain) {
                        mask[i] = false;
                    }
                }
            }
        }
        self.atom_mask = Some(mask);
        self
    }

    /// Boolean AND between the current atom selection and `mask` (1:1 with `structure.atoms`).
    pub fn and_atom_mask(mut self, mask: &[bool]) -> Self {
        let n = self.structure.atoms.len();
        self.atom_mask = Some(match self.atom_mask {
            None => (0..n).map(|i| mask.get(i).copied().unwrap_or(false)).collect(),
            Some(mut current) => {
                for (i, slot) in current.iter_mut().enumerate() {
                    *slot = *slot && mask.get(i).copied().unwrap_or(false);
                }
                current
            }
        });
        self
    }

    /// Boolean OR between the current atom selection and `mask` (1:1 with `structure.atoms`).
    pub fn or_atom_mask(mut self, mask: &[bool]) -> Self {
        let n = self.structure.atoms.len();
        self.atom_mask = Some(match self.atom_mask {
            None => vec![true; n],
            Some(mut current) => {
                for (i, slot) in current.iter_mut().enumerate() {
                    *slot = *slot || mask.get(i).copied().unwrap_or(false);
                }
                current
            }
        });
        self
    }

    /// Boolean NOT of the current atom selection.
    pub fn not_atoms(mut self) -> Self {
        let n = self.structure.atoms.len();
        self.atom_mask = Some(match self.atom_mask {
            None => vec![false; n],
            Some(mut current) => {
                for slot in &mut current {
                    *slot = !*slot;
                }
                current
            }
        });
        self
    }

    // --- Inspection & iteration -----------------------------------------------------------------

    /// Returns `true` if `idx` is included in this view.
    #[inline]
    pub fn contains_atom(&self, idx: AtomIdx) -> bool {
        let i = idx.0 as usize;
        if i >= self.structure.atoms.len() {
            return false;
        }
        match &self.atom_mask {
            None => true,
            Some(mask) => mask[i],
        }
    }

    /// Returns a 1:1 boolean mask over `structure.atoms` for this view.
    pub fn atom_mask(&self) -> Vec<bool> {
        match &self.atom_mask {
            None => vec![true; self.structure.atoms.len()],
            Some(mask) => mask.clone(),
        }
    }

    /// Number of atoms included in this view.
    pub fn atom_count(&self) -> usize {
        match &self.atom_mask {
            None => self.structure.atoms.len(),
            Some(mask) => mask.iter().filter(|&&b| b).count(),
        }
    }

    /// Iterates over all [`AtomIdx`] included in this view, in file order.
    pub fn atom_indices(&self) -> impl Iterator<Item = AtomIdx> + '_ {
        (0..self.structure.atoms.len()).filter_map(|i| {
            let idx = AtomIdx(i as u32);
            self.contains_atom(idx).then_some(idx)
        })
    }

    /// Iterates over all [`Atom`]s included in this view, in file order.
    pub fn atoms(&self) -> impl Iterator<Item = &'a Atom> + '_ {
        self.structure
            .atoms
            .iter()
            .filter(|a| self.contains_atom(a.idx))
    }

    /// Iterates over the atoms in `res_idx` that are included in this view.
    pub fn residue_atoms(&self, res_idx: ResidueIdx) -> impl Iterator<Item = &'a Atom> + '_ {
        self.structure
            .residue_atoms(res_idx)
            .iter()
            .filter(|a| self.contains_atom(a.idx))
    }

    /// Looks up the first atom in `res_idx` matching `name` that is included in this view.
    pub fn residue_atom(&self, res_idx: ResidueIdx, name: &str) -> Option<&'a Atom> {
        self.residue_atoms(res_idx).find(|a| a.name == name)
    }

    /// Number of frames included in this view.
    pub fn frame_count(&self) -> usize {
        match &self.frame_indices {
            None => self.structure.frames.len(),
            Some(indices) => indices.len(),
        }
    }

    /// Selected [`FrameIdx`] values in order.
    pub fn frame_indices(&self) -> Vec<FrameIdx> {
        match &self.frame_indices {
            None => (0..self.structure.frames.len())
                .map(|i| FrameIdx(i as u32))
                .collect(),
            Some(indices) => indices.clone(),
        }
    }

    /// Iterates over the selected [`Frame`]s in order.
    pub fn frames(&self) -> impl Iterator<Item = &'a Frame> + '_ {
        let structure = self.structure;
        self.frame_indices()
            .into_iter()
            .map(move |idx| structure.frame(idx))
    }

    // --- Materialization ------------------------------------------------------------------------

    /// Materializes this view into a standalone, compacted [`Structure`], preserving only the
    /// selected atoms (with remapped bonds and deposited connections) and selected frames.
    pub fn to_structure(&self) -> Structure {
        let mut out = match &self.atom_mask {
            None => self.structure.clone(),
            Some(mask) => edit::extract_atoms(self.structure, |atom, _, _| mask[atom.idx.0 as usize]),
        };
        if let Some(frame_indices) = &self.frame_indices {
            let selected: Vec<Frame> = frame_indices
                .iter()
                .map(|&idx| out.frames[idx.0 as usize].clone())
                .collect();
            out.frames = selected;
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use glam::DVec3;

    use super::*;
    use crate::element::Element;
    use crate::model::{BfactorKind, Bond, BondOrder, BondOrigin, ChainIdx, ChainName};

    /// Builds a 2-frame test structure with one residue containing:
    /// - shared backbone `N`, `CA` (`alt_loc = None`)
    /// - disordered `CB` with `A` (occ 0.35 in frame 0, 0.70 in frame 1) and `B` (occ 0.65 / 0.30)
    /// - tied `CG` with `B` listed before `A` at equal occupancy 0.50 (so `'A'` must win)
    /// - hydrogen `HA` (`alt_loc = None`)
    fn sample_structure() -> Structure {
        let atoms = vec![
            Atom {
                idx: AtomIdx(0),
                residue_idx: ResidueIdx(0),
                chain_idx: ChainIdx(0),
                serial: 1,
                name: "N".into(),
                element: Element::N,
                alt_loc: None,
                formal_charge: 0,
                is_hetatm: false,
            },
            Atom {
                idx: AtomIdx(1),
                residue_idx: ResidueIdx(0),
                chain_idx: ChainIdx(0),
                serial: 2,
                name: "CA".into(),
                element: Element::C,
                alt_loc: None,
                formal_charge: 0,
                is_hetatm: false,
            },
            Atom {
                idx: AtomIdx(2),
                residue_idx: ResidueIdx(0),
                chain_idx: ChainIdx(0),
                serial: 3,
                name: "CB".into(),
                element: Element::C,
                alt_loc: Some('A'),
                formal_charge: 0,
                is_hetatm: false,
            },
            Atom {
                idx: AtomIdx(3),
                residue_idx: ResidueIdx(0),
                chain_idx: ChainIdx(0),
                serial: 4,
                name: "CB".into(),
                element: Element::C,
                alt_loc: Some('B'),
                formal_charge: 0,
                is_hetatm: false,
            },
            Atom {
                idx: AtomIdx(4),
                residue_idx: ResidueIdx(0),
                chain_idx: ChainIdx(0),
                serial: 5,
                name: "CG".into(),
                element: Element::C,
                alt_loc: Some('B'),
                formal_charge: 0,
                is_hetatm: false,
            },
            Atom {
                idx: AtomIdx(5),
                residue_idx: ResidueIdx(0),
                chain_idx: ChainIdx(0),
                serial: 6,
                name: "CG".into(),
                element: Element::C,
                alt_loc: Some('A'),
                formal_charge: 0,
                is_hetatm: false,
            },
            Atom {
                idx: AtomIdx(6),
                residue_idx: ResidueIdx(0),
                chain_idx: ChainIdx(0),
                serial: 7,
                name: "HA".into(),
                element: Element::H,
                alt_loc: None,
                formal_charge: 0,
                is_hetatm: false,
            },
        ];

        let residues = vec![Residue {
            idx: ResidueIdx(0),
            chain_idx: ChainIdx(0),
            entity_idx: None,
            auth_seq_id: 1,
            label_seq_id: Some(1),
            ins_code: None,
            comp_id: "LEU".into(),
            atom_range: (0, atoms.len() as u32),
        }];

        let chains = vec![Chain {
            idx: ChainIdx(0),
            auth_asym_id: ChainName::new("A"),
            label_asym_id: Some(ChainName::new("A")),
            residue_range: (0, 1),
        }];

        let coords = vec![DVec3::ZERO; atoms.len()];
        let frames = vec![
            Frame {
                model_num: 1,
                coords: coords.clone(),
                b_factors: vec![20.0; atoms.len()],
                b_factor_kind: BfactorKind::IsotropicB,
                occupancies: vec![1.0, 1.0, 0.35, 0.65, 0.50, 0.50, 1.0],
                unit_cell: None,
                time_ps: None,
            },
            Frame {
                model_num: 2,
                coords,
                b_factors: vec![25.0; atoms.len()],
                b_factor_kind: BfactorKind::IsotropicB,
                occupancies: vec![1.0, 1.0, 0.70, 0.30, 0.50, 0.50, 1.0],
                unit_cell: None,
                time_ps: None,
            },
        ];

        let bonds = vec![
            Bond::new(AtomIdx(0), AtomIdx(1), BondOrder::Single, BondOrigin::CcdTemplate),
            Bond::new(AtomIdx(1), AtomIdx(2), BondOrder::Single, BondOrigin::CcdTemplate),
            Bond::new(AtomIdx(1), AtomIdx(3), BondOrder::Single, BondOrigin::CcdTemplate),
        ];

        Structure {
            name: "test".into(),
            chains,
            residues,
            atoms,
            frames,
            bonds,
            ..Structure::default()
        }
    }

    #[test]
    fn primary_conformer_prefers_higher_occupancy_then_alphabetical() {
        let s = sample_structure();
        // Frame 0: CB 'B' (0.65) beats 'A' (0.35); CG 'A' (0.50) beats 'B' (0.50) alphabetically.
        assert_eq!(
            s.primary_conformer_mask(FrameIdx(0)),
            vec![true, true, false, true, false, true, true]
        );
        // Frame 1: CB 'A' (0.70) beats 'B' (0.30).
        assert_eq!(
            s.primary_conformer_mask(FrameIdx(1)),
            vec![true, true, true, false, false, true, true]
        );
    }

    #[test]
    fn view_stacking_is_order_independent_and_matches_simple() {
        let s = sample_structure();
        let a = s.view().primary_conformer().first_frame();
        let b = s.view().first_frame().primary_conformer();
        let c = s.view().simple();

        assert_eq!(a.atom_mask(), b.atom_mask());
        assert_eq!(b.atom_mask(), c.atom_mask());
        assert_eq!(a.frame_indices(), vec![FrameIdx(0)]);
        assert_eq!(b.frame_indices(), vec![FrameIdx(0)]);
        assert_eq!(c.frame_indices(), vec![FrameIdx(0)]);
    }

    #[test]
    fn primary_conformer_across_all_frames_and_first_frame_all_conformers() {
        let s = sample_structure();

        let all_frames_primary = s.view().primary_conformer();
        assert_eq!(all_frames_primary.frame_count(), 2);
        assert_eq!(all_frames_primary.atom_count(), 5);

        let first_frame_all_alts = s.view().first_frame();
        assert_eq!(first_frame_all_alts.frame_count(), 1);
        assert_eq!(first_frame_all_alts.atom_count(), 7);

        let conformer_b_all_frames = s.view().alt_loc('B');
        assert_eq!(conformer_b_all_frames.frame_count(), 2);
        assert_eq!(
            conformer_b_all_frames.atom_mask(),
            vec![true, true, false, true, true, false, true]
        );
    }

    #[test]
    fn boolean_algebra_and_materialization() {
        let s = sample_structure();
        let heavy_simple = s
            .view()
            .simple()
            .filter_atoms(|atom, _, _| atom.element != Element::H);
        assert_eq!(heavy_simple.atom_count(), 4);
        assert_eq!(
            heavy_simple.residue_atom(ResidueIdx(0), "CB").unwrap().alt_loc,
            Some('B')
        );

        let materialized = heavy_simple.to_structure();
        assert_eq!(materialized.atoms.len(), 4);
        assert_eq!(materialized.frames.len(), 1);
        // N-CA and CA-CB(B) survive; CA-CB(A) is dropped.
        assert_eq!(materialized.bonds.len(), 2);

        // Complement via not_atoms.
        let excluded = heavy_simple.not_atoms();
        assert_eq!(excluded.atom_count(), 3); // CB(A), CG(B), HA
    }
}
