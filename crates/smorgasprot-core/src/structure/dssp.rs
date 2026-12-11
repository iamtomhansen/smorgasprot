//! Secondary structure from PDB/mmCIF records, or computed with DSSP (Kabsch & Sander, 1983).
//!
//! ## Summary
//! Assigns per-residue [`SecStruct`] (`Helix`, `Sheet`, `Loop`) across polypeptide chains. The
//! main entry point is [`assign_secondary_structure`], controlled by [`SecStructMode`].
//!
//! ## Considerations
//! Computed assignment follows DSSP 4.6 (PDB-REDO `libdssp/src/dssp.cpp`): Kabsch–Sander H-bond
//! energies for residue pairs with Cα atoms within 9 Å, keeping each donor's two best acceptors;
//! β-bridges grown into ladders and merged across β-bulges; then α helices over strands, and
//! 3₁₀/π helices only where free, with π preferred over α. β-sheets may cross chains. Output is
//! reduced to three states: H/G/I → `Helix`, E/B → `Sheet`, everything else → `Loop`.
//!
//! Deviations from DSSP 4.6:
//! - Energies are unrounded f32 (DSSP rounds to 0.001 kcal/mol in f64).
//! - The amide H is placed only across an intact peptide bond. DSSP also places it after a chain
//!   break, using the unrelated preceding C=O.
//! - PPII (P), turns (T) and bends (S) are not computed; each reduces to `Loop`.
//!
//! ## References
//! - Kabsch, W., Sander, C. (1983). Dictionary of protein secondary structure: pattern
//!   recognition of hydrogen-bonded and geometrical features.
//!   https://doi.org/10.1002/bip.360221211
//! - DSSP 4.6: https://github.com/PDB-REDO/dssp/
//! 
//! ## TODO
//! - Fully port DSSP 4.6 including PPII, turns, bends, etc.

use std::collections::VecDeque;

use glam::Vec3;
use smorgasprot_structure::{DepositedSecStruct, DepositedSecStructKind, HelixClass};

use crate::geometry::SpatialGrid3D;
use crate::structure::{HelixType, ResidueIdx, SecStruct, Structure};

crate::param_group! {
    /// Secondary structure assignment at load time.
    #[desc = "Controls whether secondary structure is computed from 3D coordinates (DSSP) or read from the file's HELIX/SHEET records."]
    pub struct DsspParams("dssp", "Secondary structure") {
        /// Where per-residue secondary structure comes from.
        mode: SecStructMode = SecStructMode::ComputeDssp, "Secondary structure source";
    }
}

/// Kabsch–Sander electrostatic coupling `q₁·q₂·f` = −332 × 0.42 × 0.2 (kcal·Å/mol).
const COUPLING_CONSTANT: f32 = -27.888;
/// Floor on H-bond energy, also assigned to clashing donor–acceptor pairs (kcal/mol).
const MIN_HBOND_ENERGY: f32 = -9.9;
/// An H-bond exists strictly below this energy (kcal/mol).
const MAX_HBOND_ENERGY: f32 = -0.5;
/// Any donor–acceptor atom distance below this scores as a clash (Å).
const MIN_ATOM_DISTANCE_A: f32 = 0.5;
/// Residue pairs with Cα atoms farther apart than this are never scored (Å).
const MAX_CA_DISTANCE_A: f32 = 9.0;
/// Consecutive residues with C(i−1)–N(i) farther apart than this are a chain break (Å).
const MAX_PEPTIDE_BOND_A: f32 = 2.5;

crate::param_choice! {
    /// Where per-residue secondary structure comes from.
    pub enum SecStructMode {
        /// Compute from 3D coordinates (Kabsch & Sander, 1983 DSSP), ignoring file records.
        ComputeDssp("compute_dssp", "Compute (DSSP)"),
        /// Use `_struct_conf` / `_struct_sheet_range` (mmCIF) or `HELIX` / `SHEET` (PDB) records,
        /// falling back to DSSP when the file has none (e.g. de novo models).
        FromFileOrComputeDssp("from_file_or_compute_dssp", "File records, else compute"),
        /// Use file records only; residues stay `Loop` if there are none.
        FromFile("from_file", "File records only"),
    }
}

/// Assigns [`SecStruct`] to all polypeptide residues; `deposited` carries the file's secondary
/// structure spans parsed by `smorgasprot-structure`, used by the `FromFile*` modes.
pub fn assign_secondary_structure(
    structure: &mut Structure,
    deposited: Option<&[DepositedSecStruct]>,
    mode: SecStructMode,
) {
    let from_file = match mode {
        SecStructMode::ComputeDssp => None,
        SecStructMode::FromFile | SecStructMode::FromFileOrComputeDssp => {
            deposited.and_then(|spans| file_secondary_structure(structure, spans))
        }
    };

    let assigned = match (from_file, mode) {
        (Some(assigned), _) => assigned,
        (None, SecStructMode::FromFile) => vec![SecStruct::Loop; structure.residues.len()],
        (None, _) => compute_dssp(structure),
    };

    for (res, ss) in structure.residues.iter_mut().zip(assigned) {
        res.sec_struct = ss;
    }
}

// --- File records -------------------------------------------------------------------------------

/// Per-residue secondary structure from deposited file records, or `None` if no record matches a
/// polypeptide residue.
fn file_secondary_structure(
    structure: &Structure,
    spans: &[DepositedSecStruct],
) -> Option<Vec<SecStruct>> {
    let mut assigned = vec![SecStruct::Loop; structure.residues.len()];
    let mut any_matched = false;
    for span in spans {
        let sec_struct = match span.kind {
            DepositedSecStructKind::Sheet => SecStruct::Sheet,
            DepositedSecStructKind::Turn | DepositedSecStructKind::Bend => SecStruct::Loop,
            DepositedSecStructKind::Helix(HelixClass::Alpha) => SecStruct::Helix(HelixType::Alpha),
            DepositedSecStructKind::Helix(HelixClass::ThreeTen) => {
                SecStruct::Helix(HelixType::ThreeTen)
            }
            DepositedSecStructKind::Helix(HelixClass::Pi) => SecStruct::Helix(HelixType::Pi),
            DepositedSecStructKind::Helix(
                HelixClass::LeftHandedAlpha | HelixClass::PolyProline | HelixClass::Other,
            ) => SecStruct::Helix(HelixType::Unknown),
        };
        for (ss, res) in assigned.iter_mut().zip(&structure.residues) {
            if res.kind.is_polypeptide()
                && structure.chain(res.chain_idx).chain_id == span.chain_id
                && (span.start_seq..=span.end_seq).contains(&res.seq_num)
            {
                *ss = sec_struct;
                any_matched = true;
            }
        }
    }

    any_matched.then_some(assigned)
}

// --- DSSP ---------------------------------------------------------------------------------------

/// Assigns secondary structure from backbone hydrogen-bond patterns.
fn compute_dssp(structure: &Structure) -> Vec<SecStruct> {
    let dssp = Dssp::new(structure);

    let mut ss = vec![SecStruct::Loop; dssp.residues.len()];
    dssp.assign_sheets(&mut ss);
    dssp.assign_helices(&mut ss);

    let mut assigned = vec![SecStruct::Loop; structure.residues.len()];
    for (res, ss) in dssp.residues.iter().zip(ss) {
        assigned[res.residue.0 as usize] = ss;
    }
    assigned
}

/// A polypeptide residue with a complete N/CA/C/O backbone.
struct DsspResidue {
    residue: ResidueIdx,
    /// Residues share a segment iff no chain break separates them.
    segment: u32,
    n: Vec3,
    ca: Vec3,
    c: Vec3,
    o: Vec3,
    /// Amide hydrogen, 1 Å from N antiparallel to the preceding C=O; `None` for proline and the
    /// first residue of a segment.
    h: Option<Vec3>,
}

#[derive(Clone, Copy)]
struct HBond {
    acceptor: usize,
    energy: f32,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum BridgeKind {
    Parallel,
    Antiparallel,
}

/// A run of consecutive β-bridges between residues `i` and partners `j`, both ascending.
struct Ladder {
    kind: BridgeKind,
    i: VecDeque<usize>,
    j: VecDeque<usize>,
}

impl Ladder {
    fn new(kind: BridgeKind, i: usize, j: usize) -> Self {
        Self { kind, i: VecDeque::from([i]), j: VecDeque::from([j]) }
    }

    fn i_span(&self) -> (usize, usize) {
        (self.i[0], self.i[self.i.len() - 1])
    }

    fn j_span(&self) -> (usize, usize) {
        (self.j[0], self.j[self.j.len() - 1])
    }

    /// True if bridge `(i, j)` of `kind` is the next rung of this ladder.
    fn continues_to(&self, kind: BridgeKind, i: usize, j: usize) -> bool {
        let (j_first, j_last) = self.j_span();
        self.kind == kind
            && self.i_span().1 + 1 == i
            && match kind {
                BridgeKind::Parallel => j_last + 1 == j,
                BridgeKind::Antiparallel => j + 1 == j_first,
            }
    }

    fn push(&mut self, i: usize, j: usize) {
        self.i.push_back(i);
        match self.kind {
            BridgeKind::Parallel => self.j.push_back(j),
            BridgeKind::Antiparallel => self.j.push_front(j),
        }
    }

    /// Appends a later ladder of the same kind.
    fn absorb(&mut self, other: Ladder) {
        self.i.extend(other.i);
        match self.kind {
            BridgeKind::Parallel => self.j.extend(other.j),
            BridgeKind::Antiparallel => {
                for j in other.j.into_iter().rev() {
                    self.j.push_front(j);
                }
            }
        }
    }
}

/// Backbone geometry and H-bond tables for the residues DSSP operates on.
struct Dssp<'a> {
    structure: &'a Structure,
    residues: Vec<DsspResidue>,
    /// Residue pairs `(i, j)` with `i < j` and Cα–Cα within `MAX_CA_DISTANCE_A`.
    near: Vec<(usize, usize)>,
    /// Each donor's two lowest-energy acceptors.
    acceptors: Vec<[Option<HBond>; 2]>,
}

impl<'a> Dssp<'a> {
    fn new(structure: &'a Structure) -> Self {
        let residues = backbone_residues(structure);
        let near = near_pairs(&residues);

        let mut acceptors = vec![[None; 2]; residues.len()];
        for &(i, j) in &near {
            record_hbond(&mut acceptors[i], j, hbond_energy(&residues[i], &residues[j]));
            // NH(i+1)→CO(i) spans a single peptide bond and would score as a spurious H-bond.
            if j != i + 1 {
                record_hbond(&mut acceptors[j], i, hbond_energy(&residues[j], &residues[i]));
            }
        }

        Self { structure, residues, near, acceptors }
    }

    /// True if NH(`donor`) → CO(`acceptor`) is one of the donor's two best H-bonds.
    fn has_hbond(&self, donor: usize, acceptor: usize) -> bool {
        self.acceptors[donor]
            .iter()
            .flatten()
            .any(|b| b.acceptor == acceptor && b.energy < MAX_HBOND_ENERGY)
    }

    /// True if no chain break lies between residues `a <= b`.
    fn no_chain_break(&self, a: usize, b: usize) -> bool {
        self.residues[a].segment == self.residues[b].segment
    }

    fn chain_name(&self, i: usize) -> &str {
        let res = self.structure.residue(self.residues[i].residue);
        self.structure.chain(res.chain_idx).chain_id.as_str()
    }

    /// Classifies residues `i` and `j` as a β-bridge from the H-bonds of their flanking residues.
    fn bridge(&self, i: usize, j: usize) -> Option<BridgeKind> {
        let n = self.residues.len();
        if i == 0
            || j == 0
            || i + 1 >= n
            || j + 1 >= n
            || !self.no_chain_break(i - 1, i + 1)
            || !self.no_chain_break(j - 1, j + 1)
        {
            return None;
        }

        let hb = |donor, acceptor| self.has_hbond(donor, acceptor);
        if (hb(i + 1, j) && hb(j, i - 1)) || (hb(j + 1, i) && hb(i, j - 1)) {
            Some(BridgeKind::Parallel)
        } else if (hb(i + 1, j - 1) && hb(j + 1, i - 1)) || (hb(j, i) && hb(i, j)) {
            Some(BridgeKind::Antiparallel)
        } else {
            None
        }
    }

    /// Builds β-ladders from bridges, merging ladders separated by a β-bulge.
    fn ladders(&self) -> Vec<Ladder> {
        // 1. Grow ladders from bridges in (i, j) order.
        let mut ladders: Vec<Ladder> = Vec::new();
        for &(i, j) in &self.near {
            let Some(kind) = self.bridge(i, j) else {
                continue;
            };
            match ladders.iter_mut().find(|l| l.continues_to(kind, i, j)) {
                Some(ladder) => ladder.push(i, j),
                None => ladders.push(Ladder::new(kind, i, j)),
            }
        }

        // 2. Merge bulge-linked ladders, visiting them in DSSP's (chain, first residue) order.
        ladders.sort_by(|a, b| {
            self.chain_name(a.i[0]).cmp(self.chain_name(b.i[0])).then(a.i[0].cmp(&b.i[0]))
        });
        let mut a = 0;
        while a < ladders.len() {
            let mut b = a + 1;
            while b < ladders.len() {
                if self.is_bulge(&ladders[a], &ladders[b]) {
                    let absorbed = ladders.remove(b);
                    ladders[a].absorb(absorbed);
                } else {
                    b += 1;
                }
            }
            a += 1;
        }

        ladders
    }

    /// True if `b` continues `a` across a β-bulge: a gap of < 6 residues on one strand and < 3 on
    /// the other. Gaps are unsigned, as in DSSP, so a `b` preceding `a` wraps large and fails.
    fn is_bulge(&self, a: &Ladder, b: &Ladder) -> bool {
        let ((ibi, iei), (jbi, jei)) = (a.i_span(), a.j_span());
        let ((ibj, iej), (jbj, jej)) = (b.i_span(), b.j_span());
        let i_gap = ibj.wrapping_sub(iei);

        if a.kind != b.kind
            || !self.no_chain_break(ibi.min(ibj), iei.max(iej))
            || !self.no_chain_break(jbi.min(jbj), jei.max(jej))
            || i_gap >= 6
            || (iei >= ibj && ibi <= iej)
        {
            return false;
        }

        let j_gap = match a.kind {
            BridgeKind::Parallel => jbj.wrapping_sub(jei),
            BridgeKind::Antiparallel => jbi.wrapping_sub(jej),
        };
        (j_gap < 6 && i_gap < 3) || j_gap < 3
    }

    /// Marks both strands of every ladder as `Sheet`, including residues inside β-bulges.
    fn assign_sheets(&self, ss: &mut [SecStruct]) {
        for ladder in self.ladders() {
            let ((i_first, i_last), (j_first, j_last)) = (ladder.i_span(), ladder.j_span());
            for r in (i_first..=i_last).chain(j_first..=j_last) {
                ss[r] = SecStruct::Sheet;
            }
        }
    }

    /// Assigns α helices over anything, then 3₁₀ only into free residues, then π into free or α
    /// residues (DSSP 4.6 defaults).
    fn assign_helices(&self, ss: &mut [SecStruct]) {
        self.assign_helix(ss, HelixType::Alpha, 4, |_| true);
        self.assign_helix(ss, HelixType::ThreeTen, 3, |s| {
            s.is_loop() || s == SecStruct::Helix(HelixType::ThreeTen)
        });
        self.assign_helix(ss, HelixType::Pi, 5, |s| {
            s.is_loop() || matches!(s, SecStruct::Helix(HelixType::Pi | HelixType::Alpha))
        });
    }

    /// Marks `i..i + stride` as `helix_type` wherever `stride`-turns start at both `i − 1` and `i`,
    /// if every residue in that window is `replaceable`.
    fn assign_helix(
        &self,
        ss: &mut [SecStruct],
        helix_type: HelixType,
        stride: usize,
        replaceable: impl Fn(SecStruct) -> bool,
    ) {
        let n = ss.len();
        let turn_starts: Vec<bool> = (0..n)
            .map(|i| {
                i + stride < n
                    && self.no_chain_break(i, i + stride)
                    && self.has_hbond(i + stride, i)
            })
            .collect();

        for i in 1..n.saturating_sub(stride) {
            let window = &mut ss[i..i + stride];
            if turn_starts[i - 1] && turn_starts[i] && window.iter().all(|&s| replaceable(s)) {
                window.fill(SecStruct::Helix(helix_type));
            }
        }
    }
}

/// Collects polypeptide residues with complete backbones. Any other residue is dropped, as in
/// DSSP, so a residue missing a backbone atom breaks the chain.
fn backbone_residues(structure: &Structure) -> Vec<DsspResidue> {
    let mut residues: Vec<DsspResidue> = Vec::new();
    for res in &structure.residues {
        if !res.kind.is_polypeptide() {
            continue;
        }
        let pos = |name: &str| structure.residue_atom(res.idx, name).map(|a| a.pos_3d);
        let (Some(n), Some(ca), Some(c), Some(o)) = (pos("N"), pos("CA"), pos("C"), pos("O")) else {
            continue;
        };

        let prev = residues.last().filter(|p| {
            structure.residue(p.residue).chain_idx == res.chain_idx
                && p.c.distance(n) <= MAX_PEPTIDE_BOND_A
        });
        let segment = residues.last().map_or(0, |p| p.segment + u32::from(prev.is_none()));
        let h = prev
            .filter(|_| &res.res_name[..3] != b"PRO")
            .and_then(|p| (p.c - p.o).try_normalize())
            .map(|co| n + co);

        residues.push(DsspResidue { residue: res.idx, segment, n, ca, c, o, h });
    }
    residues
}

/// Residue pairs `(i, j)` with `i < j` and Cα–Cα within `MAX_CA_DISTANCE_A`, sorted because
/// H-bond slot ties and ladder growth depend on visiting order.
fn near_pairs(residues: &[DsspResidue]) -> Vec<(usize, usize)> {
    let mut grid = SpatialGrid3D::new(MAX_CA_DISTANCE_A);
    for (i, res) in residues.iter().enumerate() {
        grid.insert(i, res.ca);
    }

    let mut pairs = Vec::new();
    for (i, res) in residues.iter().enumerate() {
        grid.query_radius(res.ca, MAX_CA_DISTANCE_A, |j, _, _| {
            if j > i {
                pairs.push((i, j));
            }
        });
    }
    pairs.sort_unstable();
    pairs
}

/// Kabsch–Sander electrostatic energy (kcal/mol) of NH(`donor`) → CO(`acceptor`); 0 if the
/// donor has no amide H.
fn hbond_energy(donor: &DsspResidue, acceptor: &DsspResidue) -> f32 {
    let Some(h) = donor.h else {
        return 0.0;
    };
    let d_ho = h.distance(acceptor.o);
    let d_hc = h.distance(acceptor.c);
    let d_nc = donor.n.distance(acceptor.c);
    let d_no = donor.n.distance(acceptor.o);

    if [d_ho, d_hc, d_nc, d_no].into_iter().any(|d| d < MIN_ATOM_DISTANCE_A) {
        return MIN_HBOND_ENERGY;
    }

    let energy = COUPLING_CONSTANT / d_ho - COUPLING_CONSTANT / d_hc + COUPLING_CONSTANT / d_nc
        - COUPLING_CONSTANT / d_no;
    energy.max(MIN_HBOND_ENERGY)
}

/// Keeps a donor's two lowest-energy acceptors; an empty slot counts as 0 kcal/mol, as in DSSP.
fn record_hbond(slots: &mut [Option<HBond>; 2], acceptor: usize, energy: f32) {
    let beats = |slot: Option<HBond>| energy < slot.map_or(0.0, |s| s.energy);
    let bond = Some(HBond { acceptor, energy });
    if beats(slots[0]) {
        slots[1] = slots[0];
        slots[0] = bond;
    } else if beats(slots[1]) {
        slots[1] = bond;
    }
}
