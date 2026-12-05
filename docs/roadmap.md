# Roadmap: chematic integration

Branch: `chematic`. `main` carries `v0.1.0-alpha` and release bugfixes only; the history of the
earlier rendering/presentation roadmap (Phases 1–5) is in git.

## Goal

Replace hand-written chemistry heuristics in `smorgasprot-core` (residue-name tables, element-only
donor/acceptor guesses, distance-only bonding) with chemically typed atoms and bonds, so that
every contact, surface, and area we report rests on a stated, referenced chemical model.
[chematic](https://github.com/kent-tokyo/chematic) supplies graph chemistry (CCD component
reading, bond orders, aromaticity, valence/implicit H, charges, SMARTS, small-molecule file
formats); the wwPDB Chemical Component Dictionary (CCD) supplies the component definitions;
we supply macromolecular I/O, protonation rules, and the interface science.

## Architecture in one paragraph

`Structure` stays the single, canonical, mutable model: a PDB/mmCIF entry, a MOL2/SDF ligand,
and a pasted SMILES string all load as a `Structure`. chematic is used as a per-component
"chemistry compiler": each unique component (typically 20–60 per entry) is built from its CCD
definition, perceived once with chematic, and its per-atom chemistry is stamped onto
`AtomRecord`s and `Bond`s by atom name. chematic's `Molecule` is never stored next to
`Structure`; its types stay behind an adapter in `chemistry/`. Core reads CCD data it is given
(files or bytes), exactly as it reads structure files, and owns the on-disk pack format (read and
written at paths it is given), but never fetches anything; downloading definitions and choosing
where packs live belongs to the app crate.

## Decision log

### Settled

| # | Decision | Notes |
| --- | --- | --- |
| D1 | `Structure` remains the canonical model and becomes mutable | Delete solvent, split structures, etc. Mutations must keep dense indices and ranges valid. |
| D2 | chematic types each component once; no stored whole-structure `Molecule` | Avoids a parallel model; perception cost is per unique component, not per atom. |
| D3 | pdbtbx reads both PDB and mmCIF | Upgrade pdbtbx; upstream PR for explicit bonds (`struct_conn`, `CONECT`/`LINK`). chematic's PDB reader is unsuitable (O(n²) bonding, 10k-atom cap, ignores altLoc/iCode/`SSBOND`). |
| D4 | Core reads CCD data but never fetches it; fetching/caching lives in the app crate | Full CCD in `ccd/` (gitignored) for core development and tests. chematic parses one component per call (`parse_ccd_component` rejects multiple data blocks), so dictionary lookup is ours. |
| D5 | Hydrogens: support both file-as-ground-truth and derived implicit H | Never drop file hydrogens (NMR). Every hydrogen's provenance is recorded. |
| D6 | Protonation states are ours | Documented rules at a stated pH; chematic's `pka.rs` (±1–2 units, ADMET triage) is not used for this. |
| D7 | Hydrogen padding for rotatable polar groups | Rotatable H (Ser/Thr/Tyr OH, Lys NH₃⁺, waters) are not given trusted coordinates; their effect enters as radius padding. |
| D8 | The vdW radius model is an app-wide setting | `chemistry/radius.rs` (drafted): `VdwRadiusModel` = Alvarez 2013 (default) / Tsai 1999 / Bondi 1964. |
| D9 | chematic features: `mol`, `perception`, `chem` | `mol` (CCD reader, ligand formats) already pulls in most sub-crates. Native and `wasm32` builds pass; wasm size is measured once code calls chematic (unused code is stripped). |
| D10 | CCD definitions on disk are indexed packs (`chemistry::ccd::pack`) | One gzip member per component (named by ID) plus an append-only plain-text index with the CCD modified date; data is the truth, the index rebuildable. The BGZF/`samtools faidx` pattern with component-aligned blocks. Rejected: one file per component (52k files, block slack), SQLite (C dependency, unreliable locks on HPC network filesystems), embedded KV stores (single-process locks, opaque), zip (index rewritten on every append). Core owns the format; the app downloads and chooses the paths. |
| D11 | Each opened structure owns its CCD definitions, and sessions embed all of them | Embedded definitions win on open: reproducible chemistry, offline and in the browser. ~4% larger sessions (13AJ: 559 → 583 KB). |
| D12 | Bundled subset: curated list plus every amino-acid variant | `scripts/ccd-subset.txt` (amino acids, common modifications and caps, nucleotides, water and solvents, buffers and additives, ions, glycans, cofactors, lipids and detergents) plus all of `aa-variants-v1` (needed for protonation, Phase 4): 394 components, 0.32 MB gzipped. Between local sources, the newest `pdbx_modified_date` wins. |

### Open

| # | Question | Needed by |
| --- | --- | --- |
| O2 | How core receives the definitions to type a structure with (proposal: two-step load, see Phase 2). The app half exists: each `ViewerDataset` holds its definitions (D11), filled by `CcdStore` | Phase 2 |
| O3 | Hydrogen policy details: which mode is default; what happens when file H disagree with our protonation rules; partially protonated files | Phase 1 / 4 |
| O4 | How heavy-atom algorithms (SASA, surfaces, cavities, packing) treat explicit H when present: ignore, or switch to all-atom radii | Phase 6 |
| O5 | Canonical `Element` type: chematic's or pdbtbx's (the other is converted at ingest) | Phase 1 |
| O7 | How an untyped component (no CCD definition available) is presented to the user and excluded from typed analyses | Phase 3 |

## Results that will change

These are deliberate breaking changes to computed output. They are justified by the soundness
of the new logic (documented and referenced in the module), not by matching previous numbers.

- **Bond graph**: template bonds with real orders, deposited `struct_conn` links, polymer links
  via CCD leaving atoms. The 1-3 exclusion in contact scoring is derived from it.
- **H-bonds**: today `ElementExt::is_h_bond_partner` accepts any N/O pair, so acceptor–acceptor
  (backbone O···O) and donor–donor (Lys NZ···Lys NZ) pairs are counted. Typed donors/acceptors
  remove these; expect counts to drop.
- **Salt bridges**: His is always positive today, termini are ignored, metals count as cations.
- **Radii** (when the user picks a non-default `VdwRadiusModel`, or padding is added): every SASA/ΔSASA value, interface membership (the 0.15 Å²
  `BuriedSasa` criterion), clashes, molecular surfaces, cavities.
- **Hydrogens**: files with H (NMR) currently lose them at ingest; keeping them affects every
  algorithm that assumes heavy atoms only.

## Phases

### Phase 0 — Setup

- [x] Enable chematic features (D9).
- [x] Full CCD dev copy in `ccd/` (gitignored): `components.cif.gz` (52,302 components, 529 MB
      uncompressed, median 9.5 KB per component), `aa-variants-v1.cif.gz` (amino-acid protonation
      and terminal variants, e.g. `ALA_LSN3`), `chem_comp_model.cif.gz`, `components-pub.sdf.gz`.
- [x] A test that loads components from the dev CCD (`chemistry::ccd` `full_dictionary_lookup`,
      `#[ignore]`d; run with `--ignored`).
- [ ] A few test fixtures: an NMR entry with H, glycans/covalent ligand, metals, disulfides.
- [ ] Upgrade pdbtbx; confirm behaviour on alt-locs, multiple models, and hydrogens.

### Phase 1 — `Structure` model evolution

- [ ] Hydrogens as first-class atoms with provenance (from file / derived), plus per-heavy-atom
      implicit H count; heavy-only views for algorithms that need them (O3, O4).
- [ ] Chemistry fields on `AtomRecord`/`Bond`: formal charge, aromaticity, hybridization,
      bond order from templates, and a typed/untyped flag per residue.
- [ ] Mutation API that keeps invariants (dense `AtomIdx`, residue/chain ranges, bond indices)
      and invalidates derived annotations (torsions, DSSP): e.g. remove solvent, split chains.
- [ ] Small-molecule structures: one chain/one residue `Structure` for ligand files and SMILES.
- [ ] Settle the canonical `Element` (O5).
- [ ] Remove `res_name`/atom-name truncation (5-character CCD IDs, long atom names).

### Phase 2 — Component library (core) and CCD bootstrap (app)

- [ ] Decide O2. Proposal: a two-step, data-driven load instead of core calling into the app.
      Core parses a structure into an untyped `Structure` and reports the component IDs it
      needs; the app resolves them (bundled → cache → local CCD → network, as available) into a
      `ComponentLibrary`; core then types the structure from that library. Unresolved
      components stay untyped (O7).
- [x] CCD lookup: `chemistry::ccd::CcdLibrary` holds loaded CCD definitions in memory, one
      verbatim `data_` block per component ID, read from any CCD text (full dictionary, subset,
      or single fetched file; a later definition replaces an earlier one) and parsed on demand
      with chematic. An ID that is not loaded comes back as `CcdLookupError::NotLoaded`, and
      `CcdLibrary::missing` lists unloaded IDs; `remove`/`retain`/`clear` free definitions.
      Against the full dictionary: loading takes 2.0 s (release), 52,297 of 52,302 components
      parse (the 5 rejects are placeholders: `UNL`, and `ASX`-style components with element
      `X`), and `CcdComponent::to_molecule` refuses 838, almost all metal-containing, because
      their formal charges are unknown (`?`). Those feed O7.
- [ ] `chemistry/components.rs`: CCD component → typed template through chematic
      (`parse_ccd_component`, `CcdComponent::to_molecule`, ring/aromaticity perception), keyed by
      atom name; includes leaving atoms for polymer linkage.
- [ ] Typing takes the structure's `CcdLibrary` as input (core stays pure data in/out).
- [ ] Replace `contacts/amino_acid_bonds.rs` and the hardcoded solvent/metal/modified-residue
      lists in `ResidueKind` with template data (CCD `_chem_comp.type` where available).
- [x] Core: indexed packs (`chemistry::ccd::pack::CcdPack`, D10). Full dictionary from the
      dev copy: one 164 MB file in 26 s; index loads in 25 ms; one read ~56 µs.
- [x] App: definitions per structure and downloads (`ccd.rs`, `platform/ccd.rs`, `CcdParams`
      in the config). Lookup: the structure's own (session) definitions, then the newest of
      the bundled subset and the folder's `downloads.cif.gz`/`dictionary.cif.gz` packs, then
      RCSB (`files.rcsb.org/ligands/download/<ID>.cif`, concurrent, one job; appended to
      `downloads.cif.gz`); 404 = not in the CCD, remembered for the run. Whole-dictionary
      download from Preferences (native), packed as it streams.
- [x] Bundled subset (D12): `scripts/build-ccd-subset.py` → `assets/ccd/subset.cif.gz`
      (reproducible bytes; header records the inputs' SHA-256 and newest definition date),
      loaded at startup (~9 ms).
- [x] Sessions embed every definition their structure uses (D11).

### Phase 3 — Ingest and covalent topology

- [ ] pdbtbx PR: explicit bonds (`struct_conn` covale/disulf/metalc in mmCIF; `CONECT`/`LINK`
      in PDB), then consume them.
- [ ] Template-matched intra-residue bonds; inter-residue polymer links via leaving atoms;
      deposited links for disulfides, isopeptides, glycosylation, covalent ligands.
- [ ] Geometric perception (`compute_bonds_geometric`, `detect_ss_bonds`) demoted to a flagged
      fallback for untyped components and files without explicit records (O7).
- [ ] `isopeptides.rs` and `coordinations.rs` filled from deposited records, with geometric
      fallback.

### Phase 4 — Protonation and hydrogens

- [ ] Documented pH-7 protonation rules (Asp/Glu, Lys/Arg, His tautomers, termini, common
      ligand groups), exposed as parameters. For amino acids, express each state as a wwPDB
      variant from `aa-variants-v1` (e.g. `ALA_LSN3` for a charged N-terminus) so the atom and H
      definitions come from the CCD and only the choice of variant is ours.
- [ ] File-as-truth mode: read tautomer/protonation from file hydrogens when present.
- [ ] Derived mode: implicit H counts from templates plus protonation rules; coordinates for
      fixed (non-rotatable) H via chematic `add_hydrogens_with_coords` where needed.
- [ ] Rotatable-H padding model (D7).

### Phase 5 — Contacts from typed atoms

- [ ] Donor/acceptor/charge-group roles from typed atoms (a documented rule or SMARTS table;
      chematic's `pharmacophore::detect_features` is too coarse — it marks every neutral N a donor).
- [ ] H-bonds: donor–H···acceptor geometry where H positions are trusted, heavy-atom
      Baker–Hubbard criteria otherwise.
- [ ] Salt bridges between charge groups (resonance-equivalent atoms grouped).
- [ ] Clash tolerances keyed on typed H-bond pairs instead of element N/O.
- [ ] Aliphatic packing weights (`physics::intrinsic_aliphatic_weight`) from atom typing instead
      of residue-name tables.
- [ ] `selection.rs`: new predicates (hydrogen, donor, acceptor, charged, aromatic, ligand,
      polymer).

### Phase 6 — Radii, SASA, and cavities

- [ ] Wire `VdwRadiusModel` (D8) through SASA, surfaces, clashes, and cavities; Tsai 1999 radii
      need hybridization and H count from typed atoms.
- [ ] Decide O4; implement rotatable-H padding.
- [ ] Re-validate ΔSASA against a reference tool (e.g. FreeSASA) on the fixtures.

### Phase 7 — Other inputs

- [ ] MOL/SDF/MOL2 → `Structure` through chematic readers.
- [ ] SMILES → `Structure` with generated 3D coordinates (chematic `threed`), marked as generated.

### Later / optional

- [ ] Partial charges (Gasteiger or MMFF94 via chematic) for an electrostatics lens.
- [ ] π-stacking and cation–π edges from perceived aromatic rings.

## References

- Westbrook, J. D. et al. (2015). The chemical component dictionary: complete descriptions of
  constituent molecules in experimentally determined 3D macromolecules in the Protein Data Bank.
  https://doi.org/10.1093/bioinformatics/btu789
- Tsai, J., Taylor, R., Chothia, C., Gerstein, M. (1999). The packing density in proteins:
  standard radii and volumes. https://doi.org/10.1006/jmbi.1999.2829
- Alvarez, S. (2013). A cartography of the van der Waals territories.
  https://doi.org/10.1039/c3dt50599e
- Word, J. M. et al. (1999). Asparagine and glutamine: using hydrogen atom contacts in the choice
  of side-chain amide orientation. https://doi.org/10.1006/jmbi.1998.2401
