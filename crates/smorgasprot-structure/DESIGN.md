# `smorgasprot-structure` — Design Document

> **Status:** Active design & v0.1 bring-up. Decisions settled below are implemented or scheduled
> for the native I/O milestone; remaining items are explicitly marked **TBD**.

## 1. Mission & Philosophy

`smorgasprot-structure` is an **opinion-free, high-performance** pure-Rust crate for reading,
representing, editing, transforming, and writing 3D chemical and macromolecular structures.

The guiding principle is a strict separation between **objective structural data** (coordinates,
file metadata, official format specifications, crystallographic symmetry, explicit/dictionary
connectivity) and **scientific interpretation** (force fields, van der Waals radius models,
protonation states, rotamer preferences, chemical perception, noncovalent contact scoring).

### In scope (opinion-free)
- **Lossless multi-format I/O:** Reading and writing standard structural formats (starting with
  PDBx/mmCIF and legacy PDB, transparently handling gzip; designed for future formats such as
  BinaryCIF, GROMACS `.gro`/`.xtc`/`.trr`, and XYZ), with configurable reading depth
  (`ReadLevel`: metadata-only, coordinates-only, standard, full).
- **Database-like metadata access:** Exposing a lossless zero-copy CIF document/category layer so
  high-throughput pipelines can query any mmCIF table (`_exptl`, `_refine`, `_citation`,
  `_ma_qa_metric`, etc.) directly.
- **Crystallographic & NMR fidelity from day one:** Preserving occupancy, isotropic B-factors
  (and native pLDDT interpretation), anisotropic displacement tensors (`ANISOU`), alternate
  locations (`alt_loc`), microheterogeneity, insertion codes, formal charges, both `label_*` and
  `auth_*` identifiers, entity records, and lossless deposited connectivity and secondary-structure
  records.
- **Multi-frame ensembles & streaming trajectories:** Separating static topology from per-frame
  coordinates/unit cells so crystal structures (1 frame), NMR ensembles ($N$ models), and streamed
  MD trajectories share one model.
- **Direct structural editing:** Pure geometric and topological mutations — translating, rotating,
  rigid-body transforming, adding/deleting atoms, residues, chains, or bonds, merging and splitting
  structures, and inserting arbitrary components (e.g., placing a CCD ligand using its ideal
  coordinates).
- **Crystallography & biological assemblies:** Unit cell transforms, space-group symmetry algebra,
  expanding an asymmetric unit (ASU) into a unit cell or neighbor shell, resolving special
  positions and cross-symmetry bonds (e.g., `1TRZ` Zn²⁺ on a 3-fold axis), and reconstructing
  biological assemblies.
- **Contiguous, cache-friendly memory layout:** Dense arena indexing (`AtomIdx`, `ResidueIdx`,
  `ChainIdx`, `FrameIdx`) with flat numeric buffers and string-free hot structs suited for
  high-throughput pipelines, interactive visualization, and downstream ML feature extraction.

### Explicitly out of scope (opinionated — belongs in downstream crates)
Operations that require biophysical heuristics, pH assumptions, radius parameterizations, or
statistical libraries are deliberately excluded from this crate:
- **Van der Waals & covalent radii models:** There is no single objective radius set (Alvarez 2013
  vs. Bondi 1964 vs. Tsai 1999 vs. force-field `Rmin/2`). `Element` carries only objective IUPAC
  facts (`atomic_number`, `symbol`, `name`).
- **Rotamer placement / sidechain repacking:** Requires a rotamer library and energy/clash scoring.
- **Implicit hydrogen addition & protonation states:** Depends on pH, tautomer rules, and
  microenvironment. (Explicit hydrogens present in input files are always preserved losslessly.)
- **Residue mutation (e.g., `ALA → TRP`):** Requires choosing a sidechain conformation and
  resolving steric clashes. Callers who want manual editing can still delete/add/position atoms
  directly through the mutation API.
- **Chemical perception & noncovalent analysis:** Aromaticity/hybridization perception, SMARTS,
  partial charges, H-bonds, salt bridges, SASA, and DSSP live in downstream crates such as
  `smorgasprot-core`.

---

## 2. Format Support, Specifications & Cargo Features

All structural file formats encode the same fundamental information: atomic coordinates, covalent
connectivity, experimental metadata, and periodic/symmetry context. `smorgasprot-structure`
normalizes these into one canonical in-memory [`Structure`] and (eventually) serializes back out
to any supported format (e.g., `pdb → cif`).

Official filetype references, version compliance matrices, and (eventually) machine-readable
schemas for interoperability (e.g., Biotite, ModelCIF) are tracked in [`specs/`](specs/filetypes.md).

### Planned format matrix

| Format | Read | Write | Notes |
| --- | --- | --- | --- |
| PDBx/mmCIF (`.cif`, `.mmcif`, `.gz`) | v0.1 | v0.4 | Primary lossless format; native STAR/mmCIF lexer + zero-copy DOM + reader/writer. |
| Legacy PDB (`.pdb`, `.pdb1`, `.ent`, `.gz`) | v0.1 | v0.4 | Fixed-column records incl. `CONECT`, `LINK`, `SSBOND`, `CRYST1`, `SCALE`, `MTRIX`, `REMARK 350`. |
| BinaryCIF (`.bcif`) | Future | Future | Shares the columnar category abstraction with text mmCIF. |
| GROMACS (`.gro`, `.xtc`, `.trr`) | Future | Future | Streaming `TrajectoryReader` + triclinic box vectors. |
| SMILES / MOL / SDF / MOL2 | Future | Future | Optional via `chematic` Cargo feature. |

### Cargo features
- **`ccd` (default):** wwPDB Chemical Component Dictionary (`ChemComp`, `CcdLibrary`, `CcdBlocks`,
  and native-only indexed `CcdPack`). Disabling `ccd` (`default-features = false`) allows barebones
  coordinate processing without dictionary overhead; encountering an unknown ligand without
  explicit bonds leaves its intra-residue covalent topology unresolved (explicitly flagged, never
  guessed). Core library code **never** performs network I/O or chooses filesystem cache paths
  (preserving full WASM compatibility).
- **`rayon` (default, native-only):** Parallel parsing and crystallographic operations on native
  targets. `rayon` is declared under `[target.'cfg(not(target_arch = "wasm32"))'.dependencies]` so
  standard `wasm32` builds never pull in a panicking thread pool even with default features enabled,
  while native callers can still opt out via `default-features = false`.
- **`serde` (default):** `Serialize` / `Deserialize` implementations for all structural types.
- **`chematic` (planned future feature):** Optional bridge to `chematic` for parsing/writing
  SMILES, MOL/SDF, and MOL2 directly into `Structure`.

---

## 3. Core Data Model

The data model separates **our internal model** (`model.rs`) from **format-specific schemas**
(`io/mmcif/`, `io/pdb/`), built around **dense, contiguous arrays** indexed by typed `u32` handles
(`AtomIdx`, `ResidueIdx`, `ChainIdx`, `FrameIdx`, `EntityIdx`).

### Settled data-model decisions
1. **Native 1-byte `Element` (`#[repr(u8)]`):** All 118 IUPAC elements (`H = 1 ..= Og = 118`) plus
   `Unknown = 0`. Slim by design—no radius tables, oxidation states, or i18n strings; isotope
   tracking (`D`/`T`) can be added later as an optional field/side-table if neutron diffraction
   demands it.
2. **Flat `Chain → Residue → Atom` hierarchy (no `Conformer` tier):** Alternate locations live on
   `Atom::alt_loc: Option<char>` rather than splitting residues into partial conformer subtrees
   (which awkwardly separate shared backbone atoms from disordered sidechains). Rare point-mutation
   microheterogeneity is handled cleanly without distorting the 99.9% case.
3. **Deterministic primary conformer view:** Offering a lossless, number-driven primary conformer
   selection (highest occupancy per atom name, breaking ties alphabetically `'A' < 'B'`, always
   retaining `alt_loc == None`) is purely objective and belongs in this crate.
4. **`f64` (`glam::DVec3` / `DMat4`) coordinates:** Full double precision for crystallographic
   fractional transforms, large assemblies/viral capsids, and numerical stability. Visualization
   and ML consumers can cast contiguous slices to `f32` at upload time.
5. **String-free hot structs (planned):** High-performance per-atom and per-residue structs
   (`Atom`, `Residue`) will avoid heap `String` fields by storing interned IDs (e.g. `NameId(u16)`
   into a structure-level string dictionary) or compact fixed-width inline labels, exposing `&str`
   via O(1) dictionary lookups.
6. **Isotropic B-factor / pLDDT vs. anisotropic `ANISOU` side-table:**
   - Every frame carries isotropic `b_factors: Vec<f32>` paired with `b_factor_kind: BfactorKind`
     (`IsotropicB`, `Plddt`, `Unknown`), giving predicted structures (AlphaFold, ModelCIF
     `_ma_qa_metric_local`, Boltz, ESMFold) native first-class support.
   - Only **anisotropic** thermal displacement tensors (`ANISOU` / `_atom_site_anisotrop`, 6 floats
     `[U11, U22, U33, U12, U13, U23]` = 24–48 bytes/atom, absent in ~85% of PDB entries and all
     cryo-EM/NMR/predicted models) live in an optional sparse side-table so typical structures pay
     zero memory cost.
7. **Lossless deposited records:**
   - `ConnectionKind` mirrors all official wwPDB `_struct_conn_type.id` values (`Covalent`,
     `CovalentBase`, `CovalentPhosphate`, `CovalentSugar`, `Disulfide`, `Hydrogen`,
     `MetalCoordination`, `Mismatch`, `ModRes`, `SaltBridge`, plus verbatim `Other(String)`),
     preserving `ptnr1_symmetry` / `ptnr2_symmetry`, bond order, and deposited distance.
   - `DepositedSecStructKind` mirrors `_struct_conf_type.id` and `_struct_sheet_range` (`Helix`
     with full `HelixClass` subtypes, `Sheet`, `Turn`, `Bend`).

### Topology, In-Memory Frames & Streaming Trajectories
- **In-memory `Structure`:** Owns static topology (`chains`, `residues`, `atoms`, `bonds`) plus
  `frames: Vec<Frame>` (`coords: Vec<DVec3>`, `b_factors`, `b_factor_kind`, `occupancies`,
  optional per-frame `unit_cell`, optional `time_ps`). Ideal for crystals (1 frame), NMR ensembles
  (10–50 frames), and small trajectories.
- **Streaming trajectories (planned for MD formats):** Large MD trajectories (e.g. 100k frames in
  `.xtc`/`.trr`) cannot be materialized into one giant `Vec<Frame>`. A future `TrajectoryReader`
  trait will yield frames into a caller-owned reusable `Frame` buffer (`next_frame(&mut Frame)`,
  `seek_frame(usize)`), reusing the exact same `Structure` topology + `Frame` type with zero
  per-frame allocation.
- **Dynamic / reactive bonds (future):** Standard MD keeps covalent topology immutable across
  frames; if reactive MD (ReaxFF, QM/MM) is added later, sparse per-frame bond overrides can be
  attached to `Frame` without taxing static crystal structures.

---

## 4. Crystallography & Biological Assemblies

Crystallographic correctness is a first-class design target, motivated by real structures such as
`examples/1TRZ.cif` (T3R3 human insulin hexamer in space group `H 3`, where Zn²⁺ ions sit directly
on the crystallographic 3-fold axis with `occupancy = 0.33` and coordinate three symmetry-equivalent
His B10 NE2 atoms).

Planned capabilities in `crystal`:
1. **Unit cell & transforms:** Exact `f64` `frac_to_cart` and `cart_to_frac` matrices from cell
   parameters `(a, b, c, α, β, γ)` (respecting deposited `SCALE` transforms when non-standard).
2. **Exact rational symmetry algebra (`SymOp`):** Integer $3 \times 3$ rotation matrices with
   translation vectors in twelfths (`[i8; 3] / 12`), preventing floating-point drift under operator
   composition, paired with PDB symmetry code parsing (`1_555`, `3_655`).
3. **Complete space-group table:** All 230 crystallographic space groups and standard/alternate
   Hermann–Mauguin & Hall settings (including rhombohedral `H 3` vs. `R 3`, monoclinic settings,
   and origin choices).
4. **Special positions vs. symmetry disorder:**
   - Atoms collapsing onto their own symmetry image within tolerance (~0.1–0.25 Å, e.g. `1TRZ` Zn)
     are identified with site multiplicity $m$, deduplicated during assembly/cell expansion with
     combined occupancy $\min(1, m \cdot \text{occ})$, and retain `(asu_atom, sym_op)` provenance.
   - Atoms *near* a symmetry axis whose symmetry mates overlap sterically (~0.3–1.5 Å) with partial
     occupancy (e.g., an asymmetric ligand straddling a 2-fold axis at `occ = 0.5`) are flagged as
     mutually exclusive symmetry disorder rather than merged or treated as bonded/clashing.
5. **Cross-symmetry bond rewriting:** Expanding an ASU into a unit cell or biological assembly
   resolves deposited connections carrying non-identity symmetry codes (`ptnr*_symmetry != 1_555`)
   into concrete bonds between generated symmetry instances—including multiple symmetry-related
   ligands binding to a single collapsed special-position atom.
6. **Biological assembly reconstruction:** Full `_pdbx_struct_assembly_gen` operator expression
   evaluation (ranges and Cartesian products like `(1-60)(61-88)`) and PDB `REMARK 350`.
7. **Periodic symmetry-aware neighbor search:** Fractional-grid spatial queries for crystal
   contacts without materializing full supercells.

---

## 5. Structural Editing & Target Use Cases

### Mutation API (`edit`)
- **Geometric:** `translate`, `rotate`, `transform` (`DVec3` / `DQuat` / `DMat4`, on all atoms or
  a subset, per frame or across frames).
- **Topological (TBD invariants):** `delete_atoms`, `retain_atoms`, `merge`, `split`,
  `add_residue`, `insert_component` (placing a `ChemComp` via ideal coordinates and a rigid
  transform). Mutations maintain contiguous residue/chain ranges and remap bond/connection indices.

### Primary Use Cases
1. **High-throughput processing & metadata mining:** Fast streaming/zero-copy parsing and
   `ReadLevel`-controlled scans across large PDB subsets.
2. **Interactive visualization:** In-memory molecular graph + contiguous coordinate slices ready
   for GPU upload (native and WASM).
3. **Format conversion:** Lossless read → canonical `Structure` → write (`pdb ↔ cif`, and future
   formats).
4. **Machine learning pipelines:** Direct, flat numeric views (`coords`, atomic numbers, residue
   index spans, edge index pairs `(u32, u32)`) for zero-overhead tensor construction.

---

## 6. Module Architecture (Current & Planned File I/O Split)

```text
crates/smorgasprot-structure/
├── specs/                  # Official filetype references, version compliance, future schemas
├── examples/               # Canonical test fixtures (e.g. 1TRZ.cif, 1TRZ.pdb)
└── src/
    ├── lib.rs              # Crate entry point and re-exports
    ├── element.rs          # Native 1-byte IUPAC Element enum (Z = 1..=118 + Unknown)
    ├── error.rs            # Structured StructureError, DocSpan, Strictness, ParseDiagnostic
    ├── model.rs            # Canonical internal model (Structure, Frame, Chain, Residue, Atom, Bond)
    ├── crystal.rs          # UnitCell, CrystalInfo, AssemblyDef, and symmetry engine facade
    │   └── crystal/
    │       ├── symop.rs        # Exact rational SymOp algebra, triplet parser/formatter, SymmetryCode
    │       ├── space_group.rs  # Generative Hall parser + all 230 IT space groups (H-M & Hall)
    │       └── expand.rs       # Special positions, assembly/unit-cell expansion, symmetry_partners
    ├── edit.rs             # Opinion-free transforms, filtering/extraction, and scene-composition merge
    │   └── edit/
    │       └── align.rs        # Kabsch superimposition, frame/plane alignment, angles & dihedrals
    ├── ccd.rs              # (feature = "ccd") ChemComp, CcdLibrary, CcdBlocks, intra-CCD bond resolution
    │   └── ccd/
    │       └── pack.rs     # Native-only indexed multi-member gzip CcdPack
    └── io.rs               # Format detection, ReadOptions/ReadSections, gzip decode, R/W dispatch
        └── io/
            ├── mmcif.rs            # Public facade for PDBx/mmCIF I/O
            │   └── mmcif/
            │       ├── lexer.rs    # Zero-copy STAR/CIF 1.1 tokenizer with DocSpan diagnostics
            │       ├── document.rs # Lossless CifDocument / CifBlock / CifCategory (database-like access)
            │       ├── reader.rs   # Native CifBlock → Structure reader (ReadOptions-aware + inline CCD harvesting)
            │       └── writer.rs   # Native Structure → PDBx/mmCIF (STAR / CIF 1.1) serializer
            └── pdb.rs              # Public facade for legacy PDB I/O
                └── pdb/
                    ├── reader.rs   # Native PDB v3.30 fixed-column reader (Hybrid-36, REMARK 350, LINK/CONECT)
                    └── writer.rs   # Native PDB v3.30 fixed-column writer (Hybrid-36, REMARK 350, SSBOND/LINK/CONECT)
```

---

## 7. Remaining Open Design Decisions (TBD)

1. **String interning representation in `Atom` / `Residue`:** Structure-level string dictionary
   (`NameId(u16)` / `CompIdIdx(u16)`) vs. compact inline fixed-width ASCII (`[u8; 8]`).
2. **Splitting `model.rs`:** Separating pure internal topology (`Structure`, `Frame`, `Chain`,
   `Residue`, `Atom`, `Bond`) from cross-format deposited metadata (`DepositedConnection`,
   `DepositedSecStruct`, `EntityRecord`) while keeping format-specific schemas inside `io/mmcif/`
   and `io/pdb/`.
3. **`CcdPack` provenance recovery:** Optionally mirror `# key\tvalue` provenance headers in member
   0's RFC 1952 `FCOMMENT` so `rebuild_index` preserves provenance alongside entries.
4. **Anisotropic displacement side-table layout:** `Option<Vec<[f32; 6]>>` (dense when present) vs.
   sorted `Vec<(AtomIdx, [f32; 6])>` (sparse when only a subset of atoms has `ANISOU`).