# Architecture

Two-crate Rust workspace. `smorgasprot-core` is the analysis engine: pure data in, pure data out, no UI dependencies. `smorgasprot-app` is the egui GUI for native desktop and WASM. A bare `cargo run` launches the app (`default-members`).

```
smorgasprot/
├── design.md                 Vision and doc map
├── docs/                     This folder
├── examples/                 13AJ.smorg (the bundled example session, embedded in both builds) and its source 13AJ.cif.gz
└── crates/
    ├── smorgasprot-core/src/
    │   ├── parallel.rs           Order-preserving parallel loops (rayon natively, sequential on wasm)
    │   ├── params.rs             AnalysisParams + param_group!/param_choice! macros (every tunable, with docs and ranges)
    │   ├── chemistry.rs          Coordinate-independent chemical identity & physicochemical tables (chematic adapter home; see roadmap.md)
    │   ├── chemistry/
    │   │   ├── amino_acids.rs    ElementExt (vdW/covalent radii), AminoAcid, ResidueKind classification
    │   │   ├── ccd.rs            CcdLibrary: loaded CCD definitions in memory, one CIF block per ComponentId, parsed on demand by chematic; CcdBlocks streaming splitter; modified_date; reports unloaded IDs, never fetches
    │   │   ├── ccd/pack.rs       CcdPack: indexed CCD pack on disk (one gzip member per component + plain-text .idx); append, create, rebuild index, single-seek reads
    │   │   └── radius.rs         Drafted, unwired: VdwRadiusModel (Alvarez 2013 / Tsai 1999 / Bondi 1964), to become an app-wide setting
    │   ├── geometry.rs           Pure 2D/3D math, no molecular types beyond indices
    │   ├── geometry/
    │   │   ├── angles.rs         Bond and dihedral angles
    │   │   ├── spatial_grid.rs   2D/3D uniform hash grids
    │   │   ├── grid.rs           Regular 2D/3D sampling grids, 3D flood fill & connected components
    │   │   ├── sphere.rs         Geodesic unit-sphere polyhedra (GeodesicPreset, unit_geodesic_sphere)
    │   │   ├── surface_nets.rs   Dual surface nets: 2D contour loops and 3D meshes
    │   │   ├── power_diagram.rs  Power diagrams with radii fitted to target areas (damped Newton)
    │   │   ├── polygon.rs        Clipping, simplification, Chaikin smoothing, point-in-polygon, ear-clipping & Delaunay triangulation
    │   │   └── marching_squares.rs Placeholder
    │   ├── structure.rs          A loaded molecular structure and everything intrinsic to it
    │   ├── structure/
    │   │   ├── model.rs          Index newtypes, Structure, ChainRecord, ResidueRecord, AtomRecord, Bond/BondKind, SecStruct
    │   │   ├── ingest.rs         PDB/mmCIF bytes (optionally gzipped) → Structure; decodes once, shared by pdbtbx and dssp's file records
    │   │   ├── dssp.rs           Secondary structure: DSSP 4.6 (Kabsch–Sander) or file records, per DsspParams
    │   │   ├── torsions.rs       Backbone φ/ψ/ω
    │   │   └── rotamers.rs       Placeholder
    │   ├── selection.rs          AtomSelection algebra (predicates, combinators, and Structure queries)
    │   ├── contacts.rs           Atom–atom connectivity and EdgeKind
    │   ├── contacts/             Covalent bonds (templates, geometric, disulfides, isopeptides placeholder) and noncovalent criteria (H-bonds, salt bridges, vdW clashes, coordinations placeholder)
    │   ├── physics.rs            Structure-level biophysical scoring (pair classification, aliphatic packing density) — independent of interface/
    │   ├── sasa.rs               Shrake-Rupley ΔSASA, interface inclusion
    │   ├── mesh.rs               Atom-annotated 3D triangle meshes and molecular surfaces
    │   ├── mesh/
    │   │   ├── isosurface.rs     SurfaceMesh, atom-tagged surface-net extraction, divergence-theorem volume/area/centroid
    │   │   └── molecular.rs      Per-chain molecular surface (surface nets on a smooth-union SDF)
    │   ├── interface.rs          Submodule declarations and re-exports for interface cartography & geometry
    │   ├── interface/
    │   │   ├── definition.rs     InterfaceSide, InterfaceCriterion, InterfacePartition
    │   │   ├── model.rs          InterfaceMap, ProjectionPlane, ResidueTerritory, AtomNode, InterfaceEdge, InterfaceGeometry (Vec2/Vec3)
    │   │   ├── graph.rs          3D interface graph extraction (SASA + aliphatic packing + contact classification)
    │   │   ├── projection2d.rs   Projection plane (SVD), 2D relaxation (SpatialGrid2D repulsion, optional Dorling spacing) → build_interface_map
    │   │   ├── contour.rs        Residue territory contours (area-fitted power diagram, 2D surface nets), auto SASA scale, fold-aware 3D draping
    │   │   ├── uv_mesh.rs        Interface bisector sheet mesh (log-mean-exp SDF)
    │   │   ├── envelope.rs       Contact envelope, Lawrence & Colman shape complementarity
    │   │   ├── negative_mesh.rs  Sub-solvent voids + volume
    │   │   └── cavities.rs       Probe-accessible buried cavities and solvent channels
    │   └── minimize.rs           Placeholder
    └── smorgasprot-app/src/
        ├── main.rs               Native CLI: load, then launch GUI
        ├── lib.rs                Module map and layering
        ├── app.rs                SmorgasprotApp: frame loop, panel layout, routes each Action group to its domain handler
        ├── camera.rs             Orbit camera, ViewAxis snapping
        ├── workspace.rs          Workspace: the open ViewerDatasets and which is active (handles WorkspaceAction; runs InterfaceAction builds as jobs and installs their results)
        ├── dataset.rs            ViewerDataset: the open structure (chains, interfaces, source complex, its CCD definitions, render-ready snapshot)
        ├── loader.rs             Load pipeline (parse → partition → map → meshes) for structures and sessions, the embedded example; handles LoadAction
        ├── ccd.rs                CcdStore: fills each opened dataset's CCD definitions from the bundled subset, the definition folder's packs, or RCSB; whole-dictionary download (native); handles CcdAction
        ├── jobs.rs               JobQueue: work finishing on a later frame (threads natively, next-frame on wasm, or external callbacks via spawn_with); cooperative cancellation; handles JobAction
        ├── platform.rs           Low-level OS/WASM adapters: clock (local time), files (rfd dialogs, drag-and-drop), fetch (PDB IDs, mirrors, RCSB/PDBe/PDBj), ccd (CcdParams, CCD URLs, the definition folder's pack paths)
        ├── session.rs            Session files (.smorg): capture/encode/decode, presentation settings, per-tab camera view, save (native dialog or browser download); handles SessionAction
        ├── config.rs             AppConfig (rendering, view, analysis defaults, PDB fetching, CCD) on disk; user_cache_dir + hot-reload watcher; handles ConfigAction
        ├── action.rs             Action: app-level commands queued by panels, grouped by handling domain
        ├── console.rs            Console: message log stamped with local time (plus job duration where timed); the status bar shows the newest entry
        ├── state.rs              UiState; slice, cartography, garnish, presentation, tween, view_params
        ├── style.rs              palette, lenses, sizing, channels
        ├── icons.rs              Vector icons painted with egui shapes (icons/draw.rs), IconTile and IconButton widgets
        ├── meshes.rs             Procedural 3D molecular mesh builders: cartoon (DSSP + Cα prism), ball_stick, spheres
        ├── render.rs             wgpu 3D renderer: types, pipelines, targets, buffers, surface (GpuSurfaceRenderer), shaders/*.wgsl
        ├── viewport.rs           Reusable 3D canvas engine (camera input, picking::RayCast, gizmo, grid, scale_bar, draw_list, plane_space, scene_common); slice_scene/{picking,gpu,cpu}, cartography_scene/{picking,gpu,cpu,overlays}
        ├── ui.rs                 Three-tier UI: kit/ (widgets/{popovers,param_editor}, cards, legend, palette_editor, side_dock), shell/ (top_bar, status_bar, welcome, preferences, console, modals/overlays), modes/ (ModeCtx dispatch; slice, cartography, garnish)
        └── export.rs             Exporter (handles ExportAction): screenshot.rs (PNG)
```

Modules use the `foo.rs` + `foo/` layout (no `mod.rs`). Within `smorgasprot-core`, dependencies flow strictly downward: `chemistry` & `geometry` → `structure` → `selection` → `contacts` / `physics` / `sasa` → `mesh` → `interface`.

There is deliberately **one** type for "a loaded structure": `dataset::ViewerDataset`
(`workspace::Workspace` only holds the open ones and tracks the active one). It
owns the source `Structure`, every computed `InterfaceViewData`, and the
analysis params that produced them. Editing chain-to-group membership goes through
`InterfacePartition` (via `ViewerDataset::add_interface`/`replace_interface`/`remove_interface`), not a separate
draft/commit pair.

## Load pipeline

```mermaid
flowchart LR
    path["InputFile (path or bytes)"] --> parse["structure::load_structure_from_bytes"]
    part["InterfacePartition (Group A / B chains)"]
    parse --> map["interface::projection2d::build_interface_map"]
    part --> map
    parse --> surf["mesh::molecular::build_chain_surface_mesh (per chain)"]
    map --> geom["interface::build_interface_geometry"]
    surf --> geom
    part --> geom
    map --> ds["ViewerDataset"]
    geom --> ds
    surf --> ds
```

`loader::load_path`/`loader::load` run this whole pipeline for one file; every step
takes its slice of `AnalysisParams`. Meshing dominates the cost, so loads run as
background jobs (`jobs::JobQueue`) rather than blocking the UI thread.

### Opening a structure after startup

File → Open (native dialog, `platform::files::dialogs::pick_openable`), dropping files onto
the window (`platform::files::take_dropped`), and fetching a PDB ID (`platform::fetch`) all
become a `LoadAction`. `loader::apply` spawns a background job (`jobs::JobQueue`) that runs
`loader::load` for a structure, or decodes a `.smorg` session. On success the job's
`JobOutput::Opened` is handed to `Workspace::open`, which **replaces the open datasets** with the
newly loaded one and logs how long the load took; a failed load leaves the workspace untouched
and logs an error instead. One structure is open at a time for now. A file named on the native
command line (`main.rs`) is instead loaded synchronously, before the window opens.

### Chemical component definitions

Each `ViewerDataset` owns the CCD definitions of the components its structure uses
(`components`, a `CcdLibrary`), so closing it frees them and saving it embeds them in the
session. After a structure opens, `CcdStore::provide` adds the definitions it lacks (those
`Structure::component_ids` names that its session didn't bring). Of the local sources, the
definition with the newest `_chem_comp.pdbx_modified_date` wins:

- the bundled subset `assets/ccd/subset.cif.gz` (built by `scripts/build-ccd-subset.py` from
  `scripts/ccd-subset.txt` plus every amino-acid variant), loaded at startup;
- native only, two packs (`chemistry::ccd::pack`) in the definition folder
  (`platform::ccd::local`): `downloads.cif.gz`, definitions downloaded one at a time and
  appended; and `dictionary.cif.gz`, the whole CCD, written by Preferences → Chemical
  Components (`JobKind::Dictionary`: wwPDB `aa-variants-v1.cif.gz` then `components.cif.gz`,
  packed as they stream in).

What none has is downloaded from RCSB in one `JobKind::Components` job when
`CcdParams::download_missing` is on, appended to `downloads.cif.gz` when `save_downloads` is
on, and added to the dataset that asked. An RCSB 404 means the CCD has no such component; the
ID is remembered for the run and not requested again. The browser build has only the bundled
subset, sessions, and in-memory downloads. Nothing consumes the definitions yet (roadmap
Phase 2).

## Core data model (`structure/model.rs`, `interface/model.rs`)

| Type | Role |
| --- | --- |
| `Structure` | All chains, residues, heavy atoms in file order, the covalent bond graph, and per-residue secondary structure and torsions. Interface sides are not stored here; `InterfacePartition` assigns them. |
| `InterfaceSide` | `SideA`, `SideB`, `None` (unassigned chains: rendered slate, excluded from the map). |
| `InterfaceMap` | Pure topology plus cartography: `plane`, `territories`, `nodes` (`AtomNode`), `edges` (`InterfaceEdge`). Drives the Interface tab. |
| `InterfaceGeometry` | Derived visual meshes kept out of the map: `sheet_mesh`, `envelope_mesh`, `negative_mesh`, `void_volume_a3`. |
| `SurfaceMesh` | Vertices, normals, triangles, and `nearest_atom` per vertex (O(1) interface highlighting). |
| Index newtypes | `AtomIdx`, `ResidueIdx`, `ChainIdx`, `AtomNodeIdx`, `TerritoryIdx` (dense `u32`). |

`AtomNode.b_factor` holds the crystallographic B-factor or AlphaFold pLDDT; the UI chooses the interpretation.

## App architecture

Dependency order, low to high (as declared in `lib.rs`): `platform` → `camera`, `console`, `state` → `dataset` → `workspace`, `render`, `action` → `style` → `meshes` → `viewport` → `ui` → `app`. `loader`, `ccd`, `jobs`, `session`, `config`, `export` are I/O edges used by `app` and `main`. Lower layers never import higher ones. Per-dataset render defaults (`draw_preset`, `draw_mesh`, `culling`) live on `ViewerDataset`, initialized from its atom count (`display_defaults_for` in `dataset.rs`) and edited afterwards from the UI; `app.rs` never owns them.

Per frame, `SmorgasprotApp::update`:
1. Advances tweens and the console clock (the status-bar banner expires on its own), and writes any pending PNG capture. A transparent PNG is captured on a later frame drawn with no viewport background (`UiState::transparent_capture`, read through `UiState::backdrop`) and a transparent clear colour, with the side panels' edge tabs hidden; colours derived from the background keep using the palette's.
2. Applies any finished load job, replacing the workspace on success (see above).
3. Queues dropped files as a `LoadAction::Files`.
4. Draws panels. Panels edit `UiState` directly (including logging to `UiState::console`) and push `Action`s for app-level effects (load, export, select, config); the app routes each `Action` group to its domain's handler.
5. Draws the viewport. Only `viewport.rs` mutates camera and selection; scenes only paint. In Sandwich a click picks, by priority, an atom (selecting it and its residue), a contact edge (`Selection::selected_edge`, by its endpoints' global atoms), a residue territory (`selected_residue`), or background (clearing the selection); `cartography_scene::pick` decides, and only what is drawn can be picked. Highlights are one rule: after the scene, `paint_highlights` outlines the selected atom, contact (a capsule outline) and territory thick, and whatever a click would select (the same per-frame `pick`) thin in `ViewParams::highlight_color`, and selected fills are tinted toward that colour (`palette::tint`; half as much when only hovered), which shows on light and dark colours alike; widths and tint strength are `HighlightParams`.
6. Applies the queued actions.

3D geometry (meshes, polygons, lines, sphere impostors) renders through
`render::GpuSurfaceRenderer` (`render/surface.rs`) into one shared, depth-tested offscreen
target: opaque geometry first, then translucent geometry resolved by the user's
`TransparencyMode` — weighted blended OIT (`Wboit`), exact `DepthPeeling`, or `CentroidSorted` —
then screen-space silhouette outlines. `Wboit` falls back to depth peeling when the adapter can't
blend `Rgba16Float`. Scenes fall back to a CPU-projected, depth-sorted `egui::Mesh`
(`viewport::draw_list::DrawList`) when the backend preference is CPU, or under Auto on an
OpenGL/WebGL2 adapter, where GPU surfaces currently render blank
(`GpuSurfaceRenderer::enabled_for`).

## Parameters

Every tunable number is a field in a `param_group!` struct: one declaration gives the value, default, unit (key suffix `_a`, `_a2`, `_deg`, `_px`), doc string, and editing range. A `ParamVisitor` lets the Parameters window render any group generically, so a new field shows up in the UI with no extra code.

- `AnalysisParams` (core): `sasa`, `contacts`, `relax`, `contour`, `surface`, `geometry`. Changing them requires a recompute.
- `ViewParams` (app, `state/view_params.rs`): `lenses`, `render`, `navigation`. Applied live.
- Layout chrome (gizmo geometry, panel widths) and physical constants (element radii) stay `const`.


## Persistence

**Sessions** (`session.rs`) are live: File → Save Session writes the active structure as a
`.smorg` file (gzipped JSON; a native save dialog, or a download in the browser), and File →
Open, drag-and-drop, or the welcome screen's example open one. A session holds the structure
file's decompressed text, its `AnalysisParams`, its interface definitions (`InterfacePartition`
rules; atom membership is re-derived on open), the active interface, the presentation settings
tuned in the popovers (surface detail and culling, sheet, cavity and contour meshing; reapplied to
the active interface), the CCD definition of every component the structure uses (which take
precedence on open, so the chemistry is reproduced exactly), and the view (the shown tab and each tab's camera, plus Sandwich's label text and styling). No meshes or results
are stored: opening one rebuilds everything with the saved parameters, so it reproduces the
analysis on any machine. Sessions carry `format_version` and use `#[serde(default)]`, so older
files keep loading as fields are added; a newer format is refused. Other view state (layers, styling)
isn't saved yet. A session's `AnalysisParams` can't be edited in the app; Preferences' analysis
defaults apply only to structures opened afterwards.

| Tier | Contents | Storage |
| --- | --- | --- |
| Preferences (`AppConfig`) | Working `AnalysisParams`, last `UiState` (incl. `ViewParams`), recent files | eframe storage (RON file natively, `localStorage` on web), auto-saved |
| Session (`Session`, `*.smorg`) — live | Structure text, `AnalysisParams`, interface definitions, active interface, presentation settings, tab and per-tab cameras | Explicit File → Save Session / Open |

## Targets

- **Native**: `cargo run [-- FILE --group-a A --group-b C]`. File dialogs via `rfd` (xdg-portal on Linux).
- **WASM** (dev builds; `web/index.html` + `.github/workflows/pages.yml` → GitHub Pages): same `SmorgasprotApp`; jobs run inline; files arrive by drag-and-drop, the browser file picker, or PDB fetch (kept in memory, never saved), and the example session is embedded; Save Session downloads the file. Renders via WebGPU, else WebGL2 (WBOIT unavailable there; falls back to depth peeling). Web config isn't persisted, so `?backend=auto|wgpu|webgl2|cpu` picks the backend at startup.
