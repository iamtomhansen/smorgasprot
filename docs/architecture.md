# Architecture

Two-crate Rust workspace. `smorgasprot-core` is the analysis engine: pure data in, pure data out, no UI dependencies. `smorgasprot-app` is the egui GUI for native desktop and (soon) WASM, plus the frozen HTML exporter. A bare `cargo run` launches the app (`default-members`).

```
smorgasprot/
├── design.md                 Vision and doc map
├── docs/                     This folder
├── examples/                 13AJ.smorg (the bundled example session, embedded in both builds) and its source 13AJ.cif.gz
├── viewer.html, js/          Legacy JS viewer (frozen; superseded by export/template.html)
└── crates/
    ├── smorgasprot-core/src/
    │   ├── parallel.rs           Order-preserving parallel loops (rayon natively, sequential on wasm)
    │   ├── params.rs             AnalysisParams + param_group!/param_choice! macros (every tunable, with docs and ranges)
    │   ├── chemistry.rs          Coordinate-independent chemical identity & physicochemical tables (future chematic/CCD home)
    │   ├── chemistry/
    │   │   └── amino_acids.rs    ElementExt (vdW/covalent radii), AminoAcid, ResidueKind classification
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
        ├── main.rs               Native CLI: load, then GUI / --export-html / --serve
        ├── lib.rs                Module map and layering
        ├── app.rs                SmorgasprotApp: frame loop, panel layout, routes each Action group to its domain handler
        ├── camera.rs             Orbit camera, ViewAxis snapping
        ├── workspace.rs          Workspace: the open ViewerDatasets and which is active (handles WorkspaceAction; runs InterfaceAction builds as jobs and installs their results)
        ├── dataset.rs            ViewerDataset: the open structure (chains, interfaces, source complex, render-ready snapshot — frozen JSON contract)
        ├── render_policy.rs      Display defaults for a freshly loaded dataset (tessellation preset, face culling), as a pure function of atom count
        ├── loader.rs             Load pipeline (parse → partition → map → meshes) for structures and sessions, the embedded example; handles LoadAction
        ├── jobs.rs               JobQueue: work finishing on a later frame (threads natively, next-frame on wasm, or external callbacks via spawn_with); cooperative cancellation; handles JobAction
        ├── files.rs              rfd dialogs, drag-and-drop, file-type detection
        ├── fetch.rs              PDB entry IDs, FetchParams, download URLs (RCSB/PDBe/PDBj via ehttp), native mirror + download-folder lookup
        ├── session.rs            Session files (.smorg): capture/encode/decode, presentation settings, per-tab camera view, save (native dialog or browser download); handles SessionAction
        ├── persistence.rs        config.rs (preferences) — drafted, not yet wired into lib.rs
        ├── clock.rs              Local time of day from the platform (libc / Win32 / JS Date), for console stamps and the automatic theme
        ├── config.rs             AppConfig (rendering, view, analysis defaults) on disk + hot-reload watcher; handles ConfigAction
        ├── action.rs             Action: app-level commands queued by panels, grouped by handling domain
        ├── console.rs            Console: message log stamped with local time (plus job duration where timed); the status bar shows the newest entry
        ├── state.rs              UiState; options, tween, view_params
        ├── style.rs              palette, lenses, sizing
        ├── icons.rs              Vector icons painted with egui shapes (icons/draw.rs), IconTile and IconButton widgets
        ├── panels.rs             top_bar (with workspace tabs), status_bar, console, fetch_dialog, quit_dialog (native), about, busy_overlay (wasm), welcome, side_dock (sliding side panels with edge tabs), complex/interface controls, inspector, widgets
        │                         (panels/parameters.rs is drafted but not yet wired into panels.rs)
        ├── viewport.rs           Input, picking, right-click menu, scene dispatch; complex_scene, cartography_scene, gizmo, grid, scale_bar, draw_list, plane_space, ball_stick_mesh, cartoon_mesh
        └── export.rs             Exporter (handles ExportAction): screenshot.rs (PNG), html.rs + template.html (frozen viewer), server.rs (--serve)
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

File → Open Structure… (native file dialog, `files::dialogs::pick_structures`) or
dropping a `.pdb`/`.cif` file onto the window (`files::take_dropped`) both resolve to a
list of paths and call `SmorgasprotApp::start_load`, which spawns one background job
running `loader::load_paths` and timing it. On success the job's `JobOutput::Opened`
**replaces the whole workspace** — `self.datasets`/`self.active` and the selection are
reset to just the newly loaded structure(s) — and a success status message reports how
long the load took. A failed load leaves the current workspace untouched and shows an
error message instead. While a job is in flight, the status bar shows a spinner with
the job's label instead of the usual message/dataset summary. Startup (`main.rs`) does
not go through this path; it still loads a CLI file synchronously before the window opens.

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

Dependency order, low to high: `camera`, `console`, `state` → `render_policy` → `dataset` → `workspace` → `style` → `panels`, `viewport` → `app`. `loader`, `jobs`, `files`, `persistence` (drafted, unwired), `export` are I/O edges used by `app` and `main`. Lower layers never import higher ones. (`render_policy` only borrows `state::SurfaceCulling`'s enum definition, not `UiState` itself — it's a pure function of a dataset's atom count, not app/UI logic. The only caller is `dataset::ViewerDataset::new`, which uses it to initialize `draw_preset`/`draw_mesh`/`culling` — all three live on `ViewerDataset` itself, editable afterward via the Complex panel, exactly like any other per-dataset fact; `app.rs` never touches render policy or these fields at all, by design — see `panels/complex_controls.rs` for where they're read/written instead.)

Per frame, `SmorgasprotApp::update`:
1. Advances tweens and the console clock (the status-bar banner expires on its own), and writes any pending PNG capture. A transparent PNG is captured on a later frame drawn with no viewport background (`UiState::transparent_capture`, read through `UiState::backdrop`) and a transparent clear colour, with the side panels' edge tabs hidden; colours derived from the background keep using the palette's.
2. Applies any finished load job, replacing the workspace on success (see above).
3. Queues dropped files as a `LoadAction::Files`.
4. Draws panels. Panels edit `UiState` directly (including logging to `UiState::console`) and push `Action`s for app-level effects (load, export, select, config); the app routes each `Action` group to its domain's handler.
5. Draws the viewport. Only `viewport.rs` mutates camera and selection; scenes only paint. In Sandwich a click picks, by priority, an atom (selecting it and its residue), a contact edge (`Selection::selected_edge`, by its endpoints' global atoms), a residue territory (`selected_residue`), or background (clearing the selection); `cartography_scene::pick` decides, and only what is drawn can be picked. Highlights are one rule: after the scene, `paint_highlights` outlines the selected atom, contact (a capsule outline) and territory thick, and whatever a click would select (the same per-frame `pick`) thin in `ViewParams::highlight_color`, and selected fills are tinted toward that colour (`palette::tint`; half as much when only hovered), which shows on light and dark colours alike; widths and tint strength are `HighlightParams`.
6. Applies the queued actions.

Cartoon ribbons, atom spheres, and interface boundary/envelope/negative meshes are CPU-projected
and painted as one depth-sorted `egui::Mesh` per frame (`DrawList`). Chain molecular surfaces
instead render on a dedicated `wgpu` pipeline (`viewport/gpu_surface.rs`) with a real,
per-dataset depth buffer: a chain at effectively opaque alpha (`>= 0.999`) uses a normal
depth-tested, depth-writing pipeline (so triangle submission order never matters — this is what
guarantees alpha-1 chains actually occlude each other and themselves); a translucent chain
depth-*tests* but doesn't depth-*write*, so it's still correctly hidden behind nearer opaque
geometry without fighting other translucent fragments for the z-buffer, at the cost of blending
overlapping translucent layers in draw order rather than true back-to-front order (an earlier
attempt used Weighted Blended OIT instead; reverted; see the module's header comment for why it
can't guarantee opacity). The result is composited as one textured quad under the `DrawList`
layer; `complex_scene` falls back to the CPU triangle path for surfaces when no wgpu backend is
available, when the backend preference is CPU, or under Auto on an OpenGL/WebGL2 adapter
(`GpuSurfaceRenderer::enabled_for`; GPU surfaces currently render blank on WebGL2). The two don't yet depth-test against each other (the GPU quad is always painted
first), and moving every Complex-tab primitive onto that same GPU target is tracked as future
work (`docs/roadmap.md`, Phase 4.1 item 9).

## Parameters

Every tunable number is a field in a `param_group!` struct: one declaration gives the value, default, unit (key suffix `_a`, `_a2`, `_deg`, `_px`), doc string, and editing range. A `ParamVisitor` lets the Parameters window render any group generically, so a new field shows up in the UI with no extra code.

- `AnalysisParams` (core): `sasa`, `contacts`, `relax`, `contour`, `surface`, `geometry`. Changing them requires a recompute.
- `ViewParams` (app, `state/view_params.rs`): `lenses`, `render`, `navigation`. Applied live.
- Layout chrome (gizmo geometry, panel widths) and physical constants (element radii) stay `const`.

Defaults reproduce the reference pipeline; the HTML export at defaults is a byte-identical regression check.

## Persistence

**Sessions** (`session.rs`) are live: File → Save Session writes the active structure as a
`.smorg` file (gzipped JSON; a native save dialog, or a download in the browser), and File →
Open, drag-and-drop, or the welcome screen's example open one. A session holds the structure
file's decompressed text, its `AnalysisParams`, its interface definitions (`InterfacePartition`
rules; atom membership is re-derived on open), the active interface, the presentation settings
tuned in the popovers (surface detail and culling, sheet, cavity and contour meshing; reapplied to
the active interface), and the view (the shown tab and each tab's camera, plus Sandwich's label text and styling). No meshes or results
are stored: opening one rebuilds everything with the saved parameters, so it reproduces the
analysis on any machine. Sessions carry `format_version` and use `#[serde(default)]`, so older
files keep loading as fields are added; a newer format is refused. Other view state (layers, styling)
isn't saved yet. A session's `AnalysisParams` can't be edited in the app; Preferences' analysis
defaults apply only to structures opened afterwards.

**Not yet wired in** — `persistence.rs` and `panels/parameters.rs` are drafted for the rest but
aren't declared in `lib.rs`/`panels.rs` (no Open Recent, no Parameters window with a Recompute
button).

| Tier | Contents | Storage |
| --- | --- | --- |
| Preferences (`AppConfig`) | Working `AnalysisParams`, last `UiState` (incl. `ViewParams`), recent files | eframe storage (RON file natively, `localStorage` on web), auto-saved |
| Session (`Session`, `*.smorg`) — live | Structure text, `AnalysisParams`, interface definitions, active interface, presentation settings, tab and per-tab cameras | Explicit File → Save Session / Open |
| HTML report | `ViewerDataset[]` JSON in the frozen viewer template | File → Export |

## Targets

- **Native**: `cargo run [-- FILE --group-a A --group-b C]`. File dialogs via `rfd` (xdg-portal on Linux).
- **HTML export**: `--export-html [out.html]` or File → Export. `ViewerDataset`'s JSON field names are a frozen contract with `template.html`.
- **Live server**: `--serve` hosts the HTML report and recomputes on chain reassignment (`POST /api/recompute`).
- **WASM** (dev builds; `web/index.html` + `.github/workflows/ci.yml` → GitHub Pages): same `SmorgasprotApp`; jobs run inline; files arrive by drag-and-drop, the browser file picker, or PDB fetch (kept in memory, never saved), and the example session is embedded; Save Session downloads the file. Renders via WebGPU, else WebGL2 (WBOIT unavailable there; falls back to depth peeling). Web config isn't persisted, so `?backend=auto|wgpu|webgl2|cpu` picks the backend at startup.
