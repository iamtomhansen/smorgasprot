//! Render-ready snapshot of one loaded complex and its interface maps.

use crate::state::SurfaceCulling;
use std::sync::Arc;
use serde::Serialize;
use smorgasprot_core::isosurface::SurfaceMesh;
use smorgasprot_core::structure::{AtomIdx, ChainIdx, ChainName, Element, ResidueIdx, Structure};
use smorgasprot_core::{
    AnalysisParams, AtomNode, AtomNodeIdx, InterfaceGeometry, InterfaceMap, InterfacePartition,
    InterfaceSide, ResidueTerritory, TerritoryIdx,
    projection2d::FlatteningStats,
    interface::{
        CavityParams, ContourParams, GeometryParams, InterfaceMeshParams, build_interface_cavities,
        build_interface_geometry, build_interface_negative_mesh, build_interface_sheet_mesh,
        auto_sasa_area_scale, compute_mesh_volume_a3, compute_territory_contours,
        extract_interface_envelope_meshes,
    },
    surface::{
        GeodesicPreset, SurfaceParams, build_chain_surface_mesh_with_preset, compute_chain_explode_offsets,
    },
};

/// Above this many heavy atoms, new loads start at the coarsest preset and backface culling.
const LARGE_COMPLEX_ATOM_THRESHOLD: usize = 15_000;

/// Per-chain presentation geometry (alpha carbon trace + display molecular surface).
#[derive(Serialize, Clone, Debug)]
pub struct ChainVisualData {
    /// PDB-style chain ID (e.g. "A", "B")
    pub chain_id: ChainName,
    /// Number of residues in this chain.
    pub residue_count: usize,
    /// Number of atoms in this chain.
    pub atom_count: usize,
    /// Alpha carbon positions in plane-local space.
    pub ca_positions: Vec<[f32; 3]>,
    /// Global atom index for each alpha carbon in `ca_positions` (render cache, not exported).
    #[serde(skip)]
    pub ca_atoms: Vec<AtomIdx>,
    /// Presentation-only molecular surface mesh (i.e. not used in core analysis) in plane-local space.
    #[serde(rename = "surface_mesh")]
    pub draw_surface_mesh: SurfaceMesh,
    /// Precomputed world-space subunit explode displacement (Å at full complex explode).
    #[serde(skip)]
    pub draw_explode_offset: [f32; 3],
}

/// User inspectable information about a given atom.
#[derive(Serialize, Clone, Debug)]
pub struct AtomMeta {
    /// Atom name, e.g. "CA" or "OE1".
    pub atom_name: String,
    /// Atom serial number from the source PDB/mmCIF file (1-based).
    pub atom_serial: usize,
    /// Residue name, e.g. "GLU" or "ALA".
    pub res_name: String,
    /// Residue sequence number (1-based).
    pub res_num: i32,
    /// Chain ID, e.g. "A" or "B".
    pub chain_id: ChainName,
    /// Element type for this atom.
    pub element: Element,
    /// van der Waals radius in Ångströms.
    pub vdw_radius_a: f32,
    /// B-factor (temperature factor) or pLDDT for this atom.
    pub b_factor: f32,
    /// Occupancy for this atom (0.0–1.0).
    pub occupancy: f32,
}

impl AtomMeta {
    /// Compact residue:atom label, e.g. `GLU 42:OE1`.
    pub fn residue_atom_label(&self) -> String {
        format!("{} {}:{}", self.res_name, self.res_num, self.atom_name)
    }
}

/// Which interface a build writes to.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum InterfaceTarget {
    New,
    Edit(usize),
}

/// Owned snapshot of what an interface build reads, so it can run as a background job.
pub struct InterfaceBuildInputs {
    complex: Arc<Structure>,
    draw_chain_meshes: Vec<SurfaceMesh>,
    analysis_params: AnalysisParams,
}

impl InterfaceBuildInputs {
    pub fn compute(&self, partition: InterfacePartition) -> Result<InterfaceViewData, String> {
        InterfaceViewData::compute(&self.complex, partition, &self.draw_chain_meshes, &self.analysis_params)
    }
}

/// Precomputed analytical data and presentation meshes for one macromolecular interface partition.
#[derive(Serialize, Clone, Debug)]
pub struct InterfaceViewData {
    /// Interface partition demarcation rules & atom membership.
    pub partition: InterfacePartition,
    /// 2D metric flattening statistics & diagnostics (analytical).
    pub stats: FlatteningStats,
    /// 2D interface map (SVD plane, nodes, edges, Voronoi territories).
    pub map: InterfaceMap,
    /// Presentation 3D boundary meshes (envelope, separator sheet, negative space).
    #[serde(rename = "geometry")]
    pub draw_geometry: InterfaceGeometry,
    /// Analytical sub-solvent void volume (Å³), computed strictly from `AnalysisParams`.
    #[serde(skip)]
    pub analysis_void_volume_a3: f32,
    /// User-inspectable atom metadata for interfacial atoms (1:1 with `map.nodes`).
    pub atom_meta: Vec<AtomMeta>,
    /// Geodesic-unrolled 2D `(u, v)` rest positions for `draw_geometry.sheet_mesh` vertices.
    #[serde(skip)]
    pub sheet_flat_uv: Vec<[f32; 2]>,
    /// Half-total buried SASA (`0.5 * Σ ΔSASA`, Å²) for comparison against sheet surface area.
    #[serde(skip)]
    pub half_buried_sasa_a2: f32,
}

impl InterfaceViewData {
    fn half_buried_sasa(map: &InterfaceMap) -> f32 {
        0.5 * map.nodes.iter().map(|n| n.buried_sasa_a2).sum::<f32>()
    }

    /// Computes analytical flattening, void volume, metadata, and initial display meshes for a partition.
    pub fn compute(
        complex: &Structure,
        mut partition: InterfacePartition,
        draw_chain_meshes: &[SurfaceMesh],
        analysis_params: &AnalysisParams,
    ) -> Result<Self, String> {
        partition.recompute_membership(complex);
        let (map, stats) = smorgasprot_core::projection2d::build_interface_map(complex, &partition, analysis_params)?;
        let draw_geometry = build_interface_geometry(
            complex,
            &partition,
            &map,
            draw_chain_meshes,
            &analysis_params.geometry,
            &analysis_params.interface_mesh,
            &analysis_params.cavities,
        );
        let analysis_void_volume_a3 = draw_geometry.void_volume_a3;
        let sheet_flat_uv =
            smorgasprot_core::projection2d::compute_sheet_flat_uv(&draw_geometry.sheet_mesh, &map.plane);
        let half_buried_sasa_a2 = Self::half_buried_sasa(&map);
        let atom_meta = map.nodes.iter().map(|n| atom_meta(complex, n)).collect();
        Ok(Self {
            partition,
            stats,
            map,
            draw_geometry,
            analysis_void_volume_a3,
            atom_meta,
            sheet_flat_uv,
            half_buried_sasa_a2,
        })
    }

    /// Re-extracts the interface's contact-envelope meshes from updated display chain surfaces.
    /// Display only; doesn't recompute analytical metrics or maps.
    pub fn recompute_draw_envelope(&mut self, complex: &Structure, draw_chain_meshes: &[SurfaceMesh]) {
        let (env_a, env_b) =
            extract_interface_envelope_meshes(draw_chain_meshes, complex, &self.partition, &self.map.nodes);
        self.draw_geometry.envelope_mesh_a = env_a;
        self.draw_geometry.envelope_mesh_b = env_b;
    }

    /// Recomputes presentation 3D boundary meshes from `draw_params` without altering `analysis_void_volume_a3`.
    pub fn recompute_draw_geometry(
        &mut self,
        complex: &Structure,
        draw_chain_meshes: &[SurfaceMesh],
        draw_params: &GeometryParams,
        sheet_params: &InterfaceMeshParams,
        cavity_params: &CavityParams,
    ) {
        let mut draw_geometry = build_interface_geometry(
            complex,
            &self.partition,
            &self.map,
            draw_chain_meshes,
            draw_params,
            sheet_params,
            cavity_params,
        );
        draw_geometry.void_volume_a3 = self.analysis_void_volume_a3;
        self.sheet_flat_uv =
            smorgasprot_core::projection2d::compute_sheet_flat_uv(&draw_geometry.sheet_mesh, &self.map.plane);
        self.draw_geometry = draw_geometry;
    }

    /// Re-evaluates analytical partition rules, flattening, void volume, and metadata from `analysis_params`.
    pub fn recompute_analysis(
        &mut self,
        complex: &Structure,
        draw_chain_meshes: &[SurfaceMesh],
        analysis_params: &AnalysisParams,
    ) -> Result<(), String> {
        self.partition.recompute_membership(complex);
        let (map, stats) = smorgasprot_core::projection2d::build_interface_map(complex, &self.partition, analysis_params)?;
        let analysis_negative = build_interface_negative_mesh(complex, &map.nodes, &analysis_params.geometry);
        self.analysis_void_volume_a3 = compute_mesh_volume_a3(&analysis_negative);
        self.atom_meta = map.nodes.iter().map(|n| atom_meta(complex, n)).collect();
        self.half_buried_sasa_a2 = Self::half_buried_sasa(&map);
        self.map = map;
        self.stats = stats;
        self.recompute_draw_geometry(
            complex,
            draw_chain_meshes,
            &analysis_params.geometry,
            &analysis_params.interface_mesh,
            &analysis_params.cavities,
        );
        Ok(())
    }
}

static NEXT_DATASET_INSTANCE_ID: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(1);

/// The user-facing names and data for a [`Structure`]. All loaded data is identified and
/// labelled here.
#[derive(Serialize, Clone, Debug)]
pub struct ViewerDataset {
    /// Unique ID for this dataset.
    pub id: String,
    /// User-facing title for this dataset.
    pub title: String,
    /// Per-chain geometry (alpha carbon trace + molecular surface).
    pub chains: Vec<ChainVisualData>,
    /// Precomputed interfaces available for inspection (may be empty for a bare complex).
    pub interfaces: Vec<InterfaceViewData>,
    /// Index of the active interface in `interfaces`, or `None` when viewing a bare complex with no active interface.
    #[serde(skip)]
    pub active_interface: Option<usize>,
    /// Geometric centroid of the complex in world coordinates. Used as the camera origin when no interface is active.
    #[serde(skip)]
    pub default_origin: [f32; 3],
    /// Source complex structure (retained in-memory for live recomputation; not exported).
    #[serde(skip)]
    pub complex: Option<Arc<Structure>>,
    /// Immutable analytical parameters used to compute scientific maps, stats, and void volumes.
    #[serde(skip)]
    analysis_params: AnalysisParams,
    /// Unit tessellation preset; decided at construction by `display_defaults_for`, debounced
    /// into `chains[*].draw_surface_mesh` by `recompute_draw_surfaces`/`poll_draw_surface_remesh`.
    #[serde(skip)]
    pub draw_preset: GeodesicPreset,
    /// Presentation meshing parameters, same debounce as above.
    #[serde(skip)]
    pub draw_mesh: SurfaceParams,
    /// Presentation parameters for the 2D/3D interface sheet mesh.
    #[serde(skip)]
    pub draw_interface_mesh: InterfaceMeshParams,
    /// Presentation parameters for probe-accessible cavity detection.
    #[serde(skip)]
    pub draw_cavities: CavityParams,
    /// Presentation parameters for residue territory contour meshing.
    #[serde(skip)]
    pub draw_contour: ContourParams,
    /// Face-culling mode; decided at construction by `display_defaults_for`.
    #[serde(skip)]
    pub culling: SurfaceCulling,
    /// Last presentation tessellation preset baked into `chains[*].draw_surface_mesh`.
    #[serde(skip)]
    applied_draw_preset: GeodesicPreset,
    /// Last presentation `SurfaceParams` baked into `chains[*].draw_surface_mesh`.
    #[serde(skip)]
    applied_draw_surface: SurfaceParams,
    /// Pending debounced presentation surface remesh deadline (`egui` time in seconds).
    #[serde(skip)]
    draw_remesh_due: Option<f64>,
    /// Pending debounced interface sheet remesh deadline (`egui` time in seconds).
    #[serde(skip)]
    sheet_remesh_due: Option<f64>,
    /// Pending debounced cavity remesh deadline (`egui` time in seconds).
    #[serde(skip)]
    cavity_remesh_due: Option<f64>,
    /// Pending debounced residue territory contour remesh deadline (`egui` time in seconds).
    #[serde(skip)]
    contour_remesh_due: Option<f64>,
    /// Unique per-instance key for GPU buffer caching (survives file reloads with the same `id`).
    #[serde(skip)]
    draw_instance_id: u64,
    /// Monotonic generation bumped whenever presentation chain surfaces are remeshed.
    #[serde(skip)]
    draw_mesh_gen: u64,
}

struct DisplayDefaults {
    draw_preset: GeodesicPreset,
    culling: SurfaceCulling,
}

fn display_defaults_for(atom_count: usize) -> DisplayDefaults {
    if atom_count > LARGE_COMPLEX_ATOM_THRESHOLD {
        DisplayDefaults { draw_preset: GeodesicPreset::Octahedron8, culling: SurfaceCulling::Backfaces }
    } else {
        DisplayDefaults { draw_preset: GeodesicPreset::Octahedron18, culling: SurfaceCulling::None }
    }
}

impl ViewerDataset {
    /// Builds initial chain display surfaces and evaluates all given analytical interface partitions.
    pub fn new(
        id: impl Into<String>,
        title: impl Into<String>,
        complex: &Structure,
        partitions: Vec<InterfacePartition>,
        analysis_params: &AnalysisParams,
    ) -> Result<Self, String> {
        let defaults = display_defaults_for(complex.atoms.len());
        let initial_preset = defaults.draw_preset;
        let initial_draw_surface = SurfaceParams::display();
        let explode_offsets = compute_chain_explode_offsets(complex);
        let chains: Vec<ChainVisualData> = complex
            .chains
            .iter()
            .enumerate()
            .map(|(c_idx, chain)| {
                let (ca_positions, ca_atoms) = ca_trace(complex, chain.residue_range);
                ChainVisualData {
                    chain_id: chain.chain_id.clone(),
                    residue_count: (chain.residue_range.1 - chain.residue_range.0) as usize,
                    atom_count: (chain.atom_range.1 - chain.atom_range.0) as usize,
                    ca_positions,
                    ca_atoms,
                    draw_surface_mesh: build_chain_surface_mesh_with_preset(
                        complex,
                        ChainIdx(c_idx as u32),
                        initial_preset,
                        &initial_draw_surface,
                    ),
                    draw_explode_offset: explode_offsets.get(c_idx).copied().unwrap_or([0.0; 3]),
                }
            })
            .collect();

        let draw_chain_meshes: Vec<SurfaceMesh> = chains.iter().map(|c| c.draw_surface_mesh.clone()).collect();
        let mut interfaces = Vec::with_capacity(partitions.len());
        for part in partitions {
            interfaces.push(InterfaceViewData::compute(complex, part, &draw_chain_meshes, analysis_params)?);
        }
        let active_interface = if interfaces.is_empty() { None } else { Some(0) };

        Ok(Self {
            id: id.into(),
            title: title.into(),
            chains,
            interfaces,
            active_interface,
            default_origin: complex_centroid(complex),
            complex: Some(Arc::new(complex.clone())),
            analysis_params: analysis_params.clone(),
            draw_preset: initial_preset,
            draw_mesh: initial_draw_surface.clone(),
            draw_interface_mesh: analysis_params.interface_mesh.clone(),
            draw_cavities: analysis_params.cavities.clone(),
            draw_contour: analysis_params.contour.clone(),
            culling: defaults.culling,
            applied_draw_preset: initial_preset,
            applied_draw_surface: initial_draw_surface,
            draw_remesh_due: None,
            sheet_remesh_due: None,
            cavity_remesh_due: None,
            contour_remesh_due: None,
            draw_instance_id: NEXT_DATASET_INSTANCE_ID.fetch_add(1, std::sync::atomic::Ordering::Relaxed),
            draw_mesh_gen: 1,
        })
    }

    /// Unique `(instance_id, mesh_generation)` pair for GPU surface buffer invalidation.
    pub fn draw_cache_key(&self) -> (u64, u64) {
        (self.draw_instance_id, self.draw_mesh_gen)
    }

    /// Average full-explode subunit displacement across all chains (Å).
    pub fn mean_chain_explode_distance_a(&self) -> f32 {
        if self.chains.is_empty() {
            return 0.0;
        }
        let sum: f32 = self
            .chains
            .iter()
            .map(|c| glam::Vec3::from(c.draw_explode_offset).length())
            .sum();
        sum / (self.chains.len() as f32)
    }

    /// Returns the presentation surface mesh for each chain, in the same order as `chains`.
    fn draw_chain_meshes(&self) -> Vec<SurfaceMesh> {
        self.chains.iter().map(|c| c.draw_surface_mesh.clone()).collect()
    }

    /// Read-only access to the analytical parameters that produced this dataset's scientific metrics.
    pub fn analysis_params(&self) -> &AnalysisParams {
        &self.analysis_params
    }

    /// Heavy-atom count, for `display_defaults_for`.
    pub fn atom_count(&self) -> usize {
        self.complex.as_ref().map_or(0, |c| c.atoms.len())
    }

    /// Presentation tessellation preset currently reflected by `chains[*].draw_surface_mesh`.
    pub fn applied_draw_preset(&self) -> GeodesicPreset {
        self.applied_draw_preset
    }

    /// Presentation surface parameters currently reflected by `chains[*].draw_surface_mesh`.
    pub fn applied_draw_surface(&self) -> &SurfaceParams {
        &self.applied_draw_surface
    }

    /// Whether `culling` still matches this dataset's size-based recommendation (recomputed).
    pub fn is_default_culling(&self) -> bool {
        self.culling == display_defaults_for(self.atom_count()).culling
    }

    /// Resets `culling` to this dataset's size-based recommendation (recomputed).
    pub fn reset_culling(&mut self) {
        self.culling = display_defaults_for(self.atom_count()).culling;
    }

    /// Whether `draw_preset`/`draw_mesh` still match this dataset's size-based recommendation
    /// (recomputed) and the presentation meshing defaults.
    pub fn is_default_draw_mesh(&self) -> bool {
        self.draw_preset == display_defaults_for(self.atom_count()).draw_preset
            && self.draw_mesh == SurfaceParams::display()
    }

    /// Resets `draw_preset`/`draw_mesh` to their defaults. Callers that care whether this
    /// actually changed anything (to decide whether to schedule a remesh) should check
    /// `is_default_draw_mesh` first, as `complex_controls.rs` does.
    pub fn reset_draw_mesh(&mut self) {
        self.draw_preset = display_defaults_for(self.atom_count()).draw_preset;
        self.draw_mesh = SurfaceParams::display();
    }

    /// Identifies this dataset across frames, so a background build's result reaches the dataset
    /// it was started for.
    pub fn instance_id(&self) -> u64 {
        self.draw_instance_id
    }

    /// What an interface build for this dataset needs, owned so a job can take it.
    pub fn interface_build_inputs(&self) -> Result<InterfaceBuildInputs, String> {
        let complex = self.complex.clone().ok_or("No complex structure available for interface computation")?;
        Ok(InterfaceBuildInputs {
            complex,
            draw_chain_meshes: self.draw_chain_meshes(),
            analysis_params: self.analysis_params.clone(),
        })
    }

    /// Installs a finished build: a new interface becomes active; an edit replaces its target. An
    /// edit whose interface was removed meanwhile is added as new instead.
    pub fn install_interface(&mut self, target: InterfaceTarget, interface: InterfaceViewData) {
        match target {
            InterfaceTarget::Edit(idx) if idx < self.interfaces.len() => self.interfaces[idx] = interface,
            _ => {
                self.interfaces.push(interface);
                self.active_interface = Some(self.interfaces.len() - 1);
            }
        }
        self.draw_mesh_gen = self.draw_mesh_gen.wrapping_add(1);
    }

    /// Removes the interface at `idx` and keeps `active_interface` valid.
    pub fn remove_interface(&mut self, idx: usize) {
        if idx >= self.interfaces.len() {
            return;
        }
        self.interfaces.remove(idx);
        self.active_interface = match self.active_interface {
            Some(active) if active == idx => {
                (!self.interfaces.is_empty()).then(|| idx.min(self.interfaces.len() - 1))
            }
            Some(active) if active > idx => Some(active - 1),
            other => other,
        };
        self.draw_mesh_gen = self.draw_mesh_gen.wrapping_add(1);
    }

    /// Removes all computed interface partitions, leaving the bare 3D complex.
    pub fn remove_all_interfaces(&mut self) {
        self.interfaces.clear();
        self.active_interface = None;
        self.draw_mesh_gen = self.draw_mesh_gen.wrapping_add(1);
    }

    /// Schedules a debounced presentation surface remesh after `delay_s` seconds of inactivity.
    pub fn schedule_draw_surface_remesh(&mut self, now: f64, delay_s: f64) {
        self.draw_remesh_due = Some(now + delay_s);
    }

    /// Runs any pending presentation surface remesh whose deadline has arrived, or returns remaining wait seconds.
    pub fn poll_draw_surface_remesh(&mut self, now: f64) -> Option<f64> {
        let due = self.draw_remesh_due?;
        if now >= due {
            self.draw_remesh_due = None;
            self.recompute_draw_surfaces();
            None
        } else {
            Some(due - now)
        }
    }

    /// Recomputes presentation chain surfaces and interface contact envelopes from `draw_preset`
    /// and `draw_mesh`. Analytical metrics, maps, void volumes, and `analysis_params` remain untouched.
    pub fn recompute_draw_surfaces(&mut self) {
        self.draw_remesh_due = None;
        self.applied_draw_preset = self.draw_preset;
        self.applied_draw_surface = self.draw_mesh.clone();
        self.draw_mesh_gen = self.draw_mesh_gen.wrapping_add(1);
        let Some(complex) = &self.complex else { return };
        for (c_idx, chain) in self.chains.iter_mut().enumerate() {
            chain.draw_surface_mesh = build_chain_surface_mesh_with_preset(
                complex,
                ChainIdx(c_idx as u32),
                self.draw_preset,
                &self.draw_mesh,
            );
        }
        let draw_chain_meshes = self.draw_chain_meshes();
        for iface in &mut self.interfaces {
            iface.recompute_draw_envelope(complex, &draw_chain_meshes);
        }
    }

    /// Re-runs analytical flattening and geometry for the active interface using `analysis_params`.
    pub fn recompute_analysis_interface(&mut self, analysis_params: &AnalysisParams) -> Result<(), String> {
        self.sheet_remesh_due = None;
        self.cavity_remesh_due = None;
        self.analysis_params = analysis_params.clone();
        let Some(complex) = &self.complex else { return Ok(()) };
        let Some(active_idx) = self.active_interface else { return Ok(()) };
        let draw_chain_meshes = self.draw_chain_meshes();
        if let Some(iface) = self.interfaces.get_mut(active_idx) {
            iface.recompute_analysis(complex, &draw_chain_meshes, analysis_params)?;
        }
        self.draw_mesh_gen = self.draw_mesh_gen.wrapping_add(1);
        Ok(())
    }

    /// Schedules a debounced interface sheet remesh `delay_s` seconds after `now`.
    pub fn schedule_interface_sheet_remesh(&mut self, now: f64, delay_s: f64) {
        self.sheet_remesh_due = Some(now + delay_s);
    }

    /// Runs any pending interface sheet remesh whose deadline has arrived, or returns remaining wait seconds.
    pub fn poll_interface_sheet_remesh(&mut self, now: f64) -> Option<f64> {
        let due = self.sheet_remesh_due?;
        if now >= due {
            self.sheet_remesh_due = None;
            self.recompute_active_interface_sheet();
            None
        } else {
            Some(due - now)
        }
    }

    /// Recomputes the active interface's 2D/3D sheet mesh from `draw_interface_mesh`.
    pub fn recompute_active_interface_sheet(&mut self) {
        self.sheet_remesh_due = None;
        let Some(complex) = &self.complex else { return };
        let Some(active_idx) = self.active_interface else { return };
        if let Some(iface) = self.interfaces.get_mut(active_idx) {
            iface.draw_geometry.sheet_mesh = build_interface_sheet_mesh(
                complex,
                &iface.map.nodes,
                &iface.map.plane,
                &self.draw_interface_mesh,
            );
            iface.sheet_flat_uv = smorgasprot_core::projection2d::compute_sheet_flat_uv(
                &iface.draw_geometry.sheet_mesh,
                &iface.map.plane,
            );
        }
        self.draw_mesh_gen = self.draw_mesh_gen.wrapping_add(1);
    }

    /// Returns whether `draw_interface_mesh` matches the dataset's `analysis_params`.
    pub fn is_default_draw_interface_mesh(&self) -> bool {
        self.draw_interface_mesh == self.analysis_params.interface_mesh
    }

    /// Resets `draw_interface_mesh` to `analysis_params.interface_mesh` and recomputes the active sheet mesh.
    pub fn reset_draw_interface_mesh(&mut self) {
        if !self.is_default_draw_interface_mesh() {
            self.draw_interface_mesh = self.analysis_params.interface_mesh.clone();
            self.recompute_active_interface_sheet();
        }
    }

    /// Schedules a debounced residue territory contour remesh `delay_s` seconds after `now`.
    pub fn schedule_contour_remesh(&mut self, now: f64, delay_s: f64) {
        self.contour_remesh_due = Some(now + delay_s);
    }

    /// Runs any pending contour remesh whose deadline has arrived, or returns remaining wait seconds.
    pub fn poll_contour_remesh(&mut self, now: f64) -> Option<f64> {
        let due = self.contour_remesh_due?;
        if now >= due {
            self.contour_remesh_due = None;
            self.recompute_active_interface_contours();
            None
        } else {
            Some(due - now)
        }
    }

    /// Whether atoms are spaced by territory size (Dorling-style) in the 2D layout.
    pub fn territory_spacing(&self) -> bool {
        self.analysis_params.relax.space_by_territory
    }

    /// Turns Dorling-style territory spacing on or off (see `RelaxParams::space_by_territory`) and
    /// re-flattens the active interface.
    pub fn set_territory_spacing(&mut self, enabled: bool) {
        self.analysis_params.relax.space_by_territory = enabled;
        self.reflatten_active_interface();
        self.recompute_active_interface_contours();
    }

    /// Re-runs the active interface's 2D layout, spacing territories at the drawn SASA scale
    /// (`draw_contour`) rather than the analysis one, so spacing matches what is drawn.
    fn reflatten_active_interface(&mut self) {
        let mut params = self.analysis_params.clone();
        params.contour = self.draw_contour.clone();
        let Some(complex) = &self.complex else { return };
        let Some(active_idx) = self.active_interface else { return };
        let draw_chain_meshes = self.draw_chain_meshes();
        if let Some(iface) = self.interfaces.get_mut(active_idx) {
            // Only the layout settings differ from the build that already succeeded, and errors
            // come from interface-graph extraction, which does not read them; on the off chance,
            // the previous layout stays.
            let _ = iface.recompute_analysis(complex, &draw_chain_meshes, &params);
        }
        self.draw_mesh_gen = self.draw_mesh_gen.wrapping_add(1);
    }

    /// Recomputes the active interface's residue territory contours from `draw_contour`; with
    /// territory spacing on, the layout is rebuilt first, since spacing follows the SASA scale.
    pub fn recompute_active_interface_contours(&mut self) {
        self.contour_remesh_due = None;
        if self.analysis_params.relax.space_by_territory {
            self.reflatten_active_interface();
        }
        let Some(active_idx) = self.active_interface else { return };
        if let Some(iface) = self.interfaces.get_mut(active_idx) {
            let sheet_ref = (!iface.draw_geometry.sheet_mesh.vertices.is_empty()
                && !iface.draw_geometry.sheet_mesh.triangles.is_empty()
                && iface.sheet_flat_uv.len() == iface.draw_geometry.sheet_mesh.vertices.len())
            .then_some((&iface.draw_geometry.sheet_mesh, iface.sheet_flat_uv.as_slice()));
            compute_territory_contours(
                &mut iface.map.territories,
                &iface.map.nodes,
                &iface.map.plane,
                sheet_ref,
                &self.draw_contour,
            );
        }
    }

    /// The largest SASA scale keeping atoms inside their territories (see
    /// [`auto_sasa_area_scale`]), for the active interface under `draw_contour`.
    pub fn auto_sasa_area_scale(&self) -> Option<f32> {
        let iface = self.active_interface()?;
        Some(auto_sasa_area_scale(&iface.map.territories, &iface.map.nodes, &self.draw_contour))
    }

    /// Returns whether `draw_contour` matches the dataset's `analysis_params`.
    pub fn is_default_draw_contour(&self) -> bool {
        self.draw_contour == self.analysis_params.contour
    }

    /// Resets `draw_contour` to `analysis_params.contour` and recomputes active territory contours.
    pub fn reset_draw_contour(&mut self) {
        if !self.is_default_draw_contour() {
            self.draw_contour = self.analysis_params.contour.clone();
            self.recompute_active_interface_contours();
        }
    }

    /// Schedules a debounced cavity remesh `delay_s` seconds after `now`.
    pub fn schedule_cavity_remesh(&mut self, now: f64, delay_s: f64) {
        self.cavity_remesh_due = Some(now + delay_s);
    }

    /// Runs any pending cavity remesh whose deadline has arrived, or returns remaining wait seconds.
    pub fn poll_cavity_remesh(&mut self, now: f64) -> Option<f64> {
        let due = self.cavity_remesh_due?;
        if now >= due {
            self.cavity_remesh_due = None;
            self.recompute_active_interface_cavities();
            None
        } else {
            Some(due - now)
        }
    }

    /// Recomputes the active interface's probe-accessible cavities from `draw_cavities`.
    pub fn recompute_active_interface_cavities(&mut self) {
        self.cavity_remesh_due = None;
        let Some(complex) = &self.complex else { return };
        let Some(active_idx) = self.active_interface else { return };
        if let Some(iface) = self.interfaces.get_mut(active_idx) {
            iface.draw_geometry.cavities = build_interface_cavities(
                complex,
                &iface.map.nodes,
                &self.analysis_params.geometry,
                &self.draw_cavities,
            );
        }
        self.draw_mesh_gen = self.draw_mesh_gen.wrapping_add(1);
    }

    /// Returns whether `draw_cavities` matches the dataset's `analysis_params`.
    pub fn is_default_draw_cavities(&self) -> bool {
        self.draw_cavities == self.analysis_params.cavities
    }

    /// Resets `draw_cavities` to `analysis_params.cavities` and recomputes the active cavities.
    pub fn reset_draw_cavities(&mut self) {
        if !self.is_default_draw_cavities() {
            self.draw_cavities = self.analysis_params.cavities.clone();
            self.recompute_active_interface_cavities();
        }
    }

    /// Returns the active interface's presentation-level data, if it exists.
    pub fn active_interface(&self) -> Option<&InterfaceViewData> {
        self.active_interface.and_then(|idx| self.interfaces.get(idx))
    }

    /// Returns a mutable reference to the active interface's presentation-level data, if it exists.
    pub fn active_interface_mut(&mut self) -> Option<&mut InterfaceViewData> {
        self.active_interface.and_then(|idx| self.interfaces.get_mut(idx))
    }

    /// Returns the active interface's analytical partition, if it exists.
    pub fn active_partition(&self) -> Option<&InterfacePartition> {
        self.active_interface().map(|i| &i.partition)
    }

    /// Returns a mutable reference to the active interface's analytical partition, if it exists.
    pub fn active_partition_mut(&mut self) -> Option<&mut InterfacePartition> {
        self.active_interface_mut().map(|i| &mut i.partition)
    }

    /// Returns the active interface's analytical map, if it exists.
    pub fn active_map(&self) -> Option<&InterfaceMap> {
        self.active_interface().map(|i| &i.map)
    }

    /// Returns the analytical interface geometry, if it exists.
    pub fn active_draw_geometry(&self) -> Option<&InterfaceGeometry> {
        self.active_interface().map(|i| &i.draw_geometry)
    }

    /// Returns the analytical statistics related to flatteing the active interface, if they exist.
    pub fn active_stats(&self) -> Option<&FlatteningStats> {
        self.active_interface().map(|i| &i.stats)
    }

    /// Returns the node on the interface map corresponding to the global `idx`, if it exists.
    pub fn node(&self, idx: AtomNodeIdx) -> Option<&AtomNode> {
        self.active_interface().and_then(|i| i.map.nodes.get(idx.0 as usize))
    }

    /// Returns the annotated metadata for the atom corresponding to the global `idx`, if it exists.
    pub fn meta(&self, idx: AtomNodeIdx) -> Option<&AtomMeta> {
        self.active_interface().and_then(|i| i.atom_meta.get(idx.0 as usize))
    }

    /// Returns the residue territory of the map corresponding to the global `idx`, if it exists.
    pub fn territory(&self, idx: TerritoryIdx) -> Option<&ResidueTerritory> {
        self.active_interface().and_then(|i| i.map.territories.get(idx.0 as usize))
    }

    /// Finds the active interface node corresponding to `atom`, if it is interfacial.
    pub fn node_by_global_atom(&self, atom: AtomIdx) -> Option<&AtomNode> {
        self.active_interface().and_then(|i| i.map.nodes.iter().find(|n| n.global_atom == atom))
    }

    /// Finds the active interface territory corresponding to `residue`, if it is interfacial.
    pub fn territory_by_global_residue(&self, residue: ResidueIdx) -> Option<&ResidueTerritory> {
        self.active_interface()
            .and_then(|i| i.map.territories.iter().find(|t| t.global_residue == residue))
    }

    /// User-facing name of one interface side.
    pub fn group_name(&self, side: InterfaceSide) -> &str {
        self.active_partition()
            .map_or("Unassigned", |p| p.group_name(side))
    }

    /// Returns which interface side a chain belongs to under the active partition.
    #[inline]
    pub fn chain_side(&self, chain_id: &ChainName) -> InterfaceSide {
        self.active_partition()
            .map_or(InterfaceSide::None, |p| p.chain_side(chain_id.as_str()))
    }

    /// Returns the number of cross-interface contacts in the active interface, or 0 if none is active.
    pub fn cross_contact_count(&self) -> usize {
        self.active_map()
            .map_or(0, |m| m.edges.iter().filter(|e| e.is_cross_interface).count())
    }
}

/// Computes the world-space geometric center of all heavy atoms in `complex`.
fn complex_centroid(complex: &Structure) -> [f32; 3] {
    if complex.atoms.is_empty() {
        return [0.0, 0.0, 0.0];
    }
    let mut sum = [0.0_f64; 3];
    for a in &complex.atoms {
        sum[0] += a.pos_3d[0] as f64;
        sum[1] += a.pos_3d[1] as f64;
        sum[2] += a.pos_3d[2] as f64;
    }
    let n = complex.atoms.len() as f64;
    [(sum[0] / n) as f32, (sum[1] / n) as f32, (sum[2] / n) as f32]
}

/// Collects one Cα position per residue in `residue_range` (residues without Cα are skipped).
fn ca_trace(complex: &Structure, residue_range: (u32, u32)) -> (Vec<[f32; 3]>, Vec<AtomIdx>) {
    let mut positions = Vec::new();
    let mut atoms = Vec::new();
    for res in &complex.residues[residue_range.0 as usize..residue_range.1 as usize] {
        if let Some(a) = complex.atoms[res.atom_range.0 as usize..res.atom_range.1 as usize]
            .iter()
            .find(|a| &a.atom_name == b"CA  ")
        {
            positions.push(a.pos_3d.to_array());
            atoms.push(a.idx);
        }
    }
    (positions, atoms)
}

/// Builds metadata for one atom from the complex.
fn atom_meta(complex: &Structure, node: &AtomNode) -> AtomMeta {
    let atom = &complex.atoms[node.global_atom.0 as usize];
    let res = &complex.residues[atom.residue_idx.0 as usize];
    AtomMeta {
        atom_name: std::str::from_utf8(&atom.atom_name).unwrap_or("?").trim().to_string(),
        atom_serial: atom.atom_serial,
        res_name: std::str::from_utf8(&res.res_name).unwrap_or("UNK").trim().to_string(),
        res_num: res.seq_num,
        chain_id: complex.chain(res.chain_idx).chain_id.clone(),
        element: atom.element,
        vdw_radius_a: atom.vdw_radius_a,
        b_factor: atom.b_factor,
        occupancy: atom.occupancy,
    }
}
