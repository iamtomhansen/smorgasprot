//! Tunable display and navigation parameter groups (app-side counterpart of core `AnalysisParams`).
//! Feature-scoped groups keep domain tunables separate from unrelated rendering settings.

use super::Choice;
use egui::Color32;
use serde::{Deserialize, Serialize};
use smorgasprot_core::{param_choice, param_group};
use smorgasprot_core::params::ParamGroup;

/// Preferred rendering backend.
#[derive(Serialize, Deserialize, Copy, Clone, Debug, Default, PartialEq, Eq)]
pub enum RenderBackend {
    /// `wgpu` with GPU surfaces, except on an OpenGL/WebGL2 adapter, where surfaces use the CPU path.
    #[default]
    Auto,
    /// `wgpu` on its default adapter, GPU surfaces forced.
    Wgpu,
    /// `wgpu` restricted to OpenGL (WebGL2 on web), GPU surfaces forced.
    WgpuGl,
    /// CPU `DrawList` surfaces; native builds start eframe's Glow renderer.
    #[serde(alias = "Glow")]
    Cpu,
}

impl RenderBackend {
    /// Whether switching from `startup` to `self` needs a restart (a reload on web).
    pub fn needs_restart_from(self, startup: Self) -> bool {
        let gl_only = |b| b == Self::WgpuGl;
        let glow = |b| cfg!(not(target_arch = "wasm32")) && b == Self::Cpu;
        gl_only(self) != gl_only(startup) || glow(self) != glow(startup)
    }

    /// Value of the web build's `?backend=` startup parameter (web config is not persisted).
    pub fn url_key(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Wgpu => "wgpu",
            Self::WgpuGl => "webgl2",
            Self::Cpu => "cpu",
        }
    }

    pub fn from_url_key(key: &str) -> Option<Self> {
        Self::ALL.iter().copied().find(|b| b.url_key() == key)
    }
}

impl Choice for RenderBackend {
    // macOS builds of wgpu carry no OpenGL backend.
    #[cfg(not(target_vendor = "apple"))]
    const ALL: &'static [Self] = &[Self::Auto, Self::Wgpu, Self::WgpuGl, Self::Cpu];
    #[cfg(target_vendor = "apple")]
    const ALL: &'static [Self] = &[Self::Auto, Self::Wgpu, Self::Cpu];

    #[cfg(target_arch = "wasm32")]
    fn label(self) -> &'static str {
        match self {
            Self::Auto => "Auto",
            Self::Wgpu => "wgpu (WebGPU, else WebGL2)",
            Self::WgpuGl => "wgpu on WebGL2",
            Self::Cpu => "CPU surfaces",
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn label(self) -> &'static str {
        match self {
            Self::Auto => "Auto",
            Self::Wgpu => "wgpu",
            Self::WgpuGl => "wgpu on OpenGL",
            Self::Cpu => "Glow (CPU surfaces)",
        }
    }
}

/// How `wgpu` resolves overlapping translucent surfaces (`alpha < 1`).
#[derive(Serialize, Deserialize, Copy, Clone, Debug, Default, PartialEq, Eq)]
pub enum TransparencyMode {
    /// Weighted Blended Order-Independent Transparency (1 pass, zero snapping).
    #[default]
    Wboit,
    /// Multi-layer front-to-back depth peeling (exact layering, higher pass count).
    DepthPeeling,
    /// Legacy per-object centroid depth sorting (kept for A/B comparison).
    CentroidSorted,
}

impl Choice for TransparencyMode {
    const ALL: &'static [Self] = &[Self::Wboit, Self::DepthPeeling, Self::CentroidSorted];

    fn label(self) -> &'static str {
        match self {
            Self::Wboit => "WBOIT (1-pass OIT)",
            Self::DepthPeeling => "Depth peeling (exact layers)",
            Self::CentroidSorted => "Centroid sorted (legacy)",
        }
    }
}

/// App-wide graphics backend, transparency, and MSAA settings.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq, Eq)]
#[serde(default)]
pub struct RenderingSettings {
    /// Graphics backend preference.
    pub backend: RenderBackend,
    /// Viewport MSAA sample count applied at window startup (`1`, `2`, `4`, `8`).
    pub multisampling: u16,
    /// Translucent surface compositing strategy on `wgpu`.
    pub transparency: TransparencyMode,
    /// Number of front-to-back depth peels when `transparency == TransparencyMode::DepthPeeling`.
    pub depth_peel_layers: u8,
}

impl Default for RenderingSettings {
    fn default() -> Self {
        Self {
            backend: RenderBackend::Auto,
            multisampling: 4,
            transparency: TransparencyMode::Wboit,
            depth_peel_layers: 4,
        }
    }
}

/// Default viewport background color (light mode).
pub fn default_viewport_bg() -> Color32 {
    Color32::from_rgb(248, 250, 252)
}

/// Default viewport background color (dark mode).
pub fn default_dark_viewport_bg() -> Color32 {
    Color32::from_rgb(15, 23, 42)
}

/// Default slate color for the tangent-plane reference grid.
pub fn default_grid_color() -> Color32 {
    Color32::from_rgb(100, 116, 139)
}

/// Default colour of hover and selection outlines and the selection tint.
pub fn default_highlight_color() -> Color32 {
    Color32::from_rgb(74, 188, 238)
}

/// All app-side parameter groups; saved in config files.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
#[serde(default)]
pub struct ViewParams {
    pub explode: ExplodeParams,
    pub morph: MorphParams,
    pub grid: GridParams,
    pub overlays: OverlayParams,
    pub theme: ThemeParams,
    pub viewport_bg: Color32,
    pub dark_viewport_bg: Color32,
    pub grid_color: Color32,
    pub highlight: HighlightParams,
    /// Hover and selection outlines, and the tint of selected fills.
    pub highlight_color: Color32,
    pub opacity: OpacityParams,
    pub atom_draw: AtomDrawParams,
    pub lenses: LensParams,
    pub navigation: NavigationParams,
    pub status: StatusParams,
    pub config: ConfigParams,
}

impl Default for ViewParams {
    fn default() -> Self {
        Self {
            explode: ExplodeParams::default(),
            morph: MorphParams::default(),
            grid: GridParams::default(),
            overlays: OverlayParams::default(),
            theme: ThemeParams::default(),
            viewport_bg: default_viewport_bg(),
            dark_viewport_bg: default_dark_viewport_bg(),
            grid_color: default_grid_color(),
            highlight: HighlightParams::default(),
            highlight_color: default_highlight_color(),
            opacity: OpacityParams::default(),
            atom_draw: AtomDrawParams::default(),
            lenses: LensParams::default(),
            navigation: NavigationParams::default(),
            status: StatusParams::default(),
            config: ConfigParams::default(),
        }
    }
}

impl ViewParams {
    /// All groups in display order, for generic editors.
    pub fn groups_mut(&mut self) -> [&mut dyn ParamGroup; 12] {
        [
            &mut self.theme,
            &mut self.explode,
            &mut self.morph,
            &mut self.grid,
            &mut self.overlays,
            &mut self.highlight,
            &mut self.opacity,
            &mut self.atom_draw,
            &mut self.lenses,
            &mut self.navigation,
            &mut self.status,
            &mut self.config,
        ]
    }
}

param_group! {
    /// Controls for 3D interface sandwich separation and complex-wide subunit explosion.
    pub struct ExplodeParams("explode", "Complex Explode") {
        /// Separation between the two groups at full interface explode (Å).
        max_explode_a: f32 = 24.0, 0.0..=100.0, "Max interface explode distance", "Å";
        /// Multiplier applied to complex-wide subunit explode vectors at full separation.
        complex_explode_scale: f32 = 1.0, 0.1..=4.0, "Complex explode scale", "×";
    }
}

param_group! {
    /// Geometry and visibility parameters for 3D-to-2D flattening and open-sandwich hinging.
    pub struct MorphParams("morph", "Interface Morph & Sandwich") {
        /// Offset along ±n keeping the two flat sheets from z-fighting (Å).
        sheet_offset_a: f32 = 0.08, 0.0..=2.0, "Dual-sheet z-offset", "Å";
        /// Half-length of the drawn open-book hinge line (Å).
        hinge_half_len_a: f32 = 28.0, 0.0..=100.0, "Hinge line half-length", "Å";
        /// Group B opacity below which opening the sandwich raises it so both sides are visible.
        open_sandwich_min_b_alpha: f32 = 0.85, 0.0..=1.0, "Open-sandwich min Group B alpha", "";
    }
}

param_group! {
    /// Dimensions and appearance of the tangent-plane reference grid.
    pub struct GridParams("grid", "Reference Grid") {
        /// Draw the tangent-plane reference grid.
        show: bool = true, "Show grid";
        /// Extra margin drawn beyond the furthest visible atom along each axis (Å).
        grid_margin_a: f32 = 10.0, 0.0..=100.0, "Reference grid margin", "Å";
        /// Reference grid spacing (Å).
        grid_step_a: f32 = 5.0, 1.0..=50.0, "Reference grid spacing", "Å";
        /// Opacity of the tangent-plane reference grid (`0` hides the grid).
        alpha: f32 = 0.28, 0.0..=1.0, "Reference grid alpha", "";
    }
}

param_choice! {
    /// Whether the app uses its dark theme.
    pub enum DarkMode {
        /// Light during a typical working day (9 am to 5 pm local time), dark otherwise; decided
        /// when the app starts.
        Auto("auto", "Auto"),
        /// Always dark.
        On("on", "On"),
        /// Always light.
        Off("off", "Off"),
    }
}

param_group! {
    /// The app's light or dark theme.
    pub struct ThemeParams("theme", "Dark Mode") {
        /// Theme chosen at startup; the View menu can still flip it for the session.
        mode: DarkMode = DarkMode::Auto, "Dark mode";
    }
}

impl DarkMode {
    /// Whether to start dark. `Auto` reads the local clock; dark if the time is unavailable.
    pub fn resolve(self) -> bool {
        match self {
            Self::Auto => crate::platform::clock::now().is_none_or(|t| !(9..17).contains(&t.hour)),
            Self::On => true,
            Self::Off => false,
        }
    }
}

impl GridParams {
    /// Spacing (Å) between grid lines, floored so the grid never gets absurdly dense.
    pub fn step_a(&self) -> f32 {
        self.grid_step_a.max(0.5)
    }

    /// Whether the grid draws at all: shown and non-transparent.
    pub fn visible(&self) -> bool {
        self.show && self.alpha > 0.004
    }
}

param_group! {
    /// Outlines around hovered and selected items, and the tint of selected fills (Sandwich).
    pub struct HighlightParams("highlight", "Highlights") {
        /// Outline width around the hovered atom (px).
        hover_width_px: f32 = 1.5, 0.5..=6.0, "Hover outline width", "px";
        /// Outline width around a selected atom, contact or territory (px).
        selection_width_px: f32 = 2.5, 0.5..=8.0, "Selection outline width", "px";
        /// How far a selected item's colour moves toward the highlight colour.
        selection_tint: f32 = 0.35, 0.0..=1.0, "Selection tint", "";
    }
}

param_group! {
    /// On-screen aids drawn over the viewport.
    pub struct OverlayParams("overlays", "Viewport Overlays") {
        /// Draw the orientation gizmo (axes and roll ring) in the corner.
        show_orientation: bool = true, "Show orientation";
        /// Draw the scale reference: a 1 Å² square in Sandwich, a one-grid-step bar elsewhere.
        show_scale_bar: bool = true, "Show scale bar";
    }
}

param_group! {
    /// Opacity cutoffs and dimming scales for scene layers.
    pub struct OpacityParams("opacity", "Layer Visibility & Opacity") {
        /// Layers at or below this opacity are not drawn.
        min_draw_alpha: f32 = 0.02, 0.0..=0.5, "Draw opacity cutoff", "";
        /// Sides at or below this opacity are ghosted: no picking, springs, or arcs.
        min_interactive_alpha: f32 = 0.05, 0.0..=0.5, "Interactive opacity cutoff", "";
        /// Opacity multiplier for unassigned chains in the Complex tab.
        unassigned_alpha_scale: f32 = 0.45, 0.0..=1.0, "Unassigned chain opacity scale", "";
    }
}

param_group! {
    /// Screen-space sizing of atom discs, 3D spheres, backbone ribbons, and mesh wireframes.
    pub struct AtomDrawParams("atom_draw", "Atom, Ribbon & Mesh Sizing") {
        /// Smallest drawn atom radius (px).
        min_atom_radius_px: f32 = 3.5, 0.5..=20.0, "Min atom radius", "px";
        /// Atom base radius as a fraction of zoom (px per Å).
        atom_radius_per_zoom: f32 = 0.28, 0.05..=1.0, "Atom radius zoom scale", "";
        /// 3D complex Cα cartoon ribbon thickness as a fraction of zoom (px per Å).
        complex_cartoon_width_per_zoom: f32 = 0.28, 0.05..=1.5, "3D cartoon width zoom scale", "";
        /// Minimum 3D complex Cα cartoon ribbon thickness (px).
        min_complex_cartoon_width_px: f32 = 3.0, 0.5..=15.0, "Min 3D cartoon width", "px";
        /// 3D complex atom sphere radius as a fraction of (vdW radius × zoom).
        complex_sphere_radius_per_zoom: f32 = 0.35, 0.05..=1.5, "3D sphere radius zoom scale", "";
        /// Wireframe edge stroke width on 3D interface boundary meshes (px).
        boundary_wireframe_width_px: f32 = 0.55, 0.0..=4.0, "3D boundary wireframe width", "px";
    }
}

param_group! {
    /// Thresholds and continuous normalization ranges for visual-channel lenses.
    pub struct LensParams("lenses", "Color & Sizing Lens Ranges") {
        /// Aliphatic score at or above which the Chemistry lens colors an atom aliphatic.
        aliphatic_threshold: f32 = 0.75, 0.0..=1.0, "Aliphatic cutoff", "";
        /// Overlap above which the Interactions lens colors an atom as clashing (Å).
        clash_threshold_a: f32 = 0.05, 0.0..=1.0, "Clash overlap threshold", "Å";
        /// B-factor upper bound of the "rigid" bin (Å²).
        bfactor_rigid_max_a2: f32 = 30.0, 0.0..=200.0, "Rigid B-factor max", "Å²";
        /// B-factor upper bound of the "ordered" bin (Å²).
        bfactor_ordered_max_a2: f32 = 50.0, 0.0..=200.0, "Ordered B-factor max", "Å²";
        /// B-factor upper bound of the "flexible" bin (Å²); above is "labile".
        bfactor_flexible_max_a2: f32 = 70.0, 0.0..=200.0, "Flexible B-factor max", "Å²";
        /// pLDDT lower bound of the "very high" bin.
        plddt_very_high_min: f32 = 90.0, 0.0..=100.0, "Very high pLDDT min", "";
        /// pLDDT lower bound of the "confident" bin.
        plddt_confident_min: f32 = 70.0, 0.0..=100.0, "Confident pLDDT min", "";
        /// pLDDT lower bound of the "low" bin; below is "very low".
        plddt_low_min: f32 = 50.0, 0.0..=100.0, "Low pLDDT min", "";
        /// Atom buried ΔSASA that saturates the continuous atom color/size range (Å²).
        atom_buried_sasa_max_a2: f32 = 25.0, 1.0..=100.0, "Atom buried ΔSASA saturation", "Å²";
        /// Residue buried ΔSASA that saturates the continuous territory color/border range (Å²).
        territory_buried_sasa_max_a2: f32 = 90.0, 10.0..=300.0, "Territory buried ΔSASA saturation", "Å²";
        /// Steric clash overlap that saturates the continuous clash severity colormap/width (Å).
        clash_severity_max_a: f32 = 0.60, 0.1..=2.0, "Severe clash saturation", "Å";
        /// Signed 2D metric strain magnitude that saturates the edge strain colormap/width (Å).
        edge_strain_max_a: f32 = 1.20, 0.1..=5.0, "2D edge strain saturation", "Å";
        /// Minimum 3D contact distance for edge distance/proximity scaling (Å).
        edge_dist_min_a: f32 = 2.30, 1.0..=4.0, "Edge contact min distance", "Å";
        /// Maximum 3D contact distance for edge distance/proximity scaling (Å).
        edge_dist_max_a: f32 = 4.50, 2.5..=8.0, "Edge contact max distance", "Å";
    }
}

param_group! {
    /// Camera and pointer behavior.
    pub struct NavigationParams("navigation", "Navigation") {
        /// Free 3D trackball-style camera (re-orients internal up axis to the viewport on drag release).
        free_camera: bool = false, "Free 3D camera";
        /// Orbit speed (radians per dragged pixel).
        orbit_rad_per_px: f32 = 0.008, 0.001..=0.05, "Orbit speed", "rad/px";
        /// Zoom speed per scrolled point (exponential).
        zoom_per_scroll: f32 = 0.002, 0.0002..=0.02, "Scroll zoom speed", "";
        /// Zoom after a camera reset (px per Å).
        default_zoom: f32 = 14.5, 1.0..=100.0, "Default zoom", "px/Å";
        /// Smallest allowed zoom (px per Å).
        min_zoom: f32 = 1.0, 0.25..=50.0, "Min zoom", "px/Å";
        /// Largest allowed zoom (px per Å).
        max_zoom: f32 = 75.0, 10.0..=500.0, "Max zoom", "px/Å";
        /// Pointer distance for hovering an atom (px).
        pick_radius_px: f32 = 14.0, 2.0..=50.0, "Hover pick radius", "px";
        /// Flatten amount above which left-drag pans instead of orbiting.
        flat_pan_threshold: f32 = 0.92, 0.0..=1.0, "2D pan mode threshold", "";
        /// Slider animation easing rate (1/s); higher is snappier.
        animation_rate_per_s: f32 = 12.0, 1.0..=60.0, "Animation easing rate", "1/s";
    }
}

param_group! {
    /// Status bar notification display duration (`0` = persist until dismissed).
    pub struct StatusParams("status", "Status Bar Notifications") {
        /// How long status messages stay visible before auto-hiding (0 = until dismissed).
        lifetime_s: f32 = 6.0, 0.0..=60.0, "Message lifetime (0 = until dismissed)", "s";
    }
}

param_group! {
    /// App-wide config hot-reload polling cadence (`0` = disabled).
    pub struct ConfigParams("config", "Config & Hot-Reload") {
        /// How often to check the config file mtime for external edits (0 = off).
        poll_interval_s: f32 = 0.5, 0.0..=10.0, "Config poll interval (0 = off)", "s";
    }
}
