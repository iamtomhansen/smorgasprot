//! UI session state: everything the user can change that is not part of a dataset.
//! Global session state lives here; each workspace tab encapsulates its state in a submodule.

pub mod cartography;
pub mod garnish;
pub mod presentation;
pub mod slice;
mod tween;
pub mod view_params;

pub use crate::style::{
    AtomSizeMode, BFactorMode, ChainColorLens, ChannelPreset, ColorLens, EdgeColorLens, EdgeWidthLens, LabelBuilder,
    LabelColorLens, LabelValueChannel, NodeStrokeColorLens, ResidueNameStyle, ScalarMetric, TerritoryColorLens, TerritoryStrokeLens,
    VisualChannel,
};
pub use cartography::{
    AtomLayerStyle, CartographyViewSettings, EdgeLayerStyle, SIDE_PAINT_ORDER, SheetColorMode, TerritoryLayerStyle,
};
pub use garnish::{
    BallStickParams, BallStickRepStyle, CartoonParams, CartoonRepStyle, GarnishViewSettings, RibbonRepStyle,
    SphereRepStyle, SurfaceRepStyle,
};
pub use presentation::{
    AlphaChannels, BallStickQuality, BallStickScope, BondColorMode, BorderStyle, CartoonQuality, DEFAULT_BORDER_COLOR,
    MeshShading, PresentationCaps, PresentationStyle, RibbonStyle, SphereQuality, SurfaceCulling, WireframeStyle,
};
pub use slice::{BoundaryLayerStyle, InterfaceDisplayMode, SliceViewSettings};
pub use tween::Tween;
pub use view_params::{
    AtomDrawParams, ConfigParams, ExplodeParams, GridParams, HighlightParams, LensParams, MorphParams, NavigationParams,
    OpacityParams, RenderBackend, RenderingSettings, StatusParams, TransparencyMode, ViewParams,
};

use crate::camera::CameraState;
use crate::console::Console;
use crate::style::Palette;
use serde::{Deserialize, Serialize};
use smorgasprot_core::structure::{AtomIdx, ChainIdx, ResidueIdx};

/// A closed set of labelled options, rendered by `panels::widgets::choice_combo`.
pub trait Choice: Copy + PartialEq + 'static {
    /// Every option in display order.
    const ALL: &'static [Self];
    /// Human-readable label for menus.
    fn label(self) -> &'static str;
}

/// Top-level workspace tab (Blender-style).
#[derive(Serialize, Deserialize, Copy, Clone, Debug, PartialEq, Eq)]
pub enum WorkspaceTab {
    /// Slicing structures into pairwise interfaces.
    Slice,
    /// Unwrapped 2D/3D interface cartography ("Sandwich" workspace).
    Cartography,
    /// Molecular presentation & styling studio ("Garnish" workspace).
    Garnish,
}

/// Visibility toggles for collapsible side/bottom panels and floating windows.
#[derive(Clone, Debug)]
pub struct PanelVisibility {
    pub left_controls: bool,
    pub right_inspector: bool,
    pub status_bar: bool,
    pub preferences: bool,
    pub console: bool,
    pub about: bool,
}

impl Default for PanelVisibility {
    fn default() -> Self {
        Self {
            left_controls: true,
            right_inspector: true,
            status_bar: true,
            preferences: false,
            console: false,
            about: false,
        }
    }
}

/// Complete per-session UI state, owned by the app and shared by panels and viewport.
#[derive(Clone, Debug)]
pub struct UiState {
    pub active_tab: WorkspaceTab,
    pub dark_mode: bool,
    pub panels: PanelVisibility,
    pub slice: SliceViewSettings,
    pub cartography: CartographyViewSettings,
    pub garnish: GarnishViewSettings,
    pub selection: Selection,
    pub view_params: ViewParams,
    pub palette: Palette,
    /// Messages from handlers and panels; the status bar shows the newest.
    pub console: Console,
    pub dialogs: Dialogs,
    /// This frame is drawn for a transparent PNG capture, so the viewport has no background.
    pub transparent_capture: bool,
}

/// Modal-style dialogs; each is `Some` with its in-progress input while open.
#[derive(Clone, Debug, Default)]
pub struct Dialogs {
    /// Text typed into the Fetch from PDB dialog.
    pub fetch_pdb: Option<String>,
    /// The quit confirmation is showing.
    pub confirm_quit: bool,
    /// The user confirmed quitting, so the window's close request goes through.
    pub quit_confirmed: bool,
}

impl Default for UiState {
    fn default() -> Self {
        Self {
            active_tab: WorkspaceTab::Slice,
            dark_mode: true,
            panels: PanelVisibility::default(),
            slice: SliceViewSettings::default(),
            cartography: CartographyViewSettings::default(),
            garnish: GarnishViewSettings::default(),
            selection: Selection::default(),
            view_params: ViewParams::default(),
            palette: Palette::load_default(),
            console: Console::default(),
            dialogs: Dialogs::default(),
            transparent_capture: false,
        }
    }
}

impl UiState {
    /// What fills the viewport behind the scene: its background colour, or nothing while capturing
    /// a transparent PNG. Colours derived from the background keep using the palette's.
    pub fn backdrop(&self) -> egui::Color32 {
        if self.transparent_capture { egui::Color32::TRANSPARENT } else { self.palette.chrome.viewport_bg }
    }

    /// Camera of the currently active workspace tab.
    pub fn active_camera(&self) -> &CameraState {
        match self.active_tab {
            WorkspaceTab::Slice => &self.slice.camera,
            WorkspaceTab::Cartography => &self.cartography.camera,
            WorkspaceTab::Garnish => {
                if self.garnish.sync_with_slice {
                    &self.slice.camera
                } else {
                    &self.garnish.camera
                }
            }
        }
    }

    /// Mutable camera of the currently active workspace tab.
    pub fn active_camera_mut(&mut self) -> &mut CameraState {
        match self.active_tab {
            WorkspaceTab::Slice => &mut self.slice.camera,
            WorkspaceTab::Cartography => &mut self.cartography.camera,
            WorkspaceTab::Garnish => {
                if self.garnish.sync_with_slice {
                    &mut self.slice.camera
                } else {
                    &mut self.garnish.camera
                }
            }
        }
    }

    /// Switches to `tab`, snapping any in-flight animations on the outgoing tab so hidden tabs never tick.
    pub fn switch_tab(&mut self, tab: WorkspaceTab) {
        if self.active_tab != tab {
            match self.active_tab {
                WorkspaceTab::Slice => self.slice.finish_animations(),
                WorkspaceTab::Cartography => self.cartography.finish_animations(),
                WorkspaceTab::Garnish => self.garnish.finish_animations(),
            }
            self.active_tab = tab;
        }
    }

    /// Advances animations on the active workspace tab; returns `true` if a repaint is needed.
    pub fn step_animations(&mut self, dt: f32) -> bool {
        let rate = self.view_params.navigation.animation_rate_per_s;
        match self.active_tab {
            WorkspaceTab::Slice => self.slice.step_animations(dt, rate),
            WorkspaceTab::Cartography => self.cartography.step_animations(dt, rate),
            WorkspaceTab::Garnish => self.garnish.step_animations(dt, rate),
        }
    }
}

/// Hover and active selection shared across all workspace tabs (canonical complex indices).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Selection {
    pub hovered_atom: Option<AtomIdx>,
    pub selected_atom: Option<AtomIdx>,
    pub selected_residue: Option<ResidueIdx>,
    pub selected_chain: Option<ChainIdx>,
    /// The chain surface mesh under the pointer in Slice.
    pub hovered_chain: Option<ChainIdx>,
    /// The selected Sandwich contact, as its endpoints' global atoms ([`Self::edge_key`] order).
    /// Every edge between them counts as selected, since a pair can touch in several ways.
    pub selected_edge: Option<(AtomIdx, AtomIdx)>,
    /// The Sandwich contact under the pointer, keyed like [`Self::selected_edge`].
    pub hovered_edge: Option<(AtomIdx, AtomIdx)>,
    /// The residue whose territory (or atom) is under the pointer in Sandwich.
    pub hovered_residue: Option<ResidueIdx>,
    /// Index into `CavityAnalysis::cavities` for the cavity mesh under the pointer in Slice.
    pub hovered_cavity: Option<usize>,
    /// Index into `CavityAnalysis::cavities` for the selected cavity mesh in Slice.
    pub selected_cavity: Option<usize>,
}

impl Selection {
    pub fn clear(&mut self) {
        *self = Self::default();
    }

    /// Forgets what is under the pointer.
    pub fn clear_hover(&mut self) {
        (
            self.hovered_atom,
            self.hovered_residue,
            self.hovered_edge,
            self.hovered_cavity,
            self.hovered_chain,
        ) = (None, None, None, None, None);
    }

    /// The endpoints of an edge, lower atom first, as [`Self::selected_edge`] stores them.
    pub fn edge_key(a: AtomIdx, b: AtomIdx) -> (AtomIdx, AtomIdx) {
        if a.0 <= b.0 { (a, b) } else { (b, a) }
    }

    pub fn is_edge_selected(&self, a: AtomIdx, b: AtomIdx) -> bool {
        self.selected_edge == Some(Self::edge_key(a, b))
    }

    pub fn is_edge_hovered(&self, a: AtomIdx, b: AtomIdx) -> bool {
        self.hovered_edge == Some(Self::edge_key(a, b))
    }

    /// Whether `atom` is an endpoint of the selected edge.
    pub fn is_edge_endpoint(&self, atom: AtomIdx) -> bool {
        self.selected_edge.is_some_and(|(a, b)| a == atom || b == atom)
    }

    /// Whether `atom` is an endpoint of the hovered edge.
    pub fn is_hovered_edge_endpoint(&self, atom: AtomIdx) -> bool {
        self.hovered_edge.is_some_and(|(a, b)| a == atom || b == atom)
    }
}
