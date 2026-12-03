//! Reusable color-lens, representation, and interface-boundary legends for inspector panels.

use crate::ui::kit::widgets::legend_swatch;
use crate::dataset::ViewerDataset;
use crate::state::{
    BFactorMode, ChainColorLens, ColorLens, GarnishViewSettings, InterfaceDisplayMode, LensParams,
    SliceViewSettings,
};
use crate::style::{Palette, lenses};
use egui::{Color32, RichText, Ui};
use smorgasprot_core::InterfaceSide;

/// Renders a color swatch list for a single [`ColorLens`].
#[allow(clippy::too_many_arguments)]
pub fn render_lens_legend(
    ui: &mut Ui,
    ds: &ViewerDataset,
    heading: Option<&str>,
    lens: ColorLens,
    fixed_color: Color32,
    bfactor_mode: BFactorMode,
    params: &LensParams,
    pal: &Palette,
) {
    if let Some(title) = heading {
        ui.label(RichText::new(title).strong());
    }
    if lens == ColorLens::ChainIndex && !ds.chains.is_empty() {
        for (i, ch) in ds.chains.iter().enumerate() {
            legend_swatch(ui, pal.categorical(i), &format!("Chain {}", ch.chain_id));
        }
        return;
    }
    let a = ds.group_name(InterfaceSide::SideA);
    let b = ds.group_name(InterfaceSide::SideB);
    for (color, label) in lenses::legend(lens, fixed_color, bfactor_mode, a, b, params, pal) {
        legend_swatch(ui, color, &label);
    }
}

/// Renders legends for visible molecular representations (`surface`, `ribbon`, `cartoon`, `ball_stick`, `spheres`).
/// Returns `true` if at least one legend was drawn.
#[allow(clippy::too_many_arguments)]
pub fn render_representation_legends(
    ui: &mut Ui,
    ds: &ViewerDataset,
    g: &GarnishViewSettings,
    pal: &Palette,
    show_surface: bool,
    show_ribbon: bool,
    show_cartoon: bool,
    show_ball_stick: bool,
    show_spheres: bool,
    spheres_heading: &str,
) -> bool {
    let params = &pal.thresholds;
    let mut any = false;
    if show_surface && g.surface.color.lens != ChainColorLens::Off {
        any = true;
        render_lens_legend(
            ui,
            ds,
            Some("Surface mesh"),
            g.surface.color.lens.to_color_lens(),
            g.surface.color.fixed,
            g.bfactor_mode,
            params,
            pal,
        );
    }
    if show_ribbon && g.ribbon.color.lens != ChainColorLens::Off {
        any = true;
        render_lens_legend(
            ui,
            ds,
            Some("Ribbon"),
            g.ribbon.color.lens.to_color_lens(),
            g.ribbon.color.fixed,
            g.bfactor_mode,
            params,
            pal,
        );
    }
    if show_cartoon && g.cartoon.color.lens != ChainColorLens::Off {
        any = true;
        render_lens_legend(
            ui,
            ds,
            Some("Cartoon (DSSP)"),
            g.cartoon.color.lens.to_color_lens(),
            g.cartoon.color.fixed,
            g.bfactor_mode,
            params,
            pal,
        );
    }
    if show_ball_stick && g.ball_stick.atom_color.lens != ColorLens::Off {
        any = true;
        render_lens_legend(
            ui,
            ds,
            Some("Ball-and-stick"),
            g.ball_stick.atom_color.lens,
            g.ball_stick.atom_color.fixed,
            g.bfactor_mode,
            params,
            pal,
        );
    }
    if show_spheres && g.spheres.fill.lens != ColorLens::Off {
        any = true;
        render_lens_legend(
            ui,
            ds,
            Some(spheres_heading),
            g.spheres.fill.lens,
            g.spheres.fill.fixed,
            g.bfactor_mode,
            params,
            pal,
        );
    }
    any
}

/// Renders legends for visible interface spheres and boundary layers (sheet, envelope, voids, cavities).
pub fn render_interface_legend(
    ui: &mut Ui,
    ds: &ViewerDataset,
    cx: &SliceViewSettings,
    bfactor_mode: BFactorMode,
    params: &LensParams,
    pal: &Palette,
) -> bool {
    let mut any = false;
    if cx.interface_spheres_visible && cx.interface_spheres.fill.lens != ColorLens::Off {
        any = true;
        render_lens_legend(
            ui,
            ds,
            Some("Interface spheres"),
            cx.interface_spheres.fill.lens,
            cx.interface_spheres.fill.fixed,
            bfactor_mode,
            params,
            pal,
        );
    }
    if ds.active_interface().is_some() && cx.boundary_layers().iter().any(|(_, b)| b.visible) {
        any = true;
        ui.label(RichText::new("Interface boundary").strong());
        for (mode, layer) in cx.boundary_layers() {
            if !layer.visible {
                continue;
            }
            match mode {
                InterfaceDisplayMode::SmoothedSdf => legend_swatch(ui, pal.sides.sheet, "Smoothed separator sheet"),
                InterfaceDisplayMode::ContactEnvelope => {
                    legend_swatch(
                        ui,
                        pal.sides.envelope_a,
                        &format!("{} envelope", ds.group_name(InterfaceSide::SideA)),
                    );
                    legend_swatch(
                        ui,
                        pal.sides.envelope_b,
                        &format!("{} envelope", ds.group_name(InterfaceSide::SideB)),
                    );
                }
                InterfaceDisplayMode::NegativeSpace => legend_swatch(ui, pal.sides.void, "Sub-solvent void"),
                InterfaceDisplayMode::CavitiesBuried => {
                    legend_swatch(ui, pal.sides.cavity_buried, "Buried probe cavity")
                }
                InterfaceDisplayMode::CavitiesChannel => {
                    legend_swatch(ui, pal.sides.cavity_channel, "Solvent-connected channel")
                }
            }
        }
    }
    any
}
