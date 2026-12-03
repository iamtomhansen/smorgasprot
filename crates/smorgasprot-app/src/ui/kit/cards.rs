//! Selection detail cards (residue, atom, contact, contact lists) and interface diagnostics
//! for the right-hand inspector panel.

use crate::ui::kit::widgets::section;
use crate::dataset::ViewerDataset;
use crate::state::{BFactorMode, UiState};
use crate::style::{ChromePalette, ContactPalette, InterfaceSidePalette, lenses};
use egui::{RichText, Ui};
use smorgasprot_core::interface::territory_area_fit;
use smorgasprot_core::structure::AtomIdx;
use smorgasprot_core::{AtomInteraction, AtomNode, EdgeKind, InterfaceEdge, ResidueTerritory};

/// Standard selection detail cards (contact, residue, atom, contact lists) and interface diagnostics.
pub fn show_selection_and_diagnostics(ui: &mut Ui, ds: &ViewerDataset, state: &UiState, bfactor_mode: BFactorMode) {
    let pal = &state.palette;
    let hovered = state
        .selection
        .hovered_atom
        .or(state.selection.selected_atom)
        .and_then(|g| ds.node_by_global_atom(g));
    let territory = state
        .selection
        .selected_residue
        .and_then(|r| ds.territory_by_global_residue(r))
        .or_else(|| hovered.and_then(|n| ds.territory(n.territory)));

    if let Some((a, b)) = state.selection.selected_edge {
        section(ui, "Selected Contact", |ui| contact_card(ui, ds, a, b, &pal.contacts));
    }

    section(ui, "Selected Residue / Atom", |ui| match territory {
        Some(terr) => {
            residue_card(ui, ds, terr, &pal.sides, &pal.chrome);
            if let Some(node) = hovered {
                ui.separator();
                atom_card(ui, ds, node, bfactor_mode);
            }
            ui.separator();
            contacts_list(ui, ds, terr, &pal.contacts);
        }
        None => {
            ui.label("Hover or click any atom, contact or residue territory to inspect.");
        }
    });

    section(ui, "Interface Metrics & Diagnostics", |ui| diagnostics(ui, ds, &pal.sides));
}

pub fn residue_card(
    ui: &mut Ui,
    ds: &ViewerDataset,
    terr: &ResidueTerritory,
    sides: &InterfaceSidePalette,
    chrome: &ChromePalette,
) {
    ui.horizontal(|ui| {
        ui.label(RichText::new(&terr.label_top).strong().size(15.0));
        ui.label(RichText::new(format!("({})", ds.group_name(terr.side))).color(sides.side_light(terr.side)));
    });
    ui.label(format!(
        "Chain {} • {} • {} interfacial atoms",
        terr.chain_id,
        terr.label_bottom,
        terr.member_atoms.len()
    ));
    ui.label(format!("Buried ΔSASA: {:.1} Å²", terr.buried_sasa_a2));
    if terr.unsatisfied_polar_buried_sasa_a2 > 0.0 {
        ui.colored_label(chrome.warning, "Warning: buried polar atom with 0 satisfied H-bonds/salt bridges.");
    }
}

pub(super) fn atom_card(ui: &mut Ui, ds: &ViewerDataset, node: &AtomNode, mode: BFactorMode) {
    let Some(meta) = ds.meta(node.idx) else { return };
    ui.label(RichText::new(format!("Atom: #{} {} ({:?})", meta.atom_serial, meta.atom_name, meta.element)).strong());
    ui.label(format!("Residue: {} {} (Chain {})", meta.res_name, meta.res_num, meta.chain_id));
    ui.label(format!(
        "Buried: {:.1} Å² (Unbound {:.1} → Bound {:.1} Å²)",
        node.buried_sasa_a2, node.free_sasa_a2, node.complex_sasa_a2
    ));
    ui.label(match mode {
        BFactorMode::AlphaFold => format!("pLDDT: {:.1} • Occ: {:.2}", node.b_factor, meta.occupancy),
        BFactorMode::Crystallographic => format!("B-Factor: {:.1} Å² • Occ: {:.2}", node.b_factor, meta.occupancy),
    });
    ui.label(format!("2D Relaxed (u, v): ({:.2}, {:.2})", node.pos_uv[0], node.pos_uv[1]));
}

/// Every edge between global atoms `a` and `b` in the active interface.
pub(super) fn contact_card(ui: &mut Ui, ds: &ViewerDataset, a: AtomIdx, b: AtomIdx, contacts_pal: &ContactPalette) {
    let (Some(iface), Some(na), Some(nb)) =
        (ds.active_interface(), ds.node_by_global_atom(a), ds.node_by_global_atom(b))
    else {
        ui.weak("This contact isn't in the active interface.");
        return;
    };
    let name = |n: &AtomNode| ds.meta(n.idx).map_or_else(|| "?".to_owned(), |m| m.residue_atom_label());
    ui.label(RichText::new(format!("{} ↔ {}", name(na), name(nb))).strong());
    let joins = |e: &&InterfaceEdge| (e.a, e.b) == (na.idx, nb.idx) || (e.a, e.b) == (nb.idx, na.idx);
    for e in iface.map.edges.iter().filter(joins) {
        ui.horizontal_wrapped(|ui| {
            ui.colored_label(lenses::contact_color(e.kind, contacts_pal), lenses::contact_label(e.kind));
            ui.weak(if e.is_cross_interface { "cross-interface" } else { "same side" });
        });
        ui.label(format!("3D {:.2} Å • 2D {:.2} Å (strain {:+.2} Å)", e.dist_3d_a, e.dist_2d_a, e.strain_2d_a));
    }
}

/// Lists cross-interface and same-side contacts made by atoms of `terr`, from that residue's point of view.
pub(super) fn contacts_list(ui: &mut Ui, ds: &ViewerDataset, terr: &ResidueTerritory, contacts_pal: &ContactPalette) {
    render_contact_scroll(
        ui,
        ds,
        terr,
        contacts_pal,
        "Cross-Interface Contacts:",
        "inspector_cross_contacts_scroll",
        "No direct cross-contacts (rim residue).",
        true,
    );
    ui.add_space(6.0);
    render_contact_scroll(
        ui,
        ds,
        terr,
        contacts_pal,
        "Same-Side Contacts:",
        "inspector_intra_contacts_scroll",
        "No same-side interfacial contacts.",
        false,
    );
}

#[allow(clippy::too_many_arguments)]
fn render_contact_scroll(
    ui: &mut Ui,
    ds: &ViewerDataset,
    terr: &ResidueTerritory,
    contacts_pal: &ContactPalette,
    heading: &str,
    id_salt: &str,
    empty_label: &str,
    cross_only: bool,
) {
    ui.label(RichText::new(heading).strong());
    let contacts: Vec<(&AtomNode, &AtomInteraction)> = terr
        .member_atoms
        .iter()
        .filter_map(|&idx| ds.node(idx))
        .flat_map(|n| {
            n.interactions
                .iter()
                .filter(move |i| i.is_cross_interface == cross_only)
                .map(move |i| (n, i))
        })
        .collect();

    if contacts.is_empty() {
        ui.weak(empty_label);
        return;
    }
    egui::ScrollArea::vertical()
        .id_salt(id_salt)
        .max_height(150.0)
        .show(ui, |ui| {
            for &(node, contact) in &contacts {
                let own = ds.meta(node.idx).map_or("?".to_owned(), |m| m.atom_name.clone());
                let partner = ds.meta(contact.partner).map_or("?".to_owned(), |m| m.residue_atom_label());
                let measure = match contact.kind {
                    EdgeKind::Clash => format!("{:.2} Å (clash)", contact.dist_3d_a),
                    _ => format!("{:.2} Å", contact.dist_3d_a),
                };
                ui.horizontal_wrapped(|ui| {
                    ui.label(format!("{own} ↔ {partner}"));
                    ui.colored_label(
                        lenses::contact_color(contact.kind, contacts_pal),
                        format!("{} ({measure})", lenses::contact_label(contact.kind)),
                    );
                });
            }
        });
}

pub(super) fn diagnostics(ui: &mut Ui, ds: &ViewerDataset, sides: &InterfaceSidePalette) {
    let Some(iface) = ds.active_interface() else {
        let total_res: usize = ds.chains.iter().map(|c| c.residue_count).sum();
        let total_atoms: usize = ds.chains.iter().map(|c| c.atom_count).sum();
        ui.label(format!(
            "Bare Complex: {} chains, {} residues, {} heavy atoms.",
            ds.chains.len(),
            total_res,
            total_atoms
        ));
        return;
    };
    let s = &iface.stats;
    ui.label(format!(
        "{} Atoms/Residues: {} / {}",
        iface.partition.group_a_name, s.side_a_atoms, s.side_a_territories
    ));
    ui.label(format!(
        "{} Atoms/Residues: {} / {}",
        iface.partition.group_b_name, s.side_b_atoms, s.side_b_territories
    ));
    ui.separator();
    ui.label(format!(
        "Edge RMSE (Raw → Relaxed): {:.2} → {:.2} Å",
        s.edge_rmse_before_a, s.edge_rmse_after_a
    ));
    ui.label(format!("2D Overlaps (Raw → Relaxed): {} → {}", s.overlaps_before, s.overlaps_after));
    // Measured live: contours are recomputed when draw settings change, independent of `stats`.
    if let Some(fit) = territory_area_fit(&iface.map.territories) {
        let worst = &iface.map.territories[fit.worst_territory];
        ui.label(format!(
            "Territory Area (Drawn / Target): {:.1}% overall, worst {:.0}% ({})",
            100.0 * fit.total_ratio,
            100.0 * fit.worst_ratio,
            worst.label_top
        ));
    }
    ui.colored_label(sides.void, format!("Sub-Solvent Void Volume: {:.1} Å³", iface.analysis_void_volume_a3));
    let cav = &iface.draw_geometry.cavities;
    ui.colored_label(
        sides.cavity_buried,
        format!(
            "Probe Cavities (R = {:.2} Å): {} buried ({:.1} Å³), {} channels ({:.1} Å³)",
            ds.draw_cavities.probe_radius_a,
            cav.buried_count,
            cav.buried_volume_a3,
            cav.channel_count,
            cav.channel_volume_a3,
        ),
    );
    ui.weak(format!(
        "Implicit H skin: +{:.2} Å on heavy-atom vdW radii",
        ds.analysis_params().geometry.implicit_h_skin_a
    ));
}
