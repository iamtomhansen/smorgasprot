//! Interactive palette & threshold editor for the Garnish inspector panel.

use crate::style::Palette;
use egui::{CollapsingHeader, Color32, ComboBox, Ui};

fn color_row(ui: &mut Ui, label: &str, color: &mut Color32) {
    ui.horizontal(|ui| {
        ui.color_edit_button_srgba(color);
        ui.label(label);
    });
}

pub fn palette_editor(ui: &mut Ui, pal: &mut Palette) {
    let mut chosen = None;
    ui.horizontal(|ui| {
        ui.label("Preset:");
        ComboBox::from_id_salt("garnish_right_palette_preset")
            .selected_text(&pal.name)
            .width((ui.available_width() - 56.0).max(80.0))
            .show_ui(ui, |ui| {
                for p in &pal.available {
                    if ui.selectable_label(p.name == pal.name, &p.name).clicked() {
                        chosen = Some(p.name.clone());
                    }
                }
            });
        if ui.small_button("Reset").on_hover_text("Restore preset colors & thresholds").clicked() {
            chosen = Some(pal.name.clone());
        }
    });
    if let Some(name) = chosen {
        pal.apply_by_name(&name);
    }
    ui.add_space(4.0);

    CollapsingHeader::new("Interface Sides").default_open(true).show(ui, |ui| {
        color_row(ui, "Side A", &mut pal.sides.side_a);
        color_row(ui, "Side B", &mut pal.sides.side_b);
        color_row(ui, "Unassigned / Non-interfacial", &mut pal.sides.unassigned);
        color_row(ui, "Separator Sheet", &mut pal.sides.sheet);
        color_row(ui, "Envelope A", &mut pal.sides.envelope_a);
        color_row(ui, "Envelope B", &mut pal.sides.envelope_b);
        color_row(ui, "Negative Space Void", &mut pal.sides.void);
    });

    CollapsingHeader::new("AA Chemistry").show(ui, |ui| {
        color_row(ui, "Aliphatic", &mut pal.aa_chemistry.aliphatic);
        ui.horizontal(|ui| {
            ui.label("Aliphatic cutoff:");
            ui.add(egui::DragValue::new(&mut pal.thresholds.aliphatic_threshold).range(0.0..=1.0).speed(0.01));
        });
        color_row(ui, "Aromatic", &mut pal.aa_chemistry.aromatic);
        color_row(ui, "Polar", &mut pal.aa_chemistry.polar);
        color_row(ui, "Positive", &mut pal.aa_chemistry.positive);
        color_row(ui, "Negative", &mut pal.aa_chemistry.negative);
        color_row(ui, "Gly / Pro", &mut pal.aa_chemistry.gly_pro);
    });

    CollapsingHeader::new("Interactions").show(ui, |ui| {
        color_row(ui, "VdW Clash", &mut pal.contacts.clash);
        ui.horizontal(|ui| {
            ui.label("Clash overlap:");
            ui.add(egui::DragValue::new(&mut pal.thresholds.clash_threshold_a).range(0.0..=1.0).speed(0.01).suffix(" Å"));
        });
        color_row(ui, "H-Bond", &mut pal.contacts.hbond);
        color_row(ui, "Salt Bridge", &mut pal.contacts.salt_bridge);
        color_row(ui, "Disulfide", &mut pal.contacts.disulfide);
        color_row(ui, "VdW Contact", &mut pal.contacts.contact);
        color_row(ui, "Backbone", &mut pal.contacts.backbone);
    });

    CollapsingHeader::new("Elements (CPK)").show(ui, |ui| {
        color_row(ui, "Carbon (C)", &mut pal.elements.c);
        color_row(ui, "Nitrogen (N)", &mut pal.elements.n);
        color_row(ui, "Oxygen (O)", &mut pal.elements.o);
        color_row(ui, "Sulfur (S)", &mut pal.elements.s);
        color_row(ui, "Phosphorus (P)", &mut pal.elements.p);
        color_row(ui, "Hydrogen (H)", &mut pal.elements.h);
        color_row(ui, "Other / Metals", &mut pal.elements.other);
    });

    CollapsingHeader::new("Mobility (B-Factor / pLDDT)").show(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            for stop in &mut pal.mobility.stops {
                ui.color_edit_button_srgba(stop);
            }
        });
        egui::Grid::new("pal_mobility_grid").num_columns(2).spacing([8.0, 4.0]).show(ui, |ui| {
            ui.label("Rigid B-factor max");
            ui.add(egui::DragValue::new(&mut pal.thresholds.bfactor_rigid_max_a2).range(0.0..=200.0).speed(0.5).suffix(" Å²"));
            ui.end_row();
            ui.label("Ordered B-factor max");
            ui.add(egui::DragValue::new(&mut pal.thresholds.bfactor_ordered_max_a2).range(0.0..=200.0).speed(0.5).suffix(" Å²"));
            ui.end_row();
            ui.label("Flexible B-factor max");
            ui.add(egui::DragValue::new(&mut pal.thresholds.bfactor_flexible_max_a2).range(0.0..=200.0).speed(0.5).suffix(" Å²"));
            ui.end_row();
            ui.label("Very high pLDDT min");
            ui.add(egui::DragValue::new(&mut pal.thresholds.plddt_very_high_min).range(0.0..=100.0).speed(0.5));
            ui.end_row();
            ui.label("Confident pLDDT min");
            ui.add(egui::DragValue::new(&mut pal.thresholds.plddt_confident_min).range(0.0..=100.0).speed(0.5));
            ui.end_row();
            ui.label("Low pLDDT min");
            ui.add(egui::DragValue::new(&mut pal.thresholds.plddt_low_min).range(0.0..=100.0).speed(0.5));
            ui.end_row();
        });
    });

    CollapsingHeader::new("Aliphatic Burial Score").show(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            for stop in &mut pal.mobility.stops {
                ui.color_edit_button_srgba(stop);
            }
        });
        ui.horizontal(|ui| {
            ui.label("Aliphatic cutoff:");
            ui.add(egui::DragValue::new(&mut pal.thresholds.aliphatic_threshold).range(0.0..=1.0).speed(0.01));
        });
    });

    CollapsingHeader::new("Buried Interface ΔSASA").show(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            for stop in &mut pal.mobility.stops {
                ui.color_edit_button_srgba(stop);
            }
        });
        egui::Grid::new("pal_sasa_grid").num_columns(2).spacing([8.0, 4.0]).show(ui, |ui| {
            ui.label("Atom ΔSASA max");
            ui.add(egui::DragValue::new(&mut pal.thresholds.atom_buried_sasa_max_a2).range(1.0..=100.0).speed(0.5).suffix(" Å²"));
            ui.end_row();
            ui.label("Territory ΔSASA max");
            ui.add(egui::DragValue::new(&mut pal.thresholds.territory_buried_sasa_max_a2).range(10.0..=300.0).speed(1.0).suffix(" Å²"));
            ui.end_row();
        });
    });

    CollapsingHeader::new("Clash Severity").show(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            for stop in &mut pal.charge.stops {
                ui.color_edit_button_srgba(stop);
            }
        });
        egui::Grid::new("pal_clash_grid").num_columns(2).spacing([8.0, 4.0]).show(ui, |ui| {
            ui.label("Clash overlap");
            ui.add(egui::DragValue::new(&mut pal.thresholds.clash_threshold_a).range(0.0..=1.0).speed(0.01).suffix(" Å"));
            ui.end_row();
            ui.label("Severe clash max");
            ui.add(egui::DragValue::new(&mut pal.thresholds.clash_severity_max_a).range(0.1..=2.0).speed(0.02).suffix(" Å"));
            ui.end_row();
        });
    });

    CollapsingHeader::new("Categorical Chains").show(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            for col in &mut pal.categorical {
                ui.color_edit_button_srgba(col);
            }
        });
    });
}
