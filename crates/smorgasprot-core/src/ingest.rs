//! Direct `.pdb` and `.cif` structure ingestion via `pdbtbx`.

use crate::amino_acids::{ElementExt, ResidueKind};
use crate::contacts::covalent::{BondParams, detect_bonds};
use crate::dssp::{SecStructMode, assign_secondary_structure};
use crate::model::{
    AtomRecord, Bond, BondKind, GlobalChainIdx, ChainName, ChainRecord, ComplexStructure, Element, GlobalAtomIdx,
    GlobalResidueIdx, ResidueRecord, SecStruct,
};
use std::collections::HashMap;
use std::io::Read as _;
use std::path::Path;

/// First two bytes of every gzip stream (RFC 1952).
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Text format of a structure file.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum StructureFormat {
    /// Legacy fixed-column PDB (`.pdb`, `.pdb1`, `.ent`).
    Pdb,
    /// PDBx/mmCIF (`.cif`, `.mmcif`).
    Mmcif,
}

impl StructureFormat {
    /// Judges the format from a file name, case-insensitively, ignoring a trailing `.gz`.
    pub fn from_file_name(name: &str) -> Option<Self> {
        let lower = name.to_ascii_lowercase();
        let stem = lower.strip_suffix(".gz").unwrap_or(&lower);
        match Path::new(stem).extension()?.to_str()? {
            "pdb" | "pdb1" | "ent" => Some(Self::Pdb),
            "cif" | "mmcif" => Some(Self::Mmcif),
            _ => None,
        }
    }
}

/// Loads all chains from a `.pdb` or `.cif` structure into an unpartitioned [`ComplexStructure`].
pub fn load_structure(path: impl AsRef<Path>) -> Result<ComplexStructure, String> {
    load_complex(path)
}

/// Reads a structure file from disk and parses it with [`load_complex_from_bytes`].
pub fn load_complex(path: impl AsRef<Path>) -> Result<ComplexStructure, String> {
    let path = path.as_ref();
    let bytes = std::fs::read(path).map_err(|e| format!("Failed to read {}: {e}", path.display()))?;
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default();
    load_complex_from_bytes(name, &bytes)
}

/// Loads all chains from an in-memory `.pdb`/`.cif` structure (optionally gzipped), classifying
/// canonical amino acids, modified residues, coordinating metal ions, and ligands via [`ResidueKind`].
/// `name` is the file name: it selects the format and names the complex.
pub fn load_complex_from_bytes(name: &str, bytes: &[u8]) -> Result<ComplexStructure, String> {
    // 1. Decompress once (by content, since browsers may already have inflated a `.gz` download)
    //    and decode; pdbtbx and the secondary-structure records both read this same text.
    let format = StructureFormat::from_file_name(name)
        .ok_or_else(|| format!("{name}: unrecognized structure file extension (expected .pdb, .ent, .cif, or .mmcif, optionally .gz)"))?;
    let text = if bytes.starts_with(&GZIP_MAGIC) {
        let mut text = String::new();
        flate2::read::MultiGzDecoder::new(bytes)
            .read_to_string(&mut text)
            .map_err(|e| format!("Failed to decompress {name}: {e}"))?;
        text
    } else {
        String::from_utf8(bytes.to_vec()).map_err(|e| format!("{name} is not UTF-8 text: {e}"))?
    };

    // 2. Parse with pdbtbx's default options (as `pdbtbx::open` would).
    let pdbtbx_format = match format {
        StructureFormat::Pdb => pdbtbx::Format::Pdb,
        StructureFormat::Mmcif => pdbtbx::Format::Mmcif,
    };
    let (pdb, _errors) = pdbtbx::ReadOptions::default()
        .set_format(pdbtbx_format)
        .read_raw(std::io::BufReader::new(text.as_bytes()))
        .map_err(|errs| format!("Failed to open {name}: {errs:?}"))?;

    // TODO: `pdb.models()` can yield multiple MODELs (e.g. an NMR ensemble, or a multi-state
    // computational prediction) — we only ever load the first and silently discard the rest.
    // Fine today (every current example is single-model), but will need real handling (either
    // an ensemble-aware `ComplexStructure`, or at least a user-facing choice of which model) once
    // a multi-model file actually shows up.
    let model = pdb
        .models()
        .next()
        .ok_or_else(|| format!("No models found in {name}"))?;

    // Strip `.gz` and the format extension, so `1abc.cif.gz` names the complex `1abc`.
    let stem = if name.to_ascii_lowercase().ends_with(".gz") { &name[..name.len() - 3] } else { name };
    let name_stem = Path::new(stem).file_stem().and_then(|s| s.to_str()).unwrap_or("complex").to_string();

    let mut chains = Vec::new();
    let mut residues = Vec::new();
    let mut atoms = Vec::new();

    // Parse each chain in the structure file.
    for chain in model.chains() {
        let cid = chain.id().to_string();
        let chain_idx = GlobalChainIdx(chains.len() as u32);
        let chain_res_start = residues.len() as u32;
        let chain_atom_start = atoms.len() as u32;

        for res in chain.residues() {
            let raw_name = res.name().unwrap_or("");
            let has_metal = res
                .atoms()
                .filter_map(|a| a.element().copied())
                .any(ElementExt::is_metal_ion);

            let kind = ResidueKind::classify(raw_name, has_metal);
            if kind.is_solvent_or_buffer() {
                continue;
            }

            let start_atom = atoms.len() as u32;
            let res_idx = GlobalResidueIdx(residues.len() as u32);

            for atom in res.atoms() {
                let element = atom
                    .element()
                    .copied()
                    .or_else(|| Element::from_symbol(atom.name().trim()))
                    .unwrap_or(Element::C);

                if element.is_hydrogen_atom() {
                    continue;
                }

                let mut atom_name = [b' '; 4];
                for (i, b) in atom.name().trim().bytes().take(4).enumerate() {
                    atom_name[i] = b;
                }

                let atom_idx = GlobalAtomIdx(atoms.len() as u32);
                atoms.push(AtomRecord {
                    idx: atom_idx,
                    residue_idx: res_idx,
                    chain_idx,
                    atom_serial: atom.serial_number(),
                    atom_name,
                    element,
                    vdw_radius_a: element.vdw_radius_a(),
                    pos_3d: [atom.x() as f32, atom.y() as f32, atom.z() as f32],
                    b_factor: atom.b_factor() as f32,
                    occupancy: atom.occupancy() as f32,
                });
            }

            let end_atom = atoms.len() as u32;
            if end_atom == start_atom {
                continue;
            }

            let mut res_name = [b' '; 3];
            for (i, b) in raw_name.trim().bytes().take(3).enumerate() {
                res_name[i] = b;
            }

            let ins_code = res
                .insertion_code()
                .and_then(|s| s.chars().next())
                .unwrap_or(' ');

            residues.push(ResidueRecord {
                idx: res_idx,
                chain_idx,
                kind,
                chain_id: ChainName::new(&cid),
                seq_num: res.serial_number() as i32,
                ins_code,
                res_name,
                sec_struct: SecStruct::Loop,
                backbone_phi_psi: None,
                atom_range: (start_atom, end_atom),
            });
        }

        let chain_res_end = residues.len() as u32;
        let chain_atom_end = atoms.len() as u32;
        if chain_res_end > chain_res_start {
            chains.push(ChainRecord {
                idx: chain_idx,
                chain_id: ChainName::new(cid),
                residue_range: (chain_res_start, chain_res_end),
                atom_range: (chain_atom_start, chain_atom_end),
            });
        }
    }

    if residues.is_empty() {
        return Err(format!("No protein or ligand residues found in {name}"));
    }

    let mut complex = ComplexStructure {
        name: name_stem,
        chains,
        residues,
        atoms,
        bonds: Vec::new(),
    };

    // Assign secondary structure immediately upon loading.
    assign_secondary_structure(
        &mut complex,
        Some((&text, format)),
        SecStructMode::FromFileOrComputeDssp,
    );
    // Two independent bond-detection protocols, unioned: geometry is the general-purpose method
    // (works for any file), explicit records are authoritative when a file happens to provide them.
    let geometric = detect_bonds(&complex, &BondParams::default());
    let explicit = explicit_disulfide_bonds(&complex, &pdb);
    complex.bonds = union_bonds(geometric, explicit);
    Ok(complex)
}

/// Disulfides `pdbtbx` already parsed from legacy `.pdb` `SSBOND` records (`Bond::Disulfide`).
fn explicit_disulfide_bonds(complex: &ComplexStructure, pdb: &pdbtbx::PDB) -> Vec<Bond> {
    let serial_to_idx: HashMap<usize, GlobalAtomIdx> =
        complex.atoms.iter().map(|a| (a.atom_serial, a.idx)).collect();
    pdb.bonds()
        .filter(|(_, _, kind)| *kind == pdbtbx::Bond::Disulfide)
        .filter_map(|(atom_a, atom_b, _)| {
            let a = *serial_to_idx.get(&atom_a.serial_number())?;
            let b = *serial_to_idx.get(&atom_b.serial_number())?;
            Some(Bond { a, b, kind: BondKind::Disulfide, order: crate::model::BondOrder::Single })
        })
        .collect()
}

/// Unions two bond lists, deduplicating by atom pair (`geometric`'s entry wins on conflict).
fn union_bonds(geometric: Vec<Bond>, explicit: Vec<Bond>) -> Vec<Bond> {
    let mut seen: std::collections::HashSet<(u32, u32)> =
        geometric.iter().map(|b| (b.a.0.min(b.b.0), b.a.0.max(b.b.0))).collect();
    let mut bonds = geometric;
    for bond in explicit {
        if seen.insert((bond.a.0.min(bond.b.0), bond.a.0.max(bond.b.0))) {
            bonds.push(bond);
        }
    }
    bonds
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write as _;

    #[test]
    fn format_from_file_name() {
        use StructureFormat::{Mmcif, Pdb};
        for (name, format) in [
            ("1abc.pdb", Some(Pdb)),
            ("pdb1abc.ent.gz", Some(Pdb)),
            ("1ABC.PDB1", Some(Pdb)),
            ("1abc.cif.gz", Some(Mmcif)),
            ("1abc.MMCIF", Some(Mmcif)),
            ("1abc.gz", None),
            ("session.json", None),
        ] {
            assert_eq!(StructureFormat::from_file_name(name), format, "{name}");
        }
    }

    /// Gzipped input must yield exactly the plain file's complex, including file-record secondary structure.
    #[test]
    fn gzipped_bytes_match_plain() {
        let plain = std::fs::read("../../examples/7JVB.cif").unwrap();
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        encoder.write_all(&plain).unwrap();
        let gz = encoder.finish().unwrap();

        let a = load_complex_from_bytes("7JVB.cif", &plain).unwrap();
        let b = load_complex_from_bytes("7JVB.cif.gz", &gz).unwrap();
        assert_eq!(a.name, b.name);
        assert_eq!(a.atoms.len(), b.atoms.len());
        assert_eq!(a.bonds.len(), b.bonds.len());
        assert!(a.residues.iter().zip(&b.residues).all(|(x, y)| x.sec_struct == y.sec_struct));
    }
}
