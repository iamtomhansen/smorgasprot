//! Direct `.pdb` and `.cif` structure ingestion via `pdbtbx`.
//!
//! ## Summary
//! Uses [`pdbtbx`] to parse a structure (a file, optionally gzipped, or bytes) and load it into a
//! [`Structure`] which is a rich data structure. Main entry point is [`load_structure`] or for
//! a data stream [`load_structure_from_bytes`].
//! 
//! ## Considerations
//! `pdbtbx` provides a convenient interface for PDB/mmCIF formats, but I decided to use my own
//! `Structure` type rather than `pdbtbx::PDB`. gzip decompression is essential, as this is the
//! standard storage format for structure files in the PDB. Certain invariants are computed on load
//! (e.g. presence of solvent, hydrogens, or other atoms) as well as derived annotations (torsions,
//! secondary structure assignments). These can be computed on demand separately, but doing so
//! here avoids incomplete or inconsistent states.
//! 
//! Here, we are greedy with our data: load every chain, ensemble, piece of metadata, etc. because
//! memory should never be an issue for a single structure. It is easier for downstream analysis to
//! filter out e.g. solvent than to force a user to specify what to load and what not to load.
//! 
//! ## References
//! - pdbtbx: https://github.com/douweschulte/pdbtbx
//! - Official format specifications: https://mmcif.wwpdb.org/pdbx-mmcif-home-page.html
//! 
//! ## TODO
//! - Load every MODEL rather than only the first (NMR ensembles, multi-state predictions), either
//!   ensemble-aware or with a user-facing choice of model.
//! - Element fallback: without an element column, `Element::from_symbol(atom_name)` reads `CA`,
//!   `CD`, `HG`, `NE` as Ca, Cd, Hg, Ne, and unmatched hydrogen names (e.g. `HA`) default to carbon,
//!   surviving the hydrogen filter. `has_metal` reads only the element column, so residue
//!   classification can disagree with per-atom elements.
//! - Alternate locations: confirm whether pdbtbx's `Residue::atoms()` yields every conformer. If
//!   so, all alt-locs load: `residue_atom` takes the first, geometric bonding may join A to B, and
//!   SASA counts both.
//! - `res_name: [u8; 3]` truncates 5-character CCD component IDs (and atom names beyond 4), so
//!   distinct components can collide.
//! - Do something with file metadata: in-file structure name, authors, date, etc.

use std::collections::{HashMap, HashSet};
use std::io::Read as _;
use std::path::Path;

use glam::Vec3;

use crate::chemistry::amino_acids::{ElementExt, ResidueKind};
use crate::contacts::covalent::{BondParams, compute_bonds_geometric};
use crate::structure::dssp::{DsspParams, assign_secondary_structure};
use crate::structure::torsions::assign_backbone_torsions;
use crate::structure::{
    AtomIdx, AtomRecord, BackboneTorsions, Bond, BondKind, BondOrder, ChainIdx, ChainName,
    ChainRecord, Element, ResidueIdx, ResidueRecord, SecStruct, SidechainTorsions, Structure,
};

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
    /// Recognized lowercase file extensions (each optionally followed by `.gz`).
    pub const EXTENSIONS: [(&str, Self); 5] = [
        ("pdb", Self::Pdb),
        ("pdb1", Self::Pdb),
        ("ent", Self::Pdb),
        ("cif", Self::Mmcif),
        ("mmcif", Self::Mmcif),
    ];

    /// Judges the format from a file name, case-insensitively, ignoring a trailing `.gz`.
    pub fn from_file_name(name: &str) -> Option<Self> {
        let lower = name.to_ascii_lowercase();
        let ext = Path::new(strip_gz(&lower)).extension()?.to_str()?;
        Self::EXTENSIONS.iter().find(|(e, _)| *e == ext).map(|&(_, format)| format)
    }
}

/// Reads a structure file then passes it into [`load_structure_from_bytes`] for parsing. Upon
/// loading, creates bond topology, computes torsions, and assigns secondary structure. Returns a
/// [`Structure`], or and error string if something goes wrong. `dssp` decides how/if secondary
/// structure is assigned.
pub fn load_structure(path: impl AsRef<Path>, dssp: &DsspParams) -> Result<Structure, String> {
    let path = path.as_ref();
    let bytes =
        std::fs::read(path).map_err(|e| format!("Failed to read {}: {e}", path.display()))?;
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default();
    load_structure_from_bytes(name, &bytes, dssp)
}

/// Loads all chains from an in-memory `.pdb`/`.cif` structure (optionally gzipped). Upon loading,
/// creates bond topology, computes torsions, and assigns secondary structure. Returns a
/// [`Structure`], or and error string if something goes wrong.
/// `name` is the file name: used to infer format and set default structure name.
/// `bytes` is the raw file bytes, optionally gzipped.
/// `dssp` decides how/if secondary structure is assigned.
pub fn load_structure_from_bytes(name: &str, bytes: &[u8], dssp: &DsspParams) -> Result<Structure, String> {
    // 1. Decompress and decode raw text of the structure file.
    let format = StructureFormat::from_file_name(name).ok_or_else(|| {
        let expected: Vec<String> =
            StructureFormat::EXTENSIONS.iter().map(|(ext, _)| format!(".{ext}")).collect();
        format!(
            "{name}: unrecognized structure file extension (expected {}, optionally .gz)",
            expected.join(", ")
        )
    })?;
    let text = decode_structure_text(name, bytes)?;

    // 2. Parse, then convert the first model.
    let pdb = parse_structure_text(name, &text, format)?;
    let mut structure = build_structure(name, &pdb)?;

    // 3. Bonds: geometry works for any file; explicit records are authoritative when present.
    let geometric = compute_bonds_geometric(&structure, &BondParams::default());
    let explicit = compute_bonds_explicit(&structure, &pdb);
    structure.bonds = union_bonds(geometric, explicit);

    // 4. Derived per-residue annotations (torsions and secondary structure).
    assign_backbone_torsions(&mut structure);
    assign_secondary_structure(&mut structure, Some((&text, format)), dssp.mode);

    Ok(structure)
}

/// Decodes a structure file's bytes to UTF-8 text, decompressing gzip by content.
pub fn decode_structure_text(name: &str, bytes: &[u8]) -> Result<String, String> {
    if bytes.starts_with(&GZIP_MAGIC) {
        let mut text = String::new();
        flate2::read::MultiGzDecoder::new(bytes)
            .read_to_string(&mut text)
            .map_err(|e| format!("Failed to decompress {name}: {e}"))?;
        Ok(text)
    } else {
        String::from_utf8(bytes.to_vec()).map_err(|e| format!("{name} is not UTF-8 text: {e}"))
    }
}

/// Parses structure text with pdbtbx's default options (as `pdbtbx::open` would). `name` is only
/// used for error messages.
fn parse_structure_text(
    name: &str,
    text: &str,
    format: StructureFormat,
) -> Result<pdbtbx::PDB, String> {
    let pdb_format = match format {
        StructureFormat::Pdb => pdbtbx::Format::Pdb,
        StructureFormat::Mmcif => pdbtbx::Format::Mmcif,
    };
    let (pdb, _errors) = pdbtbx::ReadOptions::default()
        .set_format(pdb_format)
        .read_raw(std::io::BufReader::new(text.as_bytes()))
        .map_err(|errs| format!("Failed to open {name}: {}", summarize_errors(&errs)))?;
    Ok(pdb)
}

/// The first parse error (its leading lines) plus how many followed. A damaged file could yield
/// thousands of errors, so this truncates for readability.
fn summarize_errors(errors: &[pdbtbx::PDBError]) -> String {
    const MAX_LINES: usize = 6;
    let Some(first) = errors.first() else {
        return "unknown parse error".to_owned();
    };
    let first = first.to_string();
    let mut summary: String = first.lines().take(MAX_LINES).collect::<Vec<_>>().join("\n");
    if first.lines().count() > MAX_LINES {
        summary.push_str("\n…");
    }
    if errors.len() > 1 {
        summary.push_str(&format!("\n(and {} more errors)", errors.len() - 1));
    }
    summary
}

/// Converts the first model into a [`Structure`], dropping solvent, buffer components and
/// hydrogens, and any residue or chain left with no atoms.
fn build_structure(name: &str, pdb: &pdbtbx::PDB) -> Result<Structure, String> {
    let model = pdb.models().next().ok_or_else(|| format!("No models found in {name}"))?;

    let mut chains = Vec::new();
    let mut residues = Vec::new();
    let mut atoms = Vec::new();

    for chain in model.chains() {
        let chain_idx = ChainIdx(chains.len() as u32);
        let chain_res_start = residues.len() as u32;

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

            let res_idx = ResidueIdx(residues.len() as u32);
            let start_atom = atoms.len() as u32;

            for atom in res.atoms() {
                let element = atom
                    .element()
                    .copied()
                    .or_else(|| Element::from_symbol(atom.name().trim()))
                    .unwrap_or(Element::C);
                if element.is_hydrogen_atom() {
                    continue;
                }

                atoms.push(AtomRecord {
                    idx: AtomIdx(atoms.len() as u32),
                    residue_idx: res_idx,
                    chain_idx,
                    atom_serial: atom.serial_number(),
                    atom_name: padded_name(atom.name()),
                    element,
                    vdw_radius_a: element.vdw_radius_a(),
                    pos_3d: Vec3::new(atom.x() as f32, atom.y() as f32, atom.z() as f32),
                    b_factor: atom.b_factor() as f32,
                    occupancy: atom.occupancy() as f32,
                });
            }

            let end_atom = atoms.len() as u32;
            if end_atom == start_atom {
                continue;
            }

            residues.push(ResidueRecord {
                idx: res_idx,
                chain_idx,
                kind,
                seq_num: res.serial_number() as i32,
                ins_code: res.insertion_code().and_then(|s| s.chars().next()).unwrap_or(' '),
                res_name: padded_name(raw_name),
                sec_struct: SecStruct::Loop,
                bb_torsions: BackboneTorsions::default(),
                sc_torsions: SidechainTorsions::default(),
                atom_range: (start_atom, end_atom),
            });
        }

        let chain_res_end = residues.len() as u32;
        if chain_res_end > chain_res_start {
            chains.push(ChainRecord {
                idx: chain_idx,
                chain_id: ChainName::new(chain.id()),
                residue_range: (chain_res_start, chain_res_end),
            });
        }
    }

    if residues.is_empty() {
        return Err(format!("No protein or ligand residues found in {name}"));
    }

    Ok(Structure {
        name: structure_name(name),
        chains,
        residues,
        atoms,
        bonds: Vec::new(),
    })
}

/// Encodes a name as a fixed-width, space-padded byte array, truncating past `N` bytes.
fn padded_name<const N: usize>(name: &str) -> [u8; N] {
    let mut result = [b' '; N];
    for (dst, src) in result.iter_mut().zip(name.trim().bytes()) {
        *dst = src;
    }
    result
}

/// Strips a trailing `.gz`, case-insensitively.
fn strip_gz(name: &str) -> &str {
    let stem_len = name.len().saturating_sub(3);
    match name.get(stem_len..) {
        Some(ext) if ext.eq_ignore_ascii_case(".gz") => &name[..stem_len],
        _ => name,
    }
}

/// Names a structure after its file, without compression or format extensions
/// (`1abc.cif.gz` → `1abc`).
fn structure_name(name: &str) -> String {
    Path::new(strip_gz(name))
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("structure")
        .to_string()
}

/// Computes explicit bond information from a `pdbtbx::PDB` instance. Currently, only looks for
/// disulfide bonds (`SSBOND` records).
fn compute_bonds_explicit(structure: &Structure, pdb: &pdbtbx::PDB) -> Vec<Bond> {
    let serial_to_idx: HashMap<usize, AtomIdx> =
        structure.atoms.iter().map(|a| (a.atom_serial, a.idx)).collect();
    pdb.bonds()
        .filter(|(_, _, kind)| *kind == pdbtbx::Bond::Disulfide)
        .filter_map(|(atom_a, atom_b, _)| {
            let a = *serial_to_idx.get(&atom_a.serial_number())?;
            let b = *serial_to_idx.get(&atom_b.serial_number())?;
            Some(Bond { a, b, kind: BondKind::Disulfide, order: BondOrder::Single })
        })
        .collect()
}

/// Unions explicit and computed bond lists, deduplicating by atom pair (`geometric`'s entry wins
/// on conflict).
fn union_bonds(geometric: Vec<Bond>, explicit: Vec<Bond>) -> Vec<Bond> {
    let mut seen: HashSet<(AtomIdx, AtomIdx)> =
        geometric.iter().map(|b| (b.a.min(b.b), b.a.max(b.b))).collect();
    let mut bonds = geometric;
    for bond in explicit {
        if seen.insert((bond.a.min(bond.b), bond.a.max(bond.b))) {
            bonds.push(bond);
        }
    }
    bonds
}

#[cfg(test)]
mod tests {
    use super::*;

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
}
