//! wwPDB Chemical Component Dictionary (CCD) data structures, in-memory library, streaming block
//! splitter, indexed disk packs, and intra-residue covalent bond resolution (`feature = "ccd"`).
//!
//! ## Summary
//! Defines opinion-free, pure-data representations of wwPDB Chemical Component Dictionary entries
//! ([`ComponentId`], [`ChemComp`], [`ChemCompAtom`], [`ChemCompBond`]), parsed directly by the
//! crate's native mmCIF reader ([`parse_chem_comp`]).
//!
//! A [`CcdLibrary`] holds CCD definitions loaded into memory—one verbatim CIF `data_` block per
//! [`ComponentId`]—from files on disk ([`CcdLibrary::add_file`]), in-memory plain or gzipped bytes
//! ([`CcdLibrary::add_bytes`]), or embedded structure definitions
//! ([`CcdLibrary::add_inline_components`]). [`CcdBlocks`] streams `data_` blocks from any plain or
//! gzipped reader without loading the full dictionary into RAM. On native targets, [`pack::CcdPack`]
//! provides single-seek random access into multi-member gzip archives on disk.
//!
//! [`Structure::resolve_ccd_bonds`] and [`Structure::resolve_ccd_bonds_with`] populate
//! [`Structure::bonds`] from CCD templates (with altloc-aware atom matching) and optionally from
//! explicit intra-ASU [`crate::model::DepositedConnection`] records, returning a
//! [`BondResolutionReport`] of any missing or invalid components.
//!
//! ## Considerations
//! - **No network or storage policy**: This crate never fetches definitions over the network or
//!   chooses filesystem paths. Callers provide bytes, files, or pack paths so WASM builds and
//!   reproducible sessions work identically to native builds.
//! - **Zero `chematic` dependency**: [`parse_chem_comp`] builds directly on
//!   [`crate::io::mmcif::document::CifDocument::parse_filtered`], skipping descriptor/audit tables
//!   with zero allocation and handling unknown elements (`UNL`/`ASX` → [`Element::Unknown`]) and
//!   unspecified formal charges (`?` → `None`) losslessly.
//! - **Precedence & memory**: Loading a block whose ID is already loaded replaces the old
//!   definition, so newer, downloaded, or inline structure definitions override bundled copies.
//!   Each block is stored as its own `Box<str>` allocation and parsed lazily via [`OnceLock`].
//! - **Altloc-safe bonding**: Intra-residue CCD bonds connect atoms only when their alternate
//!   conformation indicators are compatible (`alt_a == alt_b` or at least one is `None`), preventing
//!   cross-conformer covalent edges.
//!
//! ## References
//! - Westbrook, J. D. et al. (2015). The chemical component dictionary: complete descriptions of
//!   constituent molecules in experimentally determined 3D macromolecules in the Protein Data
//!   Bank. https://doi.org/10.1093/bioinformatics/btu789

// Web builds don't use local filesystem packs.
#[cfg(not(target_arch = "wasm32"))]
pub mod pack;

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::{BufRead, BufReader, Read};
use std::path::Path;
use std::sync::OnceLock;

use glam::DVec3;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::element::Element;
use crate::error::{Result, Strictness, StructureError};
use crate::io::mmcif::document::{CifBlock, CifDocument};
use crate::model::{
    AtomIdx, Bond, BondOrder, BondOrigin, PolymerLinkOptions, PolymerRole, ResidueIdx, Structure,
    canonical_bond_key,
};

/// First two bytes of every gzip stream (RFC 1952).
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Keyword that opens a CIF data block; the block name follows it directly.
const DATA_BLOCK_PREFIX: &str = "data_";

/// The CCD item recording when a definition last changed.
const MODIFIED_DATE_ITEM: &str = "_chem_comp.pdbx_modified_date";

/// Normalized wwPDB Chemical Component Dictionary identifier (e.g. `"ALA"`, `"HEM"`, `"A1AAA"`, or
/// an `aa-variants-v1` ID such as `"ALA_LSN3"`), stored trimmed and ASCII upper-case.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(transparent))]
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ComponentId(String);

impl ComponentId {
    /// Normalizes `id` (trimmed, ASCII upper-case), so residue names from files match the
    /// dictionary regardless of padding or case.
    pub fn new(id: &str) -> Self {
        Self(id.trim().to_ascii_uppercase())
    }

    /// Returns the normalized ID as a string slice.
    #[inline]
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl std::fmt::Display for ComponentId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

/// One atom definition in a CCD [`ChemComp`] (`_chem_comp_atom`).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq)]
pub struct ChemCompAtom {
    pub atom_id: String,
    pub element: Element,
    /// Formal charge from `_chem_comp_atom.charge`, or `None` when deposited as `?` / `.`.
    pub charge: Option<i8>,
    pub aromatic: bool,
    pub leaving_atom: bool,
    pub backbone_atom: bool,
    /// Ideal 3D coordinates (`pdbx_model_Cartn_*_ideal`), if present and finite.
    pub ideal_coords: Option<DVec3>,
}

/// One covalent bond definition in a CCD [`ChemComp`] (`_chem_comp_bond`).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ChemCompBond {
    pub atom_a: String,
    pub atom_b: String,
    pub order: BondOrder,
    pub aromatic: bool,
}

/// Pure-data representation of a single wwPDB CCD `data_` block.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Debug, PartialEq)]
pub struct ChemComp {
    pub id: ComponentId,
    pub name: Option<String>,
    /// Raw `_chem_comp.type` string (e.g. `"L-PEPTIDE LINKING"`, `"NON-POLYMER"`).
    pub comp_type: Option<String>,
    /// `_chem_comp.pdbx_modified_date` (`YYYY-MM-DD`), if stated.
    pub modified_date: Option<String>,
    /// True when `_chem_comp.pdbx_ambiguous_flag` is `Y` (e.g. `UNL`, `ASX`, `GLX`).
    pub ambiguous: bool,
    pub atoms: Vec<ChemCompAtom>,
    pub bonds: Vec<ChemCompBond>,
}

/// Parses a single CCD `data_` block into a [`ChemComp`] using the native mmCIF parser.
///
/// Unneeded categories (such as `_pdbx_chem_comp_descriptor` and `_pdbx_chem_comp_audit`) are
/// skipped with zero allocation via [`CifDocument::parse_filtered`].
pub fn parse_chem_comp(cif_block: &str) -> Result<ChemComp> {
    let doc = CifDocument::parse_filtered("ccd", cif_block, Strictness::Lenient, |cat| {
        cat.eq_ignore_ascii_case("chem_comp")
            || cat.eq_ignore_ascii_case("chem_comp_atom")
            || cat.eq_ignore_ascii_case("chem_comp_bond")
    })?;
    let block = doc
        .first_block()
        .ok_or_else(|| StructureError::EmptyStructure { name: "ccd".to_owned() })?;
    parse_chem_comp_from_block(block.name, block)
}

/// Converts a parsed [`CifBlock`] containing `_chem_comp*` tables into a [`ChemComp`].
pub fn parse_chem_comp_from_block(source_name: &str, block: &CifBlock<'_>) -> Result<ChemComp> {
    // 1. Component-level metadata (`_chem_comp`).
    let meta = block.category("chem_comp");
    let raw_id = meta
        .and_then(|cat| cat.str_value("id"))
        .or_else(|| (!block.name.is_empty()).then_some(block.name))
        .ok_or_else(|| StructureError::MissingField {
            name: source_name.to_owned(),
            category: "chem_comp".to_owned(),
            field: "id".to_owned(),
            span: None,
        })?;
    let id = ComponentId::new(raw_id);
    let name = meta.and_then(|cat| cat.str_value("name")).map(str::to_owned);
    let comp_type = meta.and_then(|cat| cat.str_value("type")).map(str::to_owned);
    let modified_date = meta.and_then(|cat| cat.str_value("pdbx_modified_date")).map(str::to_owned);
    let ambiguous =
        meta.and_then(|cat| cat.str_value("pdbx_ambiguous_flag")).is_some_and(parse_cif_flag);

    // 2. Atom definitions (`_chem_comp_atom`). Required for concrete definitions; official wwPDB
    //    ambiguous placeholders (e.g. `UNL`, `_chem_comp.pdbx_ambiguous_flag Y`) legally have
    //    no atom table.
    let mut atoms = Vec::new();
    if let Some(atom_cat) = block.category("chem_comp_atom")
        && !atom_cat.is_empty()
    {
        let atom_id_col =
            atom_cat.col_index("atom_id").ok_or_else(|| StructureError::MissingField {
                name: source_name.to_owned(),
                category: "chem_comp_atom".to_owned(),
                field: "atom_id".to_owned(),
                span: None,
            })?;
        let elem_col = atom_cat.col_index("type_symbol");
        let charge_col = atom_cat.col_index("charge");
        let arom_col = atom_cat.col_index("pdbx_aromatic_flag");
        let leaving_col = atom_cat.col_index("pdbx_leaving_atom_flag");
        let backbone_col = atom_cat.col_index("pdbx_backbone_atom_flag");
        let x_col = atom_cat.col_index("pdbx_model_Cartn_x_ideal");
        let y_col = atom_cat.col_index("pdbx_model_Cartn_y_ideal");
        let z_col = atom_cat.col_index("pdbx_model_Cartn_z_ideal");

        atoms.reserve(atom_cat.row_count());
        for row in atom_cat.rows() {
            let Some(atom_id) = row.str(atom_id_col) else {
                continue;
            };
            let element = elem_col
                .and_then(|c| row.str(c))
                .and_then(Element::from_symbol)
                .unwrap_or(Element::Unknown);
            let charge = charge_col.and_then(|c| row.str(c)).and_then(parse_formal_charge);
            let aromatic = arom_col.and_then(|c| row.str(c)).is_some_and(parse_cif_flag);
            let leaving_atom = leaving_col.and_then(|c| row.str(c)).is_some_and(parse_cif_flag);
            let backbone_atom = backbone_col.and_then(|c| row.str(c)).is_some_and(parse_cif_flag);
            let ideal_coords = match (x_col, y_col, z_col) {
                (Some(xc), Some(yc), Some(zc)) => match (
                    row.parse::<f64>(xc).and_then(std::result::Result::ok),
                    row.parse::<f64>(yc).and_then(std::result::Result::ok),
                    row.parse::<f64>(zc).and_then(std::result::Result::ok),
                ) {
                    (Some(x), Some(y), Some(z))
                        if x.is_finite() && y.is_finite() && z.is_finite() =>
                    {
                        Some(DVec3::new(x, y, z))
                    }
                    _ => None,
                },
                _ => None,
            };
            atoms.push(ChemCompAtom {
                atom_id: atom_id.to_owned(),
                element,
                charge,
                aromatic,
                leaving_atom,
                backbone_atom,
                ideal_coords,
            });
        }
    }
    if atoms.is_empty() && !ambiguous {
        return Err(StructureError::MissingField {
            name: source_name.to_owned(),
            category: "chem_comp_atom".to_owned(),
            field: "atom_id".to_owned(),
            span: None,
        });
    }

    // 3. Covalent bonds (`_chem_comp_bond`, optional—absent for monoatomic ions and heavy-atom-only HOH).
    let mut bonds = Vec::new();
    if let Some(bond_cat) = block.category("chem_comp_bond")
        && let (Some(a1_col), Some(a2_col)) =
            (bond_cat.col_index("atom_id_1"), bond_cat.col_index("atom_id_2"))
    {
        // wwPDB CCD uses `value_order` (`SING`/`DOUB`/`TRIP`/`AROM`/`DELO`); CCP4/Phenix monomer
        // dictionaries use `type` (`single`/`double`/`triple`/`aromatic`).
        let order_col = bond_cat.col_index("value_order").or_else(|| bond_cat.col_index("type"));
        let bond_arom_col = bond_cat.col_index("pdbx_aromatic_flag");

        bonds.reserve(bond_cat.row_count());
        for row in bond_cat.rows() {
            let (Some(atom_a), Some(atom_b)) = (row.str(a1_col), row.str(a2_col)) else {
                continue;
            };
            let order = order_col
                .and_then(|c| row.str(c))
                .map(parse_ccd_bond_order)
                .unwrap_or(BondOrder::Single);
            let aromatic = bond_arom_col.and_then(|c| row.str(c)).is_some_and(parse_cif_flag)
                || order == BondOrder::Aromatic;
            bonds.push(ChemCompBond {
                atom_a: atom_a.to_owned(),
                atom_b: atom_b.to_owned(),
                order,
                aromatic,
            });
        }
    }

    Ok(ChemComp { id, name, comp_type, modified_date, ambiguous, atoms, bonds })
}

/// Parses a CIF boolean flag (`Y`/`YES`, case-insensitive).
#[inline]
fn parse_cif_flag(raw: &str) -> bool {
    raw.eq_ignore_ascii_case("Y") || raw.eq_ignore_ascii_case("YES")
}

/// Parses a formal charge from `_chem_comp_atom.charge`, accepting integer strings (`0`, `1`, `-2`,
/// `+1`) and integral floats (`0.0`, `1.0`) produced by third-party restraint generators.
fn parse_formal_charge(raw: &str) -> Option<i8> {
    if let Ok(q) = raw.parse::<i8>() {
        return Some(q);
    }
    let f = raw.parse::<f64>().ok()?;
    if f.is_finite() && f.fract() == 0.0 && f >= i8::MIN as f64 && f <= i8::MAX as f64 {
        Some(f as i8)
    } else {
        None
    }
}

/// Maps wwPDB `_chem_comp_bond.value_order` or CCP4 `_chem_comp_bond.type` to [`BondOrder`].
fn parse_ccd_bond_order(raw: &str) -> BondOrder {
    if raw.eq_ignore_ascii_case("SING") || raw.eq_ignore_ascii_case("SINGLE") {
        BondOrder::Single
    } else if raw.eq_ignore_ascii_case("DOUB") || raw.eq_ignore_ascii_case("DOUBLE") {
        BondOrder::Double
    } else if raw.eq_ignore_ascii_case("TRIP") || raw.eq_ignore_ascii_case("TRIPLE") {
        BondOrder::Triple
    } else if raw.eq_ignore_ascii_case("AROM")
        || raw.eq_ignore_ascii_case("AROMATIC")
        || raw.eq_ignore_ascii_case("DELO")
        || raw.eq_ignore_ascii_case("DELOC")
    {
        BondOrder::Aromatic
    } else {
        BondOrder::Single
    }
}

// --- CcdLibrary & CcdBlocks ---------------------------------------------------------------------

/// Why a component could not be produced from the loaded definitions in a [`CcdLibrary`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CcdLookupError {
    /// No definition with this ID is loaded. The signal for the caller to look elsewhere.
    NotLoaded(ComponentId),
    /// A definition is loaded but failed to parse (`message` describes why).
    Invalid { id: ComponentId, message: String },
}

impl std::fmt::Display for CcdLookupError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NotLoaded(id) => write!(f, "no CCD definition loaded for {id}"),
            Self::Invalid { id, message } => {
                write!(f, "invalid CCD definition for {id}: {message}")
            }
        }
    }
}

impl std::error::Error for CcdLookupError {}

/// One loaded component's verbatim CIF block plus its lazily parsed [`ChemComp`].
#[derive(Clone, Debug)]
struct CcdEntry {
    text: Box<str>,
    parsed: OnceLock<std::result::Result<ChemComp, String>>,
}

impl CcdEntry {
    fn new(text: String) -> Self {
        Self { text: text.into_boxed_str(), parsed: OnceLock::new() }
    }
}

/// The CCD definitions currently loaded in memory, keyed by [`ComponentId`].
#[derive(Clone, Debug, Default)]
pub struct CcdLibrary {
    /// Each loaded component's `data_` block (verbatim CIF text) and lazily cached parse.
    blocks: BTreeMap<ComponentId, CcdEntry>,
}

impl CcdLibrary {
    /// An empty library.
    pub fn new() -> Self {
        Self::default()
    }

    // ---- Loading ----

    /// Reads a CCD file (plain or gzipped) and loads every block in it. Returns how many blocks
    /// were loaded.
    pub fn add_file(&mut self, path: impl AsRef<Path>) -> Result<usize> {
        let path = path.as_ref();
        let file = std::fs::File::open(path)
            .map_err(|source| StructureError::Io { path: Some(path.to_path_buf()), source })?;
        self.add_reader(&path.display().to_string(), file)
    }

    /// Loads every block in CCD bytes (plain or gzipped) already in memory, such as a download
    /// or a session's embedded definitions. `name` is only used in error messages. Returns how
    /// many blocks were loaded.
    pub fn add_bytes(&mut self, name: &str, bytes: &[u8]) -> Result<usize> {
        self.add_reader(name, bytes)
    }

    /// Inserts a single verbatim `data_` block directly under `id`, replacing any previous
    /// definition for `id`.
    pub fn add_block(&mut self, id: ComponentId, block_text: impl Into<String>) {
        self.blocks.insert(id, CcdEntry::new(block_text.into()));
    }

    /// Harvests all inline component definitions embedded in `structure`
    /// ([`Structure::inline_components`]) into this library, overriding any existing entries with
    /// the same ID. Returns how many components were added.
    pub fn add_inline_components(&mut self, structure: &Structure) -> usize {
        for (id, block_text) in &structure.inline_components {
            self.add_block(ComponentId::new(id), block_text.clone());
        }
        structure.inline_components.len()
    }

    /// Loads the requested component IDs from an indexed [`pack::CcdPack`] in a single
    /// offset-sorted file-open pass (via [`pack::CcdPack::get_many`]), overriding any existing
    /// entries with the same ID. Returns how many components were found and loaded.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn add_from_pack<'a>(
        &mut self,
        pack: &pack::CcdPack,
        ids: impl IntoIterator<Item = &'a ComponentId>,
    ) -> Result<usize> {
        let blocks = pack.get_many(ids)?;
        let count = blocks.len();
        for (id, text) in blocks {
            self.add_block(id, text);
        }
        Ok(count)
    }

    /// Loads every block `reader` yields. Blocks read before an error stay loaded.
    fn add_reader(&mut self, name: &str, reader: impl Read) -> Result<usize> {
        let mut loaded = 0;
        for block in CcdBlocks::new(name, reader)? {
            let (id, text) = block?;
            self.blocks.insert(id, CcdEntry::new(text));
            loaded += 1;
        }
        Ok(loaded)
    }

    // ---- Freeing memory ----

    /// Unloads `id`'s definition. Returns false if it was not loaded.
    pub fn remove(&mut self, id: &ComponentId) -> bool {
        self.blocks.remove(id).is_some()
    }

    /// Unloads every definition for which `keep` returns false, e.g. keeping only the
    /// components used by the structures still open.
    pub fn retain(&mut self, mut keep: impl FnMut(&ComponentId) -> bool) {
        self.blocks.retain(|id, _| keep(id));
    }

    /// Unloads every definition.
    pub fn clear(&mut self) {
        self.blocks.clear();
    }

    // ---- Lookup ----

    /// Number of loaded definitions.
    pub fn len(&self) -> usize {
        self.blocks.len()
    }

    /// True if no definitions are loaded.
    pub fn is_empty(&self) -> bool {
        self.blocks.is_empty()
    }

    /// True if a definition for `id` is loaded (it may still fail to parse).
    pub fn contains(&self, id: &ComponentId) -> bool {
        self.blocks.contains_key(id)
    }

    /// The verbatim CIF text of `id`'s loaded definition, e.g. for embedding in a session.
    pub fn block_text(&self, id: &ComponentId) -> Option<&str> {
        self.blocks.get(id).map(|entry| &*entry.text)
    }

    /// Returns `id`'s parsed [`ChemComp`], parsing its CIF block on first access and caching the
    /// result for subsequent lookups. [`CcdLookupError::NotLoaded`] means no definition for `id`
    /// is loaded.
    pub fn component(&self, id: &ComponentId) -> std::result::Result<&ChemComp, CcdLookupError> {
        let entry = self.blocks.get(id).ok_or_else(|| CcdLookupError::NotLoaded(id.clone()))?;
        let parsed = entry
            .parsed
            .get_or_init(|| parse_chem_comp(&entry.text).map_err(|e| e.to_string()));
        parsed.as_ref().map_err(|message| CcdLookupError::Invalid {
            id: id.clone(),
            message: message.clone(),
        })
    }

    /// The subset of `ids` that is not loaded, sorted and deduplicated.
    pub fn missing<'a>(
        &self,
        ids: impl IntoIterator<Item = &'a ComponentId>,
    ) -> BTreeSet<ComponentId> {
        ids.into_iter().filter(|id| !self.contains(id)).cloned().collect()
    }

    /// Every loaded definition as `(ID, verbatim data_ block)`, in ID order.
    pub fn iter(&self) -> impl Iterator<Item = (&ComponentId, &str)> {
        self.blocks.iter().map(|(id, entry)| (id, &*entry.text))
    }

    /// All loaded component IDs, in sorted order.
    pub fn ids(&self) -> impl Iterator<Item = &ComponentId> {
        self.blocks.keys()
    }
}

/// When one definition last changed (`YYYY-MM-DD`, from `_chem_comp.pdbx_modified_date`), the
/// CCD's own version stamp for it; `None` if the block doesn't state it (`?` or absent). ISO
/// dates order correctly as strings, so the newer of two definitions is the greater date.
pub fn modified_date(block: &str) -> Option<&str> {
    let rest = block.lines().find_map(|line| line.strip_prefix(MODIFIED_DATE_ITEM))?;
    if !rest.starts_with(char::is_whitespace) {
        return None;
    }
    let value = rest.split_whitespace().next()?.trim_matches(|c| c == '"' || c == '\'');
    (!value.is_empty() && value != "?" && value != ".").then_some(value)
}

/// Streams the `data_` blocks of CCD text, plain or gzipped, one at a time as `(ID, verbatim
/// block text)`, so a whole dictionary can be split (e.g. into one file per component) without
/// holding it in memory. Each block runs from its `data_` line to the next one (or the end of the
/// text). Text before the first `data_` line, and nameless `data_` lines, are skipped.
pub struct CcdBlocks<'a> {
    /// Names the source in error messages.
    name: String,
    /// True if the stream was detected as gzip-compressed.
    is_gzip: bool,
    /// The source text, decompressed if it was gzipped.
    reader: Box<dyn BufRead + 'a>,
    /// The block being accumulated, from its `data_` line on.
    block: String,
    /// Reused line buffer.
    line: String,
    /// Set at the end of the text or after a read error.
    finished: bool,
}

impl<'a> CcdBlocks<'a> {
    /// Starts reading `reader`, detecting gzip by its magic bytes. `name` is only used in error
    /// messages.
    pub fn new(name: &str, reader: impl Read + 'a) -> Result<Self> {
        let mut reader = BufReader::new(reader);
        let head = reader
            .fill_buf()
            .map_err(|source| StructureError::Io { path: None, source })?;
        let is_gzip = head.starts_with(&GZIP_MAGIC);
        let reader: Box<dyn BufRead + 'a> = if is_gzip {
            Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(reader)))
        } else {
            Box::new(reader)
        };
        Ok(Self {
            name: name.to_owned(),
            is_gzip,
            reader,
            block: String::new(),
            line: String::new(),
            finished: false,
        })
    }

    /// Empties the accumulated text, returning it with its ID if it is a block (not a preamble).
    fn take_block(&mut self) -> Option<(ComponentId, String)> {
        let text = std::mem::take(&mut self.block);
        let header = text.strip_prefix(DATA_BLOCK_PREFIX)?.lines().next()?;
        let id = ComponentId::new(header.split_whitespace().next()?);
        Some((id, text))
    }
}

impl Iterator for CcdBlocks<'_> {
    type Item = Result<(ComponentId, String)>;

    /// Reads the next block, or returns `None` at the end of the text.
    fn next(&mut self) -> Option<Self::Item> {
        while !self.finished {
            self.line.clear();
            match self.reader.read_line(&mut self.line) {
                Ok(0) => {
                    self.finished = true;
                    return self.take_block().map(Ok);
                }
                Ok(_) => {}
                Err(source) => {
                    self.finished = true;
                    let err = if self.is_gzip {
                        StructureError::Decompress { name: self.name.clone(), source }
                    } else {
                        StructureError::Io { path: None, source }
                    };
                    return Some(Err(err));
                }
            }
            // A `data_` line completes the previous block and opens the next.
            let completed = if self.line.starts_with(DATA_BLOCK_PREFIX) {
                self.take_block()
            } else {
                None
            };
            self.block.push_str(&self.line);
            if completed.is_some() {
                return completed.map(Ok);
            }
        }
        None
    }
}

// --- Intra-CCD covalent bond resolution ---------------------------------------------------------

/// Options controlling how [`Structure::resolve_ccd_bonds_with`] populates [`Structure::bonds`].
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct BondResolveOptions {
    /// Also consult [`Structure::inline_components`] (taking precedence over the shared
    /// [`CcdLibrary`] for file-specific custom ligands such as AF3/Boltz `LIG`). Default: `true`.
    pub include_inline_components: bool,
    /// Also link consecutive polymer residues with standard backbone covalent bonds (polypeptide
    /// `C–N` and DNA/RNA `O3'–P`) using [`BondOrigin::PolymerLink`]. Default: `true`.
    pub include_polymer_links: bool,
    /// Distance and chain-type settings for polymer backbone linking (used when
    /// `include_polymer_links` is `true`).
    pub polymer_links: PolymerLinkOptions,
    /// Also promote covalent intra-ASU [`crate::model::DepositedConnection`] records (`covale`,
    /// `disulf`, `modres`, `CONECT`, `LINK`, `SSBOND`) into [`Structure::bonds`] with
    /// [`BondOrigin::Explicit`], deduplicated against CCD template bonds. Default: `true`.
    pub include_explicit_connections: bool,
    /// Also promote covalent cross-symmetry [`crate::model::DepositedConnection`] records (e.g.
    /// crystallographic disulfides in `7XE6`) as periodic [`Bond`]s with `sym_b != 1_555`
    /// (requires `include_explicit_connections`). Default: `true`.
    pub include_cross_symmetry_connections: bool,
    /// Clear existing [`Structure::bonds`] before resolving (default: `true`). When `false`,
    /// existing bonds are preserved and deduplicated against newly resolved bonds.
    pub replace_existing: bool,
}

impl Default for BondResolveOptions {
    fn default() -> Self {
        Self {
            include_inline_components: true,
            include_polymer_links: true,
            polymer_links: PolymerLinkOptions::new(),
            include_explicit_connections: true,
            include_cross_symmetry_connections: true,
            replace_existing: true,
        }
    }
}

impl BondResolveOptions {
    /// Resolve only intra-residue CCD template bonds (ignoring inline blocks, polymer backbone
    /// links, and `deposited_connections`).
    pub const fn ccd_only() -> Self {
        Self {
            include_inline_components: false,
            include_polymer_links: false,
            polymer_links: PolymerLinkOptions::new(),
            include_explicit_connections: false,
            include_cross_symmetry_connections: false,
            replace_existing: true,
        }
    }

    /// Toggle whether [`Structure::inline_components`] are consulted.
    pub const fn with_inline_components(mut self, enabled: bool) -> Self {
        self.include_inline_components = enabled;
        self
    }

    /// Toggle whether standard inter-residue polymer backbone links (`C–N`, `O3'–P`) are added.
    pub const fn with_polymer_links(mut self, enabled: bool) -> Self {
        self.include_polymer_links = enabled;
        self
    }

    /// Customizes [`PolymerLinkOptions`] used when `include_polymer_links` is enabled.
    pub const fn with_polymer_link_options(mut self, options: PolymerLinkOptions) -> Self {
        self.polymer_links = options;
        self
    }

    /// Toggle whether covalent [`crate::model::DepositedConnection`]s are merged.
    pub const fn with_explicit_connections(mut self, enabled: bool) -> Self {
        self.include_explicit_connections = enabled;
        self
    }

    /// Toggle whether covalent cross-symmetry connections are promoted as periodic [`Bond`]s.
    pub const fn with_cross_symmetry_connections(mut self, enabled: bool) -> Self {
        self.include_cross_symmetry_connections = enabled;
        self
    }

    /// Toggle whether existing [`Structure::bonds`] are cleared before resolving.
    pub const fn with_replace_existing(mut self, enabled: bool) -> Self {
        self.replace_existing = enabled;
        self
    }
}

/// Summary returned by [`Structure::resolve_ccd_bonds`] / [`Structure::resolve_ccd_bonds_with`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BondResolutionReport {
    /// Number of intra-residue covalent bonds added from CCD or inline component templates.
    pub ccd_bonds_added: usize,
    /// Number of inter-residue polymer backbone bonds (`C–N`, `O3'–P`) added.
    pub polymer_bonds_added: usize,
    /// Number of intra-ASU covalent bonds added from [`Structure::deposited_connections`].
    pub explicit_bonds_added: usize,
    /// Number of cross-symmetry (periodic, `sym_b != 1_555`) covalent bonds added from
    /// [`Structure::deposited_connections`].
    pub cross_symmetry_bonds_added: usize,
    /// Residues whose `comp_id` had no valid definition in `library` or inline components.
    pub unresolved_residues: Vec<ResidueIdx>,
    /// Deduplicated set of component IDs that were not loaded in `library` or inline components.
    pub missing_components: BTreeSet<ComponentId>,
    /// Component IDs that were present but failed to parse, mapped to their error message.
    pub invalid_components: BTreeMap<ComponentId, String>,
}

impl Structure {
    /// Returns the sorted, deduplicated set of [`ComponentId`]s referenced by all residues in this
    /// structure.
    pub fn component_ids(&self) -> BTreeSet<ComponentId> {
        self.residues.iter().map(|r| ComponentId::new(&r.comp_id)).collect()
    }

    /// Populates [`Self::bonds`] with altloc-aware intra-residue covalent bonds from `library`
    /// (and [`Self::inline_components`]), inter-residue polymer backbone bonds (`C–N`, `O3'–P`),
    /// and covalent [`Self::deposited_connections`] (including periodic cross-symmetry bonds),
    /// using default [`BondResolveOptions`].
    pub fn resolve_ccd_bonds(&mut self, library: &CcdLibrary) -> BondResolutionReport {
        self.resolve_ccd_bonds_with(library, &BondResolveOptions::default())
    }

    /// Populates [`Self::bonds`] according to `options`, returning a [`BondResolutionReport`]
    /// detailing resolved bond counts and any missing or invalid components.
    pub fn resolve_ccd_bonds_with(
        &mut self,
        library: &CcdLibrary,
        options: &BondResolveOptions,
    ) -> BondResolutionReport {
        use crate::crystal::SymmetryCode;

        let mut report = BondResolutionReport::default();

        // 1. Initialize deduplication map over `(a, b, sym_b)` (canonicalizing `a <= b` for
        //    intra-ASU bonds where `sym_b == 1_555`).
        if options.replace_existing {
            self.bonds.clear();
        }
        let mut seen: HashMap<(AtomIdx, AtomIdx, SymmetryCode), usize> =
            HashMap::with_capacity(self.atoms.len() + self.bonds.len());
        for (idx, bond) in self.bonds.iter().enumerate() {
            let key = canonical_bond_key(bond.a, bond.b, bond.sym_b);
            seen.insert(key, idx);
        }

        // 2. Parse inline components once up-front if enabled (taking precedence over the shared
        //    library so file-specific custom ligands like `LIG` never collide across structures).
        let inline_parsed: HashMap<ComponentId, std::result::Result<ChemComp, String>> =
            if options.include_inline_components && !self.inline_components.is_empty() {
                self.inline_components
                    .iter()
                    .map(|(id, text)| {
                        (
                            ComponentId::new(id),
                            parse_chem_comp(text).map_err(|e| e.to_string()),
                        )
                    })
                    .collect()
            } else {
                HashMap::new()
            };

        // 3. Resolve intra-residue bonds from CCD / inline component templates, capturing
        //    `_chem_comp.type` hints for polymer backbone linking.
        let mut residue_roles: Vec<Option<Option<PolymerRole>>> =
            vec![None; self.residues.len()];
        let mut atom_name_map: HashMap<&str, Vec<AtomIdx>> = HashMap::new();
        for res in &self.residues {
            let comp_id = ComponentId::new(&res.comp_id);
            let comp_result: std::result::Result<&ChemComp, CcdLookupError> =
                if let Some(inline) = inline_parsed.get(&comp_id) {
                    inline.as_ref().map_err(|message| CcdLookupError::Invalid {
                        id: comp_id.clone(),
                        message: message.clone(),
                    })
                } else {
                    library.component(&comp_id)
                };

            let comp = match comp_result {
                Ok(comp) => comp,
                Err(CcdLookupError::NotLoaded(id)) => {
                    report.unresolved_residues.push(res.idx);
                    report.missing_components.insert(id);
                    continue;
                }
                Err(CcdLookupError::Invalid { id, message }) => {
                    report.unresolved_residues.push(res.idx);
                    report.invalid_components.entry(id).or_insert(message);
                    continue;
                }
            };

            if let Some(comp_type) = comp.comp_type.as_deref() {
                residue_roles[res.idx.0 as usize] = Some(classify_ccd_comp_type(comp_type));
            }

            let (start, end) = res.atom_range;
            let res_atoms = &self.atoms[start as usize..end as usize];
            if comp.bonds.is_empty() || res_atoms.len() < 2 {
                continue;
            }

            // Index atoms in this residue by atom name (multiple entries possible when altlocs
            // are present).
            atom_name_map.clear();
            for atom in res_atoms {
                atom_name_map.entry(atom.name.as_str()).or_default().push(atom.idx);
            }

            for template_bond in &comp.bonds {
                let (Some(list_a), Some(list_b)) = (
                    atom_name_map.get(template_bond.atom_a.as_str()),
                    atom_name_map.get(template_bond.atom_b.as_str()),
                ) else {
                    continue;
                };
                for &idx_a in list_a {
                    let alt_a = self.atoms[idx_a.0 as usize].alt_loc;
                    for &idx_b in list_b {
                        if idx_a == idx_b {
                            continue;
                        }
                        let alt_b = self.atoms[idx_b.0 as usize].alt_loc;
                        // Altloc-safe: never covalently link two distinct alternate conformers.
                        if alt_a.is_some() && alt_b.is_some() && alt_a != alt_b {
                            continue;
                        }
                        let key = canonical_bond_key(idx_a, idx_b, SymmetryCode::IDENTITY);
                        if !seen.contains_key(&key) {
                            seen.insert(key, self.bonds.len());
                            self.bonds.push(Bond::new(
                                key.0,
                                key.1,
                                template_bond.order,
                                BondOrigin::CcdTemplate,
                            ));
                            report.ccd_bonds_added += 1;
                        }
                    }
                }
            }
        }

        // 4. Merge covalent deposited connections (`_struct_conn`, `CONECT`, `LINK`, `SSBOND`),
        //    deduplicating against CCD template bonds.
        if options.include_explicit_connections {
            for conn in &self.deposited_connections {
                if !conn.kind.is_covalent() {
                    continue;
                }
                let (a, b, sym_b) = if conn.sym_a.is_identity() && conn.sym_b.is_identity() {
                    if conn.a == conn.b {
                        continue;
                    }
                    (conn.a, conn.b, SymmetryCode::IDENTITY)
                } else if options.include_cross_symmetry_connections {
                    if conn.sym_a.is_identity() {
                        (conn.a, conn.b, conn.sym_b)
                    } else if conn.sym_b.is_identity() {
                        // Flip so `a` is in `1_555` and `b` carries the non-identity symmetry code.
                        (conn.b, conn.a, conn.sym_a)
                    } else {
                        continue;
                    }
                } else {
                    continue;
                };

                let key = canonical_bond_key(a, b, sym_b);
                if let Some(&bond_idx) = seen.get(&key) {
                    if let Some(explicit_order) = conn.order {
                        self.bonds[bond_idx].order = explicit_order;
                    }
                } else {
                    seen.insert(key, self.bonds.len());
                    self.bonds.push(Bond::periodic(
                        key.0,
                        key.1,
                        key.2,
                        conn.order.unwrap_or(BondOrder::Single),
                        BondOrigin::Explicit,
                    ));
                    if key.2.is_identity() {
                        report.explicit_bonds_added += 1;
                    } else {
                        report.cross_symmetry_bonds_added += 1;
                    }
                }
            }
        }

        // 5. Resolve standard inter-residue polymer backbone links (`C–N` and `O3'–P`),
        //    guided by CCD `_chem_comp.type` when available and deduplicated against explicit
        //    connections.
        if options.include_polymer_links {
            report.polymer_bonds_added = self.resolve_polymer_bonds_with_classifier(
                &options.polymer_links,
                &mut seen,
                |res_idx| residue_roles[res_idx.0 as usize],
            );
        }

        report
    }
}

/// Maps wwPDB `_chem_comp.type` to a polymer backbone role (`Some(Peptide | Nucleotide)`), or
/// `None` for non-polymer / saccharide / water components.
fn classify_ccd_comp_type(comp_type: &str) -> Option<PolymerRole> {
    let upper = comp_type.to_ascii_uppercase();
    if upper.contains("PEPTIDE") {
        Some(PolymerRole::Peptide)
    } else if upper.contains("DNA") || upper.contains("RNA") {
        Some(PolymerRole::Nucleotide)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Glycine and water, abridged from `components.cif` (atoms and bonds only).
    const TWO_COMPONENTS: &str = "\
data_GLY
_chem_comp.id GLY
_chem_comp.name GLYCINE
_chem_comp.type 'L-PEPTIDE LINKING'
_chem_comp.pdbx_modified_date 2023-11-03
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_aromatic_flag
_chem_comp_atom.pdbx_leaving_atom_flag
_chem_comp_atom.pdbx_backbone_atom_flag
_chem_comp_atom.pdbx_model_Cartn_x_ideal
_chem_comp_atom.pdbx_model_Cartn_y_ideal
_chem_comp_atom.pdbx_model_Cartn_z_ideal
GLY N   N 0 N N Y  1.000  0.000  0.000
GLY CA  C 0 N N Y  0.000  0.000  0.000
GLY C   C 0 N N Y -1.000  0.000  0.000
GLY O   O 0 N N Y -1.500  1.000  0.000
GLY OXT O 0 N Y N -1.500 -1.000  0.000
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
_chem_comp_bond.pdbx_stereo_config
GLY N  CA  SING N N
GLY CA C   SING N N
GLY C  O   DOUB N N
GLY C  OXT SING N N
data_HOH
_chem_comp.id HOH
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_aromatic_flag
_chem_comp_atom.pdbx_stereo_config
HOH O O ? N N
";

    fn library() -> CcdLibrary {
        let mut lib = CcdLibrary::new();
        assert_eq!(lib.add_bytes("two.cif", TWO_COMPONENTS.as_bytes()).unwrap(), 2);
        lib
    }

    #[test]
    fn indexes_and_parses_each_block() {
        let lib = library();
        assert_eq!(lib.ids().map(ComponentId::as_str).collect::<Vec<_>>(), ["GLY", "HOH"]);
        let gly = lib.component(&ComponentId::new("gly ")).expect("GLY parses");
        assert_eq!(gly.id.as_str(), "GLY");
        assert_eq!(gly.name.as_deref(), Some("GLYCINE"));
        assert_eq!(gly.comp_type.as_deref(), Some("L-PEPTIDE LINKING"));
        assert_eq!(gly.modified_date.as_deref(), Some("2023-11-03"));
        assert_eq!(gly.atoms.len(), 5);
        assert_eq!(gly.atoms[0].element, Element::N);
        assert_eq!(gly.atoms[0].charge, Some(0));
        assert!(gly.atoms[0].backbone_atom);
        assert!(!gly.atoms[0].leaving_atom);
        assert_eq!(gly.atoms[0].ideal_coords, Some(DVec3::new(1.0, 0.0, 0.0)));
        assert!(gly.atoms[4].leaving_atom);
        assert_eq!(gly.bonds.len(), 4);
        assert_eq!(gly.bonds[2].order, BondOrder::Double);

        let hoh = lib.component(&ComponentId::new("HOH")).expect("HOH parses");
        assert_eq!(hoh.atoms.len(), 1);
        assert_eq!(hoh.atoms[0].charge, None); // `?` charge preserved as None
        assert!(hoh.bonds.is_empty());

        assert!(lib.block_text(&ComponentId::new("HOH")).unwrap().starts_with("data_HOH"));
    }

    #[test]
    fn blocks_stream_in_order_without_the_preamble() {
        let text = format!("# preamble\n{TWO_COMPONENTS}");
        let blocks: Vec<(ComponentId, String)> = CcdBlocks::new("two.cif", text.as_bytes())
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert_eq!(blocks.iter().map(|(id, _)| id.as_str()).collect::<Vec<_>>(), ["GLY", "HOH"]);
        assert!(blocks[1].1.starts_with("data_HOH\n_chem_comp.id HOH\n"));
    }

    #[test]
    fn unloaded_ids_are_reported_not_fetched() {
        let lib = library();
        let hem = ComponentId::new("HEM");
        assert_eq!(lib.component(&hem), Err(CcdLookupError::NotLoaded(hem.clone())));
        let wanted = [ComponentId::new("GLY"), hem.clone(), hem.clone()];
        assert_eq!(lib.missing(&wanted), BTreeSet::from([hem]));
    }

    #[test]
    fn later_sources_override_earlier_ones() {
        let mut lib = library();
        let water = "data_HOH\n_chem_comp.id HOH\nloop_\n_chem_comp_atom.comp_id\n\
                     _chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n\
                     _chem_comp_atom.charge\nHOH O O 0\nHOH H1 H 0\n";
        assert_eq!(lib.add_bytes("water.cif", water.as_bytes()).unwrap(), 1);
        assert_eq!(lib.len(), 2);
        assert_eq!(lib.component(&ComponentId::new("HOH")).unwrap().atoms.len(), 2);
    }

    #[test]
    fn invalid_blocks_report_parse_error() {
        let mut lib = CcdLibrary::new();
        lib.add_bytes("bad.cif", b"data_BAD\n_chem_comp.id BAD\n").unwrap();
        assert!(matches!(
            lib.component(&ComponentId::new("BAD")),
            Err(CcdLookupError::Invalid { .. })
        ));
    }

    #[test]
    fn unloading_frees_definitions() {
        let mut lib = library();
        let (gly, hoh) = (ComponentId::new("GLY"), ComponentId::new("HOH"));
        assert!(lib.remove(&gly));
        assert!(!lib.remove(&gly));
        assert_eq!(lib.component(&gly), Err(CcdLookupError::NotLoaded(gly.clone())));

        let mut lib = library();
        lib.retain(|id| *id == hoh);
        assert_eq!(lib.ids().collect::<Vec<_>>(), [&hoh]);
        lib.clear();
        assert!(lib.is_empty());
    }

    #[test]
    fn reads_gzipped_bytes() {
        use std::io::Write as _;
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(TWO_COMPONENTS.as_bytes()).unwrap();
        let mut lib = CcdLibrary::new();
        assert_eq!(lib.add_bytes("two.cif.gz", &gz.finish().unwrap()).unwrap(), 2);
    }

    #[test]
    fn handles_unknown_elements_and_ccp4_bond_types() {
        let block = "\
data_UNL
_chem_comp.id UNL
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
UNL X1 X ?
UNL C1 C 0.0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
UNL X1 C1 aromatic
";
        let comp = parse_chem_comp(block).expect("UNL with X and CCP4 bond type parses");
        assert_eq!(comp.atoms[0].element, Element::Unknown);
        assert_eq!(comp.atoms[0].charge, None);
        assert_eq!(comp.atoms[1].charge, Some(0));
        assert_eq!(comp.bonds.len(), 1);
        assert_eq!(comp.bonds[0].order, BondOrder::Aromatic);
        assert!(comp.bonds[0].aromatic);
    }

    /// Smoke + full-parse validation against the full development dictionary in `ccd/`
    /// (gitignored; skipped silently when absent).
    /// Run with `cargo test --release -p smorgasprot-structure -- --ignored`.
    #[test]
    #[ignore]
    fn full_dictionary_lookup() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../ccd");
        let mut lib = CcdLibrary::new();
        if lib.add_file(root.join("aa-variants-v1.cif.gz")).is_err() {
            return;
        }
        lib.add_file(root.join("components.cif.gz")).expect("main dictionary");
        let ala = lib.block_text(&ComponentId::new("ALA")).unwrap();
        assert!(ala.contains("_chem_comp_atom.pdbx_backbone_atom_flag"));
        for id in ["ALA", "HEM", "NAG", "ATP", "ZN", "HOH", "ALA_LSN3", "UNL", "ASX"] {
            let component = lib.component(&ComponentId::new(id)).expect(id);
            assert_eq!(component.id.as_str(), id);
        }

        // Verify every single component in the entire wwPDB CCD parses cleanly (0 failures!).
        let mut failures = Vec::new();
        for id in lib.ids() {
            if let Err(err) = lib.component(id) {
                failures.push(err.to_string());
            }
        }
        assert!(
            failures.is_empty(),
            "{} / {} CCD components failed to parse; first 5: {:?}",
            failures.len(),
            lib.len(),
            &failures[..failures.len().min(5)]
        );
    }
}
