//! wwPDB Chemical Component Dictionary (CCD) definitions looked up by component ID: in memory
//! ([`CcdLibrary`]) and in indexed packs on disk ([`pack`]).
//!
//! ## Summary
//! A [`CcdLibrary`] holds the CCD definitions that have been loaded into memory, one CIF `data_`
//! block per [`ComponentId`]. Definitions are loaded from CCD text in any form:
//! - embedded in a session file
//! - a data file on disk ([`CcdLibrary::add_file`])
//! - bytes already in memory ([`CcdLibrary::add_bytes`])
//! - bytes fetched from a public server
//!
//! Any of which can be gzipped and can contain multiple `data_` blocks.
//!
//! [`CcdBlocks`] is the one splitter for all, and streams blocks for callers that store them
//! elsewhere (e.g. in a [`pack`]). [`CcdLibrary::component`] parses one definition on demand with
//! chematic's [`parse_ccd_component`]; [`CcdLibrary::missing`] reports which requested IDs are
//! not loaded. [`modified_date`] reads a definition's version stamp. A missing ID is returned as
//! data ([`CcdLookupError::NotLoaded`]) and never fetched: deciding where else to look is the
//! caller's job (in practice, the app crate).
//!
//! ## Terms
//! - **Loaded**: held in memory by a `CcdLibrary`. Everything this module answers is about
//!   loaded definitions; "not loaded" does not mean "absent from the CCD".
//! - **Source**: CCD text handed to the library (a file, a downloaded payload, a session's
//!   embedded definitions). The library copies each block out of it and keeps no reference to
//!   the source, its path, or its other contents.
//! - **Pack**: definitions on disk in the indexed format of [`pack`], read and written at paths
//!   the caller gives.
//! - **Fetch**: downloads from wwPDB/RCSB, and deciding where packs live. Both belong to the app
//!   crate; this module never touches the network.
//!
//! ## Considerations
//! - **One parser**: chematic's reader accepts exactly one data block per call, so this module
//!   only splits text into blocks ([`CcdBlocks`]); every definition is interpreted by chematic.
//!   The verbatim block is kept ([`CcdLibrary::block_text`]) so callers can serialize the
//!   definitions they used.
//! - **Index key**: the `data_` header is used as the ID (it equals `_chem_comp.id` throughout the
//!   wwPDB distribution); chematic still validates `_chem_comp.id` when a block is parsed.
//! - **Precedence**: loading a block whose ID is already loaded replaces the old definition, so
//!   newer or fetched definitions override bundled ones. Iteration is sorted (`BTreeMap`).
//! - **Memory**: each block is stored as its own allocation, so [`CcdLibrary::remove`],
//!   [`CcdLibrary::retain`], [`CcdLibrary::clear`], and replaced definitions free their text
//!   immediately. Sources are read line by line, so loading never holds a whole source in memory
//!   alongside the library. The full dictionary is ~530 MB of text once loaded.
//! - **Scope**: expects component definitions (`components.cif`, `aa-variants-v1.cif`). Other
//!   wwPDB files with `data_` blocks (e.g. `chem_comp_model.cif`) would be stored under their own
//!   block names, not as components. Text before the first `data_` line is ignored.
//!   `aa-variants-v1.cif` also carries older copies of the 20 parent amino acids, so load it
//!   before `components.cif` and let the current definitions replace them.
//!
//! ## References
//! - Westbrook, J. D. et al. (2015). The chemical component dictionary: complete descriptions of
//!   constituent molecules in experimentally determined 3D macromolecules in the Protein Data
//!   Bank. https://doi.org/10.1093/bioinformatics/btu789
//!
//! ## TODO
//! - Gzip detection duplicates `structure::ingest::decode_structure_text`; a shared decoder
//!   below both `chemistry` and `structure` would remove the copy.

// Web builds don't use local storage (for now).
#[cfg(not(target_arch = "wasm32"))]
pub mod pack;

use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufRead, BufReader, Read};
use std::path::Path;
use std::sync::OnceLock;

pub use chematic::mol::CcdComponent;
use chematic::mol::parse_ccd_component;
use serde::{Deserialize, Serialize};

/// First two bytes of every gzip stream (RFC 1952).
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Keyword that opens a CIF data block; the block name follows it directly.
const DATA_BLOCK_PREFIX: &str = "data_";

/// The CCD item recording when a definition last changed.
const MODIFIED_DATE_ITEM: &str = "_chem_comp.pdbx_modified_date";

/// A CCD component identifier (e.g. `ALA`, `HEM`, `A1AAA`, or a variant such as `ALA_LSN3`).
/// Stored trimmed and ASCII upper-case, matching the dictionary's own spelling.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(transparent)]
pub struct ComponentId(String);

impl ComponentId {
    /// Normalizes `id` (trimmed, ASCII upper-case), so residue names from files match the
    /// dictionary regardless of padding or case.
    pub fn new(id: &str) -> Self {
        Self(id.trim().to_ascii_uppercase())
    }

    /// Returns the normalized ID as a string.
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

/// Why a component could not be produced from the loaded definitions.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CcdLookupError {
    /// No definition with this ID is loaded. The signal for the caller to look elsewhere.
    NotLoaded(ComponentId),
    /// A definition is loaded but chematic rejected it (`message` is chematic's `CcdError` text).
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

/// One loaded component's verbatim CIF block plus its lazily parsed chematic representation.
#[derive(Clone, Debug)]
struct CcdEntry {
    text: Box<str>,
    parsed: OnceLock<Result<CcdComponent, String>>,
}

impl CcdEntry {
    fn new(text: String) -> Self {
        Self {
            text: text.into_boxed_str(),
            parsed: OnceLock::new(),
        }
    }
}

/// The CCD definitions currently loaded in memory, keyed by component ID.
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
    pub fn add_file(&mut self, path: impl AsRef<Path>) -> Result<usize, String> {
        let path = path.as_ref();
        let file = std::fs::File::open(path)
            .map_err(|e| format!("Failed to open {}: {e}", path.display()))?;
        self.add_reader(&path.display().to_string(), file)
    }

    /// Loads every block in CCD bytes (plain or gzipped) already in memory, such as a download
    /// or a session's embedded definitions. `name` is only used in error messages. Returns how
    /// many blocks were loaded.
    pub fn add_bytes(&mut self, name: &str, bytes: &[u8]) -> Result<usize, String> {
        self.add_reader(name, bytes)
    }

    /// Loads every block `reader` yields. Blocks read before an error stay loaded.
    fn add_reader(&mut self, name: &str, reader: impl Read) -> Result<usize, String> {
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

    /// Returns `id`'s parsed chematic [`CcdComponent`], parsing its CIF block on first access and
    /// caching the result for subsequent lookups. [`CcdLookupError::NotLoaded`] means no
    /// definition for `id` is loaded.
    pub fn component(&self, id: &ComponentId) -> Result<&CcdComponent, CcdLookupError> {
        let entry = self
            .blocks
            .get(id)
            .ok_or_else(|| CcdLookupError::NotLoaded(id.clone()))?;
        let parsed = entry
            .parsed
            .get_or_init(|| parse_ccd_component(&entry.text).map_err(|e| e.to_string()));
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
        ids.into_iter()
            .filter(|id| !self.contains(id))
            .cloned()
            .collect()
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
    let rest = block
        .lines()
        .find_map(|line| line.strip_prefix(MODIFIED_DATE_ITEM))?;
    if !rest.starts_with(char::is_whitespace) {
        return None;
    }
    let value = rest
        .split_whitespace()
        .next()?
        .trim_matches(|c| c == '"' || c == '\'');
    (!value.is_empty() && value != "?" && value != ".").then_some(value)
}

/// Streams the `data_` blocks of CCD text, plain or gzipped, one at a time as `(ID, verbatim
/// block text)`, so a whole dictionary can be split (e.g. into one file per component) without
/// holding it in memory. Each block runs from its `data_` line to the next one (or the end of the
/// text). Text before the first `data_` line, and nameless `data_` lines, are skipped.
pub struct CcdBlocks<'a> {
    /// Names the source in error messages.
    name: String,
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
    pub fn new(name: &str, reader: impl Read + 'a) -> Result<Self, String> {
        let mut reader = BufReader::new(reader);
        let head = reader
            .fill_buf()
            .map_err(|e| format!("Failed to read {name}: {e}"))?;
        let reader: Box<dyn BufRead + 'a> = if head.starts_with(&GZIP_MAGIC) {
            Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(reader)))
        } else {
            Box::new(reader)
        };
        Ok(Self {
            name: name.to_owned(),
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
    type Item = Result<(ComponentId, String), String>;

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
                Err(e) => {
                    self.finished = true;
                    return Some(Err(format!("Failed to read {}: {e}", self.name)));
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

#[cfg(test)]
mod tests {
    use super::*;

    /// Glycine and water, abridged from `components.cif` (atoms and bonds only).
    const TWO_COMPONENTS: &str = "\
data_GLY
_chem_comp.id GLY
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_aromatic_flag
_chem_comp_atom.pdbx_stereo_config
GLY N   N 0 N N
GLY CA  C 0 N N
GLY C   C 0 N N
GLY O   O 0 N N
GLY OXT O 0 N N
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
HOH O O 0 N N
";

    fn library() -> CcdLibrary {
        let mut lib = CcdLibrary::new();
        assert_eq!(lib.add_bytes("two.cif", TWO_COMPONENTS.as_bytes()), Ok(2));
        lib
    }

    #[test]
    fn indexes_and_parses_each_block() {
        let lib = library();
        assert_eq!(
            lib.ids().map(ComponentId::as_str).collect::<Vec<_>>(),
            ["GLY", "HOH"]
        );
        let gly = lib
            .component(&ComponentId::new("gly "))
            .expect("GLY parses");
        assert_eq!(gly.atoms.len(), 5);
        assert_eq!(gly.bonds.len(), 4);
        assert!(
            lib.block_text(&ComponentId::new("HOH"))
                .unwrap()
                .starts_with("data_HOH")
        );
    }

    #[test]
    fn blocks_stream_in_order_without_the_preamble() {
        let text = format!("# preamble\n{TWO_COMPONENTS}");
        let blocks: Vec<(ComponentId, String)> = CcdBlocks::new("two.cif", text.as_bytes())
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert_eq!(
            blocks.iter().map(|(id, _)| id.as_str()).collect::<Vec<_>>(),
            ["GLY", "HOH"]
        );
        assert!(blocks[1].1.starts_with("data_HOH\n_chem_comp.id HOH\n"));
    }

    #[test]
    fn unloaded_ids_are_reported_not_fetched() {
        let lib = library();
        let hem = ComponentId::new("HEM");
        assert_eq!(
            lib.component(&hem),
            Err(CcdLookupError::NotLoaded(hem.clone()))
        );
        let wanted = [ComponentId::new("GLY"), hem.clone(), hem.clone()];
        assert_eq!(lib.missing(&wanted), BTreeSet::from([hem]));
    }

    #[test]
    fn later_sources_override_earlier_ones() {
        let mut lib = library();
        let water = "data_HOH\n_chem_comp.id HOH\nloop_\n_chem_comp_atom.comp_id\n\
                     _chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n\
                     _chem_comp_atom.charge\nHOH O O 0\nHOH H1 H 0\n";
        assert_eq!(lib.add_bytes("water.cif", water.as_bytes()), Ok(1));
        assert_eq!(lib.len(), 2);
        assert_eq!(
            lib.component(&ComponentId::new("HOH")).unwrap().atoms.len(),
            2
        );
    }

    #[test]
    fn invalid_blocks_report_chematic_error() {
        let mut lib = CcdLibrary::new();
        lib.add_bytes("bad.cif", b"data_BAD\n_chem_comp.id BAD\n")
            .unwrap();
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
        assert_eq!(
            lib.component(&gly),
            Err(CcdLookupError::NotLoaded(gly.clone()))
        );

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
        assert_eq!(lib.add_bytes("two.cif.gz", &gz.finish().unwrap()), Ok(2));
    }

    /// Smoke test against the full development dictionary in `ccd/` (gitignored; skipped
    /// silently when absent). Run with `cargo test -p smorgasprot-core -- --ignored`.
    #[test]
    #[ignore]
    fn full_dictionary_lookup() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../ccd");
        let mut lib = CcdLibrary::new();
        // Variants first: the file's older copies of the parent amino acids are then replaced
        // by the main dictionary's current definitions.
        if lib.add_file(root.join("aa-variants-v1.cif.gz")).is_err() {
            return;
        }
        lib.add_file(root.join("components.cif.gz"))
            .expect("main dictionary");
        let ala = lib.block_text(&ComponentId::new("ALA")).unwrap();
        assert!(ala.contains("_chem_comp_atom.pdbx_backbone_atom_flag"));
        for id in ["ALA", "HEM", "NAG", "ATP", "ZN", "HOH", "ALA_LSN3"] {
            let component = lib.component(&ComponentId::new(id)).expect(id);
            assert_eq!(component.component_id, id);
        }
    }
}
