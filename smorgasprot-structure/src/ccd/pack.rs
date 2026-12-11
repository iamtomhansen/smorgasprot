//! Indexed CCD packs on disk: one file of gzip members, one per component, plus a plain-text
//! index of where each member starts, so one definition is read with a single seek.
//!
//! ## Summary
//! A [`CcdPack`] is two files on disk:
//! - **Data** (`<name>.cif.gz`): concatenated gzip members, one per component definition, each
//!   carrying its component ID as the gzip file name (RFC 1952 `FNAME`). As a whole it is an
//!   ordinary multi-member gzip, so `zcat` or any CIF reader sees a CCD dictionary.
//! - **Index** (`<name>.cif.gz.idx`): a format line, provenance lines (`# key<TAB>value`, e.g.
//!   the download's source and ETag), a column line, then one row per member:
//!   `ID<TAB>offset<TAB>length<TAB>modified`, giving the member's byte offset and compressed
//!   length in the data file and the definition's `_chem_comp.pdbx_modified_date`.
//!
//! Both are written in pieces: [`CcdPack::append`] adds members and then their rows, and a later
//! row for an ID replaces an earlier one. [`CcdPack::create`] writes a whole pack (e.g. a full
//! dictionary release) in one pass. [`CcdPack::get`] reads one definition; [`CcdPack::open`]
//! loads an index, rebuilding it from the data file if it is missing
//! ([`CcdPack::rebuild_index`]).
//!
//! The packs mirror the individual files served by https://www.wwpdb.org/data/ccd.
//!
//! ## Considerations
//! **Rationale**: This data/index pattern is similar to the system used in `samtools`. This allows
//! random access within a single zipped file, meaning we get the storage of gzipping the CCD (159
//! MB compressed vs. 754 MB uncompressed at time of writing) without needing to decompress it into
//! memory or a temporary file for every read. Keeping a local cache of the CCD is important for
//! high-throughput pipelines, working offline, and avoiding hammering public servers with repeated
//! downloads.
//!
//! **The index comes from the data**: Every member names its component, so the index is derived
//! data and can always be rebuilt. An index that doesn't match its data file is an error, never a
//! wrong definition.
//!
//! **Appended in pieces**: With random access, there is no need to order the definitions. By
//! appending, the local CCD cache is built only as needed and can be updated with new definitions
//! without redownloading the entire CCD. If appending is interrupted, the pack is self-healing:
//! the next append cuts unindexed members from the end of the data file and incomplete rows
//! from the end of the index, and a member is never indexed before it is on disk. This
//! does mean that appending requires a file lock ([`std::fs::File::lock`]), but there is no reason
//! for heavy concurrent writes to the CCD, even on an HPC setup. If there is a collision in IDs,
//! the new data overwrites the old.
//!
//! **Layout**: Block-gzip + index arrangement of BGZF (samtools' `.bgz` files) but with one block
//! per component instead of fixed 64 KB blocks: CCD definitions average ~10 KB, block-sized
//! already, and component-aligned blocks need no virtual offsets.
//!
//! ## References
//! - Deutsch, P. (1996). GZIP file format specification version 4.3 (RFC 1952).
//!   https://doi.org/10.17487/RFC1952
//! - Li, H. et al. (2009). The Sequence Alignment/Map format and SAMtools.
//!   https://doi.org/10.1093/bioinformatics/btp352
//!
//! ## TODO
//! - Evaluate batch lookup (`get_many`) sorting seeks by offset to avoid per-lookup `open` churn.
//! - Evaluate optional `compact()` for append-only packs with many overwritten definitions.
//! 
//! ORIGINAL DOC STRING FOR COMPARISON LATER:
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

use std::collections::BTreeMap;
use std::ffi::OsString;
use std::fs::{File, OpenOptions};
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use super::{ComponentId, modified_date};

/// First line of every index. Increment the number if the row layout ever changes.
const FORMAT_LINE: &str = "# smorgasprot CCD pack index, format 1";

/// Column names, written after the provenance lines for human readers (skipped when parsed).
/// `id`: component ID, `offset`: byte offset in the data file, `length`: compressed length in
/// bytes, `modified`: `_chem_comp.pdbx_modified_date` or `?` if absent.
const COLUMNS_LINE: &str = "id\toffset\tlength\tmodified";

/// Index files are identified by this suffix appended to the data file's name.
const INDEX_SUFFIX: &str = ".idx";

/// Written in the `modified` column when a definition doesn't state its date.
const UNKNOWN_DATE: &str = "?";

/// Where one component's member lies in a pack's data file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PackEntry {
    /// Byte offset of the member's first byte.
    pub offset: u64,
    /// Compressed length of the member in bytes.
    pub length: u64,
    /// The definition's `_chem_comp.pdbx_modified_date` (`YYYY-MM-DD`), if stated.
    pub modified: Option<String>,
}

impl PackEntry {
    /// Byte offset just past the member's data.
    fn end(&self) -> u64 {
        self.offset + self.length
    }
}

/// A parsed index: provenance and the current entry for each component.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PackIndex {
    /// `(key, value)` pairs describing where the pack's contents came from, in file order; tabs
    /// and line breaks within them are written as spaces.
    pub provenance: Vec<(String, String)>,
    /// Each component's current member (the last row written for it).
    pub entries: BTreeMap<ComponentId, PackEntry>,
}

impl PackIndex {
    /// Parses index text. An empty text is an empty index; a row without its newline (cut
    /// short) or that doesn't parse is skipped.
    pub fn parse(text: &str) -> Result<Self, String> {
        let mut index = Self::default();
        let mut lines = text.split_inclusive('\n');
        match lines.next() {
            None => return Ok(index),
            Some(first) if first.trim_end() == FORMAT_LINE => {}
            Some(first) => {
                return Err(format!(
                    "not a CCD pack index (first line: {:?})",
                    first.trim_end()
                ));
            }
        }
        for line in lines {
            let Some(line) = line.strip_suffix('\n') else {
                continue;
            };
            if let Some(meta) = line.strip_prefix("# ") {
                if let Some((key, value)) = meta.split_once('\t') {
                    index.provenance.push((key.to_owned(), value.to_owned()));
                }
            } else if let Some((id, entry)) = parse_row(line) {
                index.entries.insert(id, entry);
            }
        }
        Ok(index)
    }

    /// The format, provenance, and column lines that open an index file.
    fn header_text(&self) -> String {
        let mut text = format!("{FORMAT_LINE}\n");
        for (key, value) in &self.provenance {
            text.push_str(&format!("# {key}\t{value}\n"));
        }
        text.push_str(COLUMNS_LINE);
        text.push('\n');
        text
    }

    /// Byte offset just past the last indexed member (0 for an empty index).
    fn indexed_end(&self) -> u64 {
        self.entries.values().map(PackEntry::end).max().unwrap_or(0)
    }
}

/// File identity used by [`CcdPack::refresh`] to notice changes by other writers.
type FileStamp = (u64, Option<std::time::SystemTime>);

/// Length and modification time of `path`, or `None` if it doesn't exist / can't be stat'd.
fn file_stamp(path: &Path) -> Option<FileStamp> {
    let meta = std::fs::metadata(path).ok()?;
    Some((meta.len(), meta.modified().ok()))
}

/// Removes `path` if it exists, ignoring `NotFound`.
fn remove_if_exists(path: &Path) -> std::io::Result<()> {
    match std::fs::remove_file(path) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        other => other,
    }
}

/// A pack on disk and its loaded index.
#[derive(Clone, Debug)]
pub struct CcdPack {
    /// The data file (`<name>.cif.gz`).
    data_path: PathBuf,
    /// The index file (`<name>.cif.gz.idx`).
    index_path: PathBuf,
    /// The index as last read or written by this handle.
    index: PackIndex,
    /// Size and mtime of the index file when `index` was read, so changes can be noticed.
    index_stamp: Option<FileStamp>,
}

impl CcdPack {
    /// The index file belonging to the data file `data_path`.
    pub fn index_path_for(data_path: &Path) -> PathBuf {
        with_suffix(data_path, INDEX_SUFFIX)
    }

    /// Opens the pack whose data file is `data_path`. Its index is read; if only the data file
    /// exists the index is rebuilt from it; if neither exists the pack is empty, and its files
    /// are created by the first [`Self::append`].
    pub fn open(data_path: impl Into<PathBuf>) -> Result<Self, String> {
        let data_path = data_path.into();
        let index_path = Self::index_path_for(&data_path);
        match std::fs::read_to_string(&index_path) {
            Ok(text) => {
                let index = PackIndex::parse(&text)
                    .map_err(|e| format!("{}: {e}", index_path.display()))?;
                let index_stamp = file_stamp(&index_path);
                Ok(Self { data_path, index_path, index, index_stamp })
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                if data_path.exists() {
                    Self::rebuild_index(data_path)
                } else {
                    Ok(Self {
                        data_path,
                        index_path,
                        index: PackIndex::default(),
                        index_stamp: None,
                    })
                }
            }
            Err(e) => Err(format!("Failed to read {}: {e}", index_path.display())),
        }
    }

    /// The data file's path.
    pub fn data_path(&self) -> &Path {
        &self.data_path
    }

    /// The loaded [`PackIndex`].
    pub fn index(&self) -> &PackIndex {
        &self.index
    }

    /// `id`'s entry, if the pack holds it.
    pub fn entry(&self, id: &ComponentId) -> Option<&PackEntry> {
        self.index.entries.get(id)
    }

    /// Number of components in the pack.
    pub fn len(&self) -> usize {
        self.index.entries.len()
    }

    /// True if the pack holds no components.
    pub fn is_empty(&self) -> bool {
        self.index.entries.is_empty()
    }

    /// Reads `id`'s definition (its verbatim `data_` block), or `None` if the pack doesn't
    /// hold it.
    pub fn get(&self, id: &ComponentId) -> Result<Option<String>, String> {
        let Some(entry) = self.index.entries.get(id) else {
            return Ok(None);
        };
        let fail = |e: std::io::Error| {
            format!("Failed to read {id} from {}: {e}", self.data_path.display())
        };
        let mut file = File::open(&self.data_path).map_err(fail)?;
        file.seek(SeekFrom::Start(entry.offset)).map_err(fail)?;
        let length =
            usize::try_from(entry.length).map_err(|_| format!("{id}'s member is too large"))?;
        let mut member = vec![0; length];
        file.read_exact(&mut member).map_err(fail)?;
        decode_member(id, &member).map(Some)
    }

    /// Re-reads the index if another writer has changed it since it was read. Returns whether
    /// it was re-read.
    pub fn refresh(&mut self) -> Result<bool, String> {
        if file_stamp(&self.index_path) == self.index_stamp {
            return Ok(false);
        }
        *self = Self::open(self.data_path.clone())?;
        Ok(true)
    }

    /// Appends definitions (`(ID, verbatim data_ block)`), each replacing any earlier one for
    /// its ID. Returns how many were appended.
    pub fn append<'b>(
        &mut self,
        blocks: impl IntoIterator<Item = (&'b ComponentId, &'b str)>,
    ) -> Result<usize, String> {
        let data_name = self.data_path.display().to_string();
        let index_name = self.index_path.display().to_string();

        // 1. Lock the index, then re-read it: other writers may have appended since it was read.
        let mut index_file = OpenOptions::new()
            .read(true)
            .append(true)
            .create(true)
            .open(&self.index_path)
            .map_err(|e| format!("Failed to open {index_name}: {e}"))?;
        index_file.lock().map_err(|e| format!("Failed to lock {index_name}: {e}"))?;
        let mut text = String::new();
        index_file
            .read_to_string(&mut text)
            .map_err(|e| format!("Failed to read {index_name}: {e}"))?;
        if !text.ends_with('\n') {
            // An interrupted write left a line without its newline: cut it away, since a row
            // stopped inside its last field could otherwise be closed into a valid-looking one.
            let complete = text.rfind('\n').map_or(0, |i| i + 1);
            index_file
                .set_len(complete as u64)
                .map_err(|e| format!("Failed to repair {index_name}: {e}"))?;
            text.truncate(complete);
        }
        self.index = PackIndex::parse(&text).map_err(|e| format!("{index_name}: {e}"))?;

        // 2. Cut the data file back to the end of the last indexed member.
        let fail = |e: std::io::Error| format!("Failed to write {data_name}: {e}");
        let mut data = OpenOptions::new()
            .read(true)
            .write(true)
            .create(true)
            .truncate(false)
            .open(&self.data_path)
            .map_err(fail)?;
        let end = self.index.indexed_end();
        let len = data.metadata().map_err(fail)?.len();
        if len < end {
            return Err(format!(
                "{data_name} is shorter than its index says; delete {index_name} to rebuild it"
            ));
        }
        if len > end {
            data.set_len(end).map_err(fail)?;
        }
        data.seek(SeekFrom::Start(end)).map_err(fail)?;

        // 3. Write the members and make them durable before any row points at them.
        let mut rows = String::new();
        let mut added = Vec::new();
        let mut offset = end;
        for (id, block) in blocks {
            let member = encode_member(id, block)?;
            data.write_all(&member).map_err(fail)?;
            let entry = PackEntry {
                offset,
                length: member.len() as u64,
                modified: modified_date(block).map(str::to_owned),
            };
            offset = entry.end();
            rows.push_str(&row(id, &entry));
            added.push((id.clone(), entry));
        }
        data.sync_data().map_err(fail)?;

        // 4. Append the rows, after a header if the index is new.
        let mut out = if text.is_empty() { self.index.header_text() } else { String::new() };
        out.push_str(&rows);
        index_file
            .write_all(out.as_bytes())
            .map_err(|e| format!("Failed to write {index_name}: {e}"))?;
        index_file.sync_data().map_err(|e| format!("Failed to write {index_name}: {e}"))?;
        self.index_stamp = file_stamp(&self.index_path);
        let count = added.len();
        self.index.entries.extend(added);
        Ok(count)
    }

    /// Writes a new pack at `data_path` from `blocks` (as [`super::CcdBlocks`] yields them),
    /// replacing any pack there once complete. Stops with an error, leaving any old pack in
    /// place, if a block fails to read or `cancelled` returns true.
    pub fn create(
        data_path: impl Into<PathBuf>,
        provenance: Vec<(String, String)>,
        blocks: impl IntoIterator<Item = Result<(ComponentId, String), String>>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self, String> {
        let data_path = data_path.into();
        let index_path = Self::index_path_for(&data_path);
        let tmp_data = with_suffix(&data_path, &format!(".tmp{}", std::process::id()));
        let tmp_index = Self::index_path_for(&tmp_data);

        // 1. Write both files under temporary names (atomic write).
        let index = match write_pack(&tmp_data, &tmp_index, provenance, blocks, cancelled) {
            Ok(done) => done,
            Err(e) => {
                let _ = std::fs::remove_file(&tmp_data);
                let _ = std::fs::remove_file(&tmp_index);
                return Err(e);
            }
        };

        // 2. Remove old files, swap in new ones. To be extra safe, remove index before data, then
        //    write the data before the index, so the index never goes out of sync.
        let fail = |e: std::io::Error| format!("Failed to replace {}: {e}", data_path.display());
        remove_if_exists(&index_path).map_err(fail)?;
        remove_if_exists(&data_path).map_err(fail)?;
        std::fs::rename(&tmp_data, &data_path).map_err(fail)?;
        std::fs::rename(&tmp_index, &index_path).map_err(fail)?;
        let index_stamp = file_stamp(&index_path);
        Ok(Self { data_path, index_path, index, index_stamp })
    }

    /// Rebuilds the index of the data file `data_path` by reading every member's gzip name,
    /// and writes it next to the data. Reading stops at the first damaged member; the members
    /// before it are indexed, and the next append cuts the rest away.
    pub fn rebuild_index(data_path: impl Into<PathBuf>) -> Result<Self, String> {
        let data_path = data_path.into();
        let index_path = Self::index_path_for(&data_path);
        let fail = |e: std::io::Error| format!("Failed to read {}: {e}", data_path.display());
        let file = File::open(&data_path).map_err(fail)?;
        let total = file.metadata().map_err(fail)?.len();
        let mut reader = BufReader::new(file);

        // 1. Walk the members; each one ends where the decoder stopped reading.
        let mut index = PackIndex::default();
        let mut offset = 0;
        while offset < total {
            let mut decoder = flate2::bufread::GzDecoder::new(&mut reader);
            let mut text = String::new();
            if decoder.read_to_string(&mut text).is_err() {
                break;
            }
            let id = decoder
                .header()
                .and_then(|h| h.filename())
                .and_then(|name| std::str::from_utf8(name).ok());
            let id = id.map(ComponentId::new);
            let end = reader.stream_position().map_err(fail)?;
            if let Some(id) = id {
                let entry = PackEntry {
                    offset,
                    length: end - offset,
                    modified: modified_date(&text).map(str::to_owned),
                };
                index.entries.insert(id, entry);
            }
            offset = end;
        }

        // 2. Write the index, rows in file order.
        let mut rows: Vec<(&ComponentId, &PackEntry)> = index.entries.iter().collect();
        rows.sort_by_key(|(_, entry)| entry.offset);
        let mut text = index.header_text();
        for (id, entry) in rows {
            text.push_str(&row(id, entry));
        }
        let tmp_index = with_suffix(&index_path, &format!(".tmp{}", std::process::id()));
        let written = std::fs::write(&tmp_index, &text)
            .and_then(|()| remove_if_exists(&index_path))
            .and_then(|()| std::fs::rename(&tmp_index, &index_path));
        written.map_err(|e| format!("Failed to write {}: {e}", index_path.display()))?;
        let index_stamp = file_stamp(&index_path);
        Ok(Self { data_path, index_path, index, index_stamp })
    }
}

/// Writes a complete pack to `data_path` and `index_path`, returning its index.
fn write_pack(
    data_path: &Path,
    index_path: &Path,
    provenance: Vec<(String, String)>,
    blocks: impl IntoIterator<Item = Result<(ComponentId, String), String>>,
    cancelled: impl Fn() -> bool,
) -> Result<PackIndex, String> {
    let fail = |e: std::io::Error| format!("Failed to write {}: {e}", data_path.display());
    let mut data = BufWriter::new(File::create(data_path).map_err(fail)?);
    let provenance =
        provenance.iter().map(|(key, value)| (one_line(key), one_line(value))).collect();
    let mut index = PackIndex { provenance, entries: BTreeMap::new() };
    let mut text = index.header_text();
    let mut offset = 0;
    for block in blocks {
        if cancelled() {
            return Err("cancelled".to_owned());
        }
        let (id, block) = block?;
        let member = encode_member(&id, &block)?;
        data.write_all(&member).map_err(fail)?;
        let entry = PackEntry {
            offset,
            length: member.len() as u64,
            modified: modified_date(&block).map(str::to_owned),
        };
        offset = entry.end();
        text.push_str(&row(&id, &entry));
        index.entries.insert(id, entry);
    }
    let data = data.into_inner().map_err(|e| fail(e.into_error()))?;
    data.sync_all().map_err(fail)?;
    let index_fail = |e: std::io::Error| format!("Failed to write {}: {e}", index_path.display());
    let mut index_file = File::create(index_path).map_err(index_fail)?;
    index_file.write_all(text.as_bytes()).map_err(index_fail)?;
    index_file.sync_all().map_err(index_fail)?;
    Ok(index)
}

/// Compresses one definition into a gzip member named for its component.
fn encode_member(id: &ComponentId, block: &str) -> Result<Vec<u8>, String> {
    let mut gz = flate2::GzBuilder::new()
        .filename(id.as_str())
        .write(Vec::new(), flate2::Compression::default());
    gz.write_all(block.as_bytes())
        .and_then(|()| gz.finish())
        .map_err(|e| format!("Failed to compress {id}: {e}"))
}

/// Decompresses one member, checking that it is `id`'s.
fn decode_member(id: &ComponentId, member: &[u8]) -> Result<String, String> {
    let mut decoder = flate2::read::GzDecoder::new(member);
    let mut text = String::new();
    decoder.read_to_string(&mut text).map_err(|e| format!("Failed to decompress {id}: {e}"))?;
    let name = decoder.header().and_then(|h| h.filename());
    if name != Some(id.as_str().as_bytes()) {
        return Err(format!(
            "The pack's entry for {id} points at another component. Rebuild its index."
        ));
    }
    Ok(text)
}

/// One index row, with its newline.
fn row(id: &ComponentId, entry: &PackEntry) -> String {
    let modified = entry.modified.as_deref().unwrap_or(UNKNOWN_DATE);
    format!("{id}\t{}\t{}\t{modified}\n", entry.offset, entry.length)
}

/// Parses one index row (without its newline); `None` for anything else, e.g. the column line.
fn parse_row(line: &str) -> Option<(ComponentId, PackEntry)> {
    let mut fields = line.split('\t');
    let (id, offset, length, modified) =
        (fields.next()?, fields.next()?, fields.next()?, fields.next()?);
    if fields.next().is_some() || id.is_empty() {
        return None;
    }
    let modified = (modified != UNKNOWN_DATE).then(|| modified.to_owned());
    let entry =
        PackEntry { offset: offset.parse().ok()?, length: length.parse().ok()?, modified };
    Some((ComponentId::new(id), entry))
}

/// `text` with tabs and line breaks replaced by spaces, so it fits one provenance field.
fn one_line(text: &str) -> String {
    text.replace(['\t', '\n', '\r'], " ")
}

/// `path` with `suffix` appended to its file name.
fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut name: OsString = path.as_os_str().to_owned();
    name.push(suffix);
    name.into()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ccd::{CcdBlocks, CcdLibrary};

    const GLY: &str = "data_GLY\n_chem_comp.id GLY\n_chem_comp.pdbx_modified_date 2023-11-03\n";
    const HOH: &str = "data_HOH\n_chem_comp.id HOH\n_chem_comp.pdbx_modified_date ?\n";
    const HOH_NEW: &str = "data_HOH\n_chem_comp.id HOH\n_chem_comp.pdbx_modified_date 2025-01-01\n";

    /// A fresh directory for one test, removed when dropped.
    struct TempDir(PathBuf);

    impl TempDir {
        fn new(name: &str) -> Self {
            let dir = std::env::temp_dir()
                .join(format!("smorgasprot-pack-{name}-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(&dir).unwrap();
            Self(dir)
        }

        fn pack(&self) -> PathBuf {
            self.0.join("test.cif.gz")
        }
    }

    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn id(text: &str) -> ComponentId {
        ComponentId::new(text)
    }

    fn blocks(text: &str) -> Vec<Result<(ComponentId, String), String>> {
        CcdBlocks::new("test", text.as_bytes()).unwrap().collect()
    }

    #[test]
    fn created_packs_read_back_with_provenance_and_dates() {
        let dir = TempDir::new("create");
        let provenance = vec![("source".to_owned(), "test\twith tab".to_owned())];
        let pack = CcdPack::create(
            dir.pack(),
            provenance,
            blocks(&format!("{GLY}{HOH}")),
            || false,
        )
        .unwrap();
        assert_eq!(pack.get(&id("GLY")).unwrap().as_deref(), Some(GLY));
        assert_eq!(pack.get(&id("HEM")).unwrap(), None);
        assert_eq!(pack.entry(&id("GLY")).unwrap().modified.as_deref(), Some("2023-11-03"));
        assert_eq!(pack.entry(&id("HOH")).unwrap().modified, None);

        let reopened = CcdPack::open(dir.pack()).unwrap();
        assert_eq!(reopened.index(), pack.index());
        assert_eq!(
            reopened.index().provenance,
            [("source".to_owned(), "test with tab".to_owned())]
        );
    }

    #[test]
    fn data_files_read_as_ordinary_ccd_text() {
        let dir = TempDir::new("plain");
        CcdPack::create(dir.pack(), Vec::new(), blocks(&format!("{GLY}{HOH}")), || false).unwrap();
        let mut lib = CcdLibrary::new();
        assert_eq!(lib.add_file(dir.pack()), Ok(2));
        assert_eq!(lib.block_text(&id("HOH")), Some(HOH));
    }

    #[test]
    fn appends_replace_earlier_definitions_and_reach_other_handles() {
        let dir = TempDir::new("append");
        let mut writer = CcdPack::open(dir.pack()).unwrap();
        assert!(writer.is_empty());
        let mut reader = CcdPack::open(dir.pack()).unwrap();
        assert_eq!(writer.append([(&id("GLY"), GLY), (&id("HOH"), HOH)]), Ok(2));
        assert_eq!(writer.append([(&id("HOH"), HOH_NEW)]), Ok(1));
        assert_eq!(writer.get(&id("HOH")).unwrap().as_deref(), Some(HOH_NEW));

        assert_eq!(reader.get(&id("GLY")).unwrap(), None);
        assert_eq!(reader.refresh(), Ok(true));
        assert_eq!(reader.get(&id("HOH")).unwrap().as_deref(), Some(HOH_NEW));
        assert_eq!(reader.len(), 2);
    }

    #[test]
    fn interrupted_appends_are_cut_away() {
        let dir = TempDir::new("crash");
        let mut pack = CcdPack::open(dir.pack()).unwrap();
        pack.append([(&id("GLY"), GLY)]).unwrap();

        // An unindexed partial member in the data, and a cut-short row in the index.
        let mut data = OpenOptions::new().append(true).open(dir.pack()).unwrap();
        data.write_all(&[0x1f, 0x8b, 0x08, 0x00, 0x01]).unwrap();
        let mut index = OpenOptions::new()
            .append(true)
            .open(CcdPack::index_path_for(&dir.pack()))
            .unwrap();
        index.write_all(b"HOH\t12").unwrap();

        pack.append([(&id("HOH"), HOH)]).unwrap();
        let reopened = CcdPack::open(dir.pack()).unwrap();
        assert_eq!(reopened.get(&id("GLY")).unwrap().as_deref(), Some(GLY));
        assert_eq!(reopened.get(&id("HOH")).unwrap().as_deref(), Some(HOH));
        assert_eq!(
            CcdPack::rebuild_index(dir.pack()).unwrap().index().entries,
            reopened.index().entries
        );
    }

    #[test]
    fn rows_cut_short_never_point_at_later_members() {
        let dir = TempDir::new("cut-row");
        let mut pack = CcdPack::open(dir.pack()).unwrap();
        pack.append([(&id("GLY"), GLY)]).unwrap();

        // HOH's member reached the disk but its row stopped inside the date: offset and length
        // are complete, so the fragment parses once anything closes it with a newline.
        let end = std::fs::metadata(dir.pack()).unwrap().len();
        let member = encode_member(&id("HOH"), HOH_NEW).unwrap();
        let mut data = OpenOptions::new().append(true).open(dir.pack()).unwrap();
        data.write_all(&member).unwrap();
        let mut index = OpenOptions::new()
            .append(true)
            .open(CcdPack::index_path_for(&dir.pack()))
            .unwrap();
        write!(index, "HOH\t{end}\t{}\t2025-0", member.len()).unwrap();

        // The next append reuses HOH's unindexed space for NAG.
        let nag = "data_NAG\n_chem_comp.id NAG\n_chem_comp.pdbx_modified_date 2020-07-17\n";
        pack.append([(&id("NAG"), nag)]).unwrap();
        let reopened = CcdPack::open(dir.pack()).unwrap();
        assert_eq!(reopened.get(&id("HOH")), Ok(None));
        assert_eq!(reopened.get(&id("NAG")).unwrap().as_deref(), Some(nag));
        assert_eq!(reopened.index().entries, pack.index().entries);
    }

    #[test]
    fn lost_indexes_are_rebuilt_from_member_names() {
        let dir = TempDir::new("rebuild");
        let mut pack = CcdPack::open(dir.pack()).unwrap();
        pack.append([(&id("GLY"), GLY), (&id("HOH"), HOH)]).unwrap();
        pack.append([(&id("HOH"), HOH_NEW)]).unwrap();
        std::fs::remove_file(CcdPack::index_path_for(&dir.pack())).unwrap();

        let rebuilt = CcdPack::open(dir.pack()).unwrap();
        assert_eq!(rebuilt.index().entries, pack.index().entries);
        assert_eq!(rebuilt.get(&id("HOH")).unwrap().as_deref(), Some(HOH_NEW));
        assert!(CcdPack::index_path_for(&dir.pack()).is_file());
    }

    #[test]
    fn mismatched_indexes_are_errors_not_wrong_definitions() {
        let dir = TempDir::new("mismatch");
        let mut pack = CcdPack::open(dir.pack()).unwrap();
        pack.append([(&id("GLY"), GLY), (&id("HOH"), HOH)]).unwrap();
        let gly = pack.entry(&id("GLY")).unwrap().clone();
        pack.index.entries.insert(id("HOH"), gly);
        assert!(pack.get(&id("HOH")).is_err());
    }

    #[test]
    fn failed_creates_leave_the_old_pack() {
        let dir = TempDir::new("cancel");
        CcdPack::create(dir.pack(), Vec::new(), blocks(GLY), || false).unwrap();
        assert!(CcdPack::create(dir.pack(), Vec::new(), blocks(HOH), || true).is_err());
        let pack = CcdPack::open(dir.pack()).unwrap();
        assert_eq!(pack.get(&id("GLY")).unwrap().as_deref(), Some(GLY));
        assert_eq!(std::fs::read_dir(&dir.0).unwrap().count(), 2);
    }

    /// The full development dictionary in `ccd/` (gitignored; skipped silently when absent) as
    /// one pack, variants first so the main dictionary's parent amino acids win. Run with
    /// `cargo test --release -p smorgasprot-structure -- --ignored`.
    #[test]
    #[ignore]
    fn full_dictionary_pack() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../ccd");
        let (Ok(variants), Ok(main)) = (
            File::open(root.join("aa-variants-v1.cif.gz")),
            File::open(root.join("components.cif.gz")),
        ) else {
            return;
        };
        let dir = TempDir::new("full");
        let all = CcdBlocks::new("variants", variants)
            .unwrap()
            .chain(CcdBlocks::new("main", main).unwrap());
        CcdPack::create(dir.pack(), Vec::new(), all, || false).unwrap();
        let pack = CcdPack::open(dir.pack()).unwrap();
        for id in ["HEM", "NAG", "ZN", "A1AAA"].map(id) {
            assert!(pack.get(&id).unwrap().is_some(), "{id}");
        }
        let ala = pack.get(&id("ALA")).unwrap().unwrap();
        assert!(ala.contains("_chem_comp_atom.pdbx_backbone_atom_flag"));
        assert!(pack.get(&id("ALA_LSN3")).unwrap().is_some());
        assert!(pack.len() > 52_000);
    }
}
