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
//! dictionary release) in one pass. [`CcdPack::get`] reads one definition and
//! [`CcdPack::get_many`] fetches a batch in one file-open pass sorted by file offset for
//! sequential disk I/O. [`CcdPack::open`] loads an index, rebuilding it from the data file if it
//! is missing ([`CcdPack::rebuild_index`]). [`CcdPack::compact`] reclaims shadowed gzip members
//! from append-only packs without decompressing or recompressing live entries.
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
//! the new data overwrites the old, and [`CcdPack::compact`] can reclaim shadowed space if needed.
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
//! - Mirror `# key<TAB>value` provenance headers in member 0's RFC 1952 `FCOMMENT` so
//!   [`CcdPack::rebuild_index`] preserves provenance alongside entries (increasingly useful once
//!   packs hold harvested custom definitions).

use std::collections::{BTreeMap, HashSet};
use std::ffi::OsString;
use std::fs::{File, OpenOptions};
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::error::{Result, StructureError};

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

/// Process-wide sequence counter making temporary pack filenames unique across concurrent threads.
static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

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
    pub fn parse(text: &str) -> Result<Self> {
        Self::parse_with_count(text).map(|(index, _)| index)
    }

    /// Parses index text and also returns the total number of valid data rows seen (including
    /// shadowed rows superseded by later updates for the same ID).
    fn parse_with_count(text: &str) -> Result<(Self, usize)> {
        let mut index = Self::default();
        let mut row_count = 0usize;
        let mut lines = text.split_inclusive('\n');
        match lines.next() {
            None => return Ok((index, 0)),
            Some(first) if first.trim_end() == FORMAT_LINE => {}
            Some(first) => {
                return Err(StructureError::CcdPack {
                    path: None,
                    message: format!("not a CCD pack index (first line: {:?})", first.trim_end()),
                });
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
                row_count += 1;
            }
        }
        Ok((index, row_count))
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

/// Atomically replaces `dst` with `tmp`. On POSIX, `rename` replaces an existing destination
/// atomically without unlinking first; Windows requires removing an existing target beforehand.
fn replace_file(tmp: &Path, dst: &Path) -> std::io::Result<()> {
    #[cfg(windows)]
    remove_if_exists(dst)?;
    std::fs::rename(tmp, dst)
}

/// Produces a temp sibling path unique across both processes and concurrent threads.
fn unique_temp_path(base: &Path) -> PathBuf {
    let seq = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    with_suffix(base, &format!(".tmp{}-{seq}", std::process::id()))
}

/// Wraps an I/O error with its associated filesystem path.
#[inline]
fn io_err(path: &Path, source: std::io::Error) -> StructureError {
    StructureError::Io { path: Some(path.to_path_buf()), source }
}

/// Attaches `path` to a [`StructureError::CcdPack`] that doesn't yet carry one.
fn with_pack_path(path: &Path, err: StructureError) -> StructureError {
    match err {
        StructureError::CcdPack { path: None, message } => {
            StructureError::CcdPack { path: Some(path.to_path_buf()), message }
        }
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
    pub fn open(data_path: impl Into<PathBuf>) -> Result<Self> {
        let data_path = data_path.into();
        let index_path = Self::index_path_for(&data_path);
        match std::fs::read_to_string(&index_path) {
            Ok(text) => {
                let index = PackIndex::parse(&text).map_err(|e| with_pack_path(&index_path, e))?;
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
            Err(e) => Err(io_err(&index_path, e)),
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
    /// hold it. For loading multiple components at once, prefer [`Self::get_many`] to open the
    /// data file once and perform sequential offset-sorted reads.
    pub fn get(&self, id: &ComponentId) -> Result<Option<String>> {
        let Some(entry) = self.index.entries.get(id) else {
            return Ok(None);
        };
        let mut file = File::open(&self.data_path).map_err(|e| io_err(&self.data_path, e))?;
        let mut buf = Vec::new();
        read_member(&mut file, &self.data_path, &mut buf, id, entry).map(Some)
    }

    /// Reads a batch of component definitions in one file-open pass, sorting disk seeks by byte
    /// offset for sequential I/O and reusing a single read buffer across members.
    ///
    /// Duplicate IDs in `ids` are read once; IDs not present in the pack are omitted from the
    /// returned map. If none of `ids` are present, the data file is not opened.
    pub fn get_many<'a>(
        &self,
        ids: impl IntoIterator<Item = &'a ComponentId>,
    ) -> Result<BTreeMap<ComponentId, String>> {
        // 1. Deduplicate requested IDs and collect indexed entries.
        let mut seen = HashSet::new();
        let mut hits: Vec<(&ComponentId, &PackEntry)> = Vec::new();
        for id in ids {
            if seen.insert(id)
                && let Some(entry) = self.index.entries.get(id)
            {
                hits.push((id, entry));
            }
        }
        if hits.is_empty() {
            return Ok(BTreeMap::new());
        }

        // 2. Sort by byte offset so all seeks move strictly forward through the data file.
        hits.sort_unstable_by_key(|(_, entry)| entry.offset);

        // 3. Open the data file once and stream through all requested members.
        let mut file = File::open(&self.data_path).map_err(|e| io_err(&self.data_path, e))?;
        let mut buf = Vec::new();
        let mut out = BTreeMap::new();
        for (id, entry) in hits {
            let text = read_member(&mut file, &self.data_path, &mut buf, id, entry)?;
            out.insert(id.clone(), text);
        }
        Ok(out)
    }

    /// Re-reads the index if another writer has changed it since it was read. Returns whether
    /// it was re-read.
    pub fn refresh(&mut self) -> Result<bool> {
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
    ) -> Result<usize> {
        // 1. Lock the index, then re-read it: other writers may have appended since it was read.
        let mut index_file = OpenOptions::new()
            .read(true)
            .append(true)
            .create(true)
            .open(&self.index_path)
            .map_err(|e| io_err(&self.index_path, e))?;
        index_file.lock().map_err(|e| io_err(&self.index_path, e))?;
        let mut text = String::new();
        index_file.read_to_string(&mut text).map_err(|e| io_err(&self.index_path, e))?;
        if !text.ends_with('\n') {
            // An interrupted write left a line without its newline: cut it away, since a row
            // stopped inside its last field could otherwise be closed into a valid-looking one.
            let complete = text.rfind('\n').map_or(0, |i| i + 1);
            index_file
                .set_len(complete as u64)
                .map_err(|e| io_err(&self.index_path, e))?;
            text.truncate(complete);
        }
        self.index = PackIndex::parse(&text).map_err(|e| with_pack_path(&self.index_path, e))?;

        // 2. Cut the data file back to the end of the last indexed member.
        let mut data = OpenOptions::new()
            .read(true)
            .write(true)
            .create(true)
            .truncate(false)
            .open(&self.data_path)
            .map_err(|e| io_err(&self.data_path, e))?;
        let end = self.index.indexed_end();
        let len = data.metadata().map_err(|e| io_err(&self.data_path, e))?.len();
        if len < end {
            return Err(StructureError::CcdPack {
                path: Some(self.data_path.clone()),
                message: format!(
                    "data file is shorter than its index says; delete {} to rebuild it",
                    self.index_path.display()
                ),
            });
        }
        if len > end {
            data.set_len(end).map_err(|e| io_err(&self.data_path, e))?;
        }
        data.seek(SeekFrom::Start(end)).map_err(|e| io_err(&self.data_path, e))?;

        // 3. Write the members and make them durable before any row points at them.
        let mut rows = String::new();
        let mut added = Vec::new();
        let mut offset = end;
        for (id, block) in blocks {
            let member = encode_member(id, block)?;
            data.write_all(&member).map_err(|e| io_err(&self.data_path, e))?;
            let entry = PackEntry {
                offset,
                length: member.len() as u64,
                modified: modified_date(block).map(str::to_owned),
            };
            offset = entry.end();
            rows.push_str(&row(id, &entry));
            added.push((id.clone(), entry));
        }
        data.sync_data().map_err(|e| io_err(&self.data_path, e))?;

        // 4. Append the rows, after a header if the index is new.
        let mut out = if text.is_empty() { self.index.header_text() } else { String::new() };
        out.push_str(&rows);
        index_file.write_all(out.as_bytes()).map_err(|e| io_err(&self.index_path, e))?;
        index_file.sync_data().map_err(|e| io_err(&self.index_path, e))?;
        self.index_stamp = file_stamp(&self.index_path);
        let count = added.len();
        self.index.entries.extend(added);
        Ok(count)
    }

    /// Rewrites the pack containing only live members, reclaiming space from overwritten
    /// definitions and shadowed index rows in append-only packs.
    ///
    /// Live gzip members are copied verbatim without decompressing or recompressing. Preserves
    /// provenance headers and `modified` dates. Returns the number of bytes reclaimed from the
    /// data file (`0` if the pack was already compact or empty).
    pub fn compact(&mut self) -> Result<u64> {
        if !self.data_path.exists() && !self.index_path.exists() {
            return Ok(0);
        }

        // 1. Lock and re-read the index so concurrent appends are never dropped.
        let mut index_file = OpenOptions::new()
            .read(true)
            .write(true)
            .open(&self.index_path)
            .map_err(|e| io_err(&self.index_path, e))?;
        index_file.lock().map_err(|e| io_err(&self.index_path, e))?;
        let mut text = String::new();
        index_file.read_to_string(&mut text).map_err(|e| io_err(&self.index_path, e))?;
        let (current_index, row_count) =
            PackIndex::parse_with_count(&text).map_err(|e| with_pack_path(&self.index_path, e))?;

        let mut src = File::open(&self.data_path).map_err(|e| io_err(&self.data_path, e))?;
        let old_len = src.metadata().map_err(|e| io_err(&self.data_path, e))?.len();
        let live_bytes: u64 = current_index.entries.values().map(|e| e.length).sum();

        // Fast path: data file has no dead bytes and index has no shadowed rows.
        if live_bytes == old_len && row_count == current_index.entries.len() {
            self.index = current_index;
            self.index_stamp = file_stamp(&self.index_path);
            return Ok(0);
        }

        // 2. Copy live compressed members in ascending offset order into temp sibling files.
        let tmp_data = unique_temp_path(&self.data_path);
        let tmp_index = Self::index_path_for(&tmp_data);
        let copy_result = (|| -> Result<(PackIndex, u64)> {
            let mut dst =
                BufWriter::new(File::create(&tmp_data).map_err(|e| io_err(&tmp_data, e))?);
            let mut live: Vec<(&ComponentId, &PackEntry)> = current_index.entries.iter().collect();
            live.sort_unstable_by_key(|(_, entry)| entry.offset);

            let mut new_index =
                PackIndex { provenance: current_index.provenance.clone(), entries: BTreeMap::new() };
            let mut idx_text = new_index.header_text();
            let mut buf = Vec::new();
            let mut offset = 0u64;

            for (id, entry) in live {
                let length = usize::try_from(entry.length).map_err(|_| {
                    StructureError::CcdPack {
                        path: Some(self.data_path.clone()),
                        message: format!("{id}'s member is too large"),
                    }
                })?;
                buf.resize(length, 0);
                src.seek(SeekFrom::Start(entry.offset))
                    .map_err(|e| io_err(&self.data_path, e))?;
                src.read_exact(&mut buf).map_err(|e| io_err(&self.data_path, e))?;
                dst.write_all(&buf).map_err(|e| io_err(&tmp_data, e))?;

                let new_entry = PackEntry {
                    offset,
                    length: entry.length,
                    modified: entry.modified.clone(),
                };
                offset = new_entry.end();
                idx_text.push_str(&row(id, &new_entry));
                new_index.entries.insert(id.clone(), new_entry);
            }

            let dst = dst.into_inner().map_err(|e| io_err(&tmp_data, e.into_error()))?;
            dst.sync_all().map_err(|e| io_err(&tmp_data, e))?;

            let mut idx_out = File::create(&tmp_index).map_err(|e| io_err(&tmp_index, e))?;
            idx_out.write_all(idx_text.as_bytes()).map_err(|e| io_err(&tmp_index, e))?;
            idx_out.sync_all().map_err(|e| io_err(&tmp_index, e))?;
            Ok((new_index, offset))
        })();

        let (new_index, new_len) = match copy_result {
            Ok(done) => done,
            Err(e) => {
                let _ = std::fs::remove_file(&tmp_data);
                let _ = std::fs::remove_file(&tmp_index);
                return Err(e);
            }
        };

        // 3. Swap in compacted files (remove index before replacing data so no reader pairs an
        //    old index with the rewritten data file).
        drop(src);
        #[cfg(windows)]
        drop(index_file);

        remove_if_exists(&self.index_path).map_err(|e| io_err(&self.index_path, e))?;
        replace_file(&tmp_data, &self.data_path).map_err(|e| io_err(&self.data_path, e))?;
        replace_file(&tmp_index, &self.index_path).map_err(|e| io_err(&self.index_path, e))?;
        #[cfg(not(windows))]
        drop(index_file);

        self.index = new_index;
        self.index_stamp = file_stamp(&self.index_path);
        Ok(old_len.saturating_sub(new_len))
    }

    /// Writes a new pack at `data_path` from `blocks` (as [`super::CcdBlocks`] yields them),
    /// replacing any pack there once complete. Stops with an error (or
    /// [`StructureError::Cancelled`] when `cancelled` returns true), leaving any old pack intact.
    pub fn create(
        data_path: impl Into<PathBuf>,
        provenance: Vec<(String, String)>,
        blocks: impl IntoIterator<Item = Result<(ComponentId, String)>>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        let data_path = data_path.into();
        let index_path = Self::index_path_for(&data_path);
        let tmp_data = unique_temp_path(&data_path);
        let tmp_index = Self::index_path_for(&tmp_data);

        // 1. Write both files under thread-unique temporary names.
        let index = match write_pack(&tmp_data, &tmp_index, provenance, blocks, cancelled) {
            Ok(done) => done,
            Err(e) => {
                let _ = std::fs::remove_file(&tmp_data);
                let _ = std::fs::remove_file(&tmp_index);
                return Err(e);
            }
        };

        // 2. Swap in new files: remove index before data so a reader never sees the old index
        //    paired with the new data file. On POSIX, `replace_file` replaces `data_path`
        //    atomically without unlinking it first.
        remove_if_exists(&index_path).map_err(|e| io_err(&index_path, e))?;
        replace_file(&tmp_data, &data_path).map_err(|e| io_err(&data_path, e))?;
        replace_file(&tmp_index, &index_path).map_err(|e| io_err(&index_path, e))?;
        let index_stamp = file_stamp(&index_path);
        Ok(Self { data_path, index_path, index, index_stamp })
    }

    /// Rebuilds the index of the data file `data_path` by reading every member's gzip name,
    /// and writes it next to the data. Reading stops at the first damaged member; the members
    /// before it are indexed, and the next append cuts the rest away.
    pub fn rebuild_index(data_path: impl Into<PathBuf>) -> Result<Self> {
        let data_path = data_path.into();
        let index_path = Self::index_path_for(&data_path);
        let file = File::open(&data_path).map_err(|e| io_err(&data_path, e))?;
        let total = file.metadata().map_err(|e| io_err(&data_path, e))?.len();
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
            let end = reader.stream_position().map_err(|e| io_err(&data_path, e))?;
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

        // 2. Write the index atomically (rows in file order).
        let mut rows: Vec<(&ComponentId, &PackEntry)> = index.entries.iter().collect();
        rows.sort_by_key(|(_, entry)| entry.offset);
        let mut text = index.header_text();
        for (id, entry) in rows {
            text.push_str(&row(id, entry));
        }
        let tmp_index = unique_temp_path(&index_path);
        let written = std::fs::write(&tmp_index, &text)
            .and_then(|()| replace_file(&tmp_index, &index_path));
        if let Err(e) = written {
            let _ = std::fs::remove_file(&tmp_index);
            return Err(io_err(&index_path, e));
        }
        let index_stamp = file_stamp(&index_path);
        Ok(Self { data_path, index_path, index, index_stamp })
    }
}

/// Seeks to `entry`, reads its compressed member into `buf`, and decompresses/validates it.
fn read_member(
    file: &mut File,
    data_path: &Path,
    buf: &mut Vec<u8>,
    id: &ComponentId,
    entry: &PackEntry,
) -> Result<String> {
    let length = usize::try_from(entry.length).map_err(|_| StructureError::CcdPack {
        path: Some(data_path.to_path_buf()),
        message: format!("{id}'s member is too large"),
    })?;
    buf.resize(length, 0);
    file.seek(SeekFrom::Start(entry.offset)).map_err(|e| io_err(data_path, e))?;
    file.read_exact(buf).map_err(|e| io_err(data_path, e))?;
    decode_member(data_path, id, buf)
}

/// Writes a complete pack to `data_path` and `index_path`, returning its index.
fn write_pack(
    data_path: &Path,
    index_path: &Path,
    provenance: Vec<(String, String)>,
    blocks: impl IntoIterator<Item = Result<(ComponentId, String)>>,
    cancelled: impl Fn() -> bool,
) -> Result<PackIndex> {
    let mut data = BufWriter::new(File::create(data_path).map_err(|e| io_err(data_path, e))?);
    let provenance =
        provenance.iter().map(|(key, value)| (one_line(key), one_line(value))).collect();
    let mut index = PackIndex { provenance, entries: BTreeMap::new() };
    let mut text = index.header_text();
    let mut offset = 0;
    for block in blocks {
        if cancelled() {
            return Err(StructureError::Cancelled);
        }
        let (id, block) = block?;
        let member = encode_member(&id, &block)?;
        data.write_all(&member).map_err(|e| io_err(data_path, e))?;
        let entry = PackEntry {
            offset,
            length: member.len() as u64,
            modified: modified_date(&block).map(str::to_owned),
        };
        offset = entry.end();
        text.push_str(&row(&id, &entry));
        index.entries.insert(id, entry);
    }
    let data = data.into_inner().map_err(|e| io_err(data_path, e.into_error()))?;
    data.sync_all().map_err(|e| io_err(data_path, e))?;
    let mut index_file = File::create(index_path).map_err(|e| io_err(index_path, e))?;
    index_file.write_all(text.as_bytes()).map_err(|e| io_err(index_path, e))?;
    index_file.sync_all().map_err(|e| io_err(index_path, e))?;
    Ok(index)
}

/// Compresses one definition into a gzip member named for its component.
fn encode_member(id: &ComponentId, block: &str) -> Result<Vec<u8>> {
    let mut gz = flate2::GzBuilder::new()
        .filename(id.as_str())
        .write(Vec::new(), flate2::Compression::default());
    gz.write_all(block.as_bytes())
        .and_then(|()| gz.finish())
        .map_err(|source| StructureError::Decompress { name: id.to_string(), source })
}

/// Decompresses one member, checking that it is `id`'s.
fn decode_member(data_path: &Path, id: &ComponentId, member: &[u8]) -> Result<String> {
    let mut decoder = flate2::read::GzDecoder::new(member);
    let mut text = String::new();
    decoder
        .read_to_string(&mut text)
        .map_err(|source| StructureError::Decompress { name: id.to_string(), source })?;
    let name = decoder.header().and_then(|h| h.filename());
    if name != Some(id.as_str().as_bytes()) {
        return Err(StructureError::CcdPack {
            path: Some(data_path.to_path_buf()),
            message: format!(
                "the pack's entry for {id} points at another component; rebuild its index"
            ),
        });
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
    const NAG: &str = "data_NAG\n_chem_comp.id NAG\n_chem_comp.pdbx_modified_date 2020-07-17\n";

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

    fn blocks(text: &str) -> Vec<Result<(ComponentId, String)>> {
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
    fn get_many_reads_batch_in_offset_order_and_deduplicates() {
        let dir = TempDir::new("get-many");
        let pack = CcdPack::create(
            dir.pack(),
            Vec::new(),
            blocks(&format!("{GLY}{HOH}{NAG}")),
            || false,
        )
        .unwrap();

        // Request out of file order, with duplicates and a missing ID.
        let requested = [id("NAG"), id("HEM"), id("GLY"), id("NAG")];
        let found = pack.get_many(&requested).unwrap();
        assert_eq!(found.len(), 2);
        assert_eq!(found.get(&id("GLY")).map(String::as_str), Some(GLY));
        assert_eq!(found.get(&id("NAG")).map(String::as_str), Some(NAG));
        assert!(!found.contains_key(&id("HEM")));

        // Requesting only absent IDs returns empty without error (even on an empty pack).
        let empty = CcdPack::open(dir.0.join("empty.cif.gz")).unwrap();
        assert!(empty.get_many(&requested).unwrap().is_empty());

        // CcdLibrary::add_from_pack populates directly in one pass.
        let mut lib = CcdLibrary::new();
        assert_eq!(lib.add_from_pack(&pack, &requested).unwrap(), 2);
        assert_eq!(lib.block_text(&id("GLY")), Some(GLY));
        assert_eq!(lib.block_text(&id("NAG")), Some(NAG));
    }

    #[test]
    fn data_files_read_as_ordinary_ccd_text() {
        let dir = TempDir::new("plain");
        CcdPack::create(dir.pack(), Vec::new(), blocks(&format!("{GLY}{HOH}")), || false).unwrap();
        let mut lib = CcdLibrary::new();
        assert_eq!(lib.add_file(dir.pack()).unwrap(), 2);
        assert_eq!(lib.block_text(&id("HOH")), Some(HOH));
    }

    #[test]
    fn appends_replace_earlier_definitions_and_reach_other_handles() {
        let dir = TempDir::new("append");
        let mut writer = CcdPack::open(dir.pack()).unwrap();
        assert!(writer.is_empty());
        let mut reader = CcdPack::open(dir.pack()).unwrap();
        assert_eq!(writer.append([(&id("GLY"), GLY), (&id("HOH"), HOH)]).unwrap(), 2);
        assert_eq!(writer.append([(&id("HOH"), HOH_NEW)]).unwrap(), 1);
        assert_eq!(writer.get(&id("HOH")).unwrap().as_deref(), Some(HOH_NEW));

        assert_eq!(reader.get(&id("GLY")).unwrap(), None);
        assert!(reader.refresh().unwrap());
        assert_eq!(reader.get(&id("HOH")).unwrap().as_deref(), Some(HOH_NEW));
        assert_eq!(reader.len(), 2);
    }

    #[test]
    fn compact_reclaims_shadowed_members_and_preserves_provenance() {
        let dir = TempDir::new("compact");
        let provenance = vec![("source".to_owned(), "downloads".to_owned())];
        let mut pack =
            CcdPack::create(dir.pack(), provenance.clone(), blocks(&format!("{GLY}{HOH}")), || {
                false
            })
            .unwrap();

        // Overwriting HOH leaves the old HOH member behind as dead bytes.
        pack.append([(&id("HOH"), HOH_NEW), (&id("NAG"), NAG)]).unwrap();
        let size_before = std::fs::metadata(dir.pack()).unwrap().len();

        let reclaimed = pack.compact().unwrap();
        assert!(reclaimed > 0, "expected dead bytes from shadowed HOH member to be reclaimed");
        let size_after = std::fs::metadata(dir.pack()).unwrap().len();
        assert_eq!(size_before - size_after, reclaimed);

        // Second compact is a zero-work no-op.
        assert_eq!(pack.compact().unwrap(), 0);

        // All live definitions and provenance remain intact and rebuild_index matches.
        let reopened = CcdPack::open(dir.pack()).unwrap();
        assert_eq!(reopened.index().provenance, provenance);
        assert_eq!(reopened.get(&id("GLY")).unwrap().as_deref(), Some(GLY));
        assert_eq!(reopened.get(&id("HOH")).unwrap().as_deref(), Some(HOH_NEW));
        assert_eq!(reopened.get(&id("NAG")).unwrap().as_deref(), Some(NAG));
        assert_eq!(
            CcdPack::rebuild_index(dir.pack()).unwrap().index().entries,
            reopened.index().entries
        );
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
        pack.append([(&id("NAG"), NAG)]).unwrap();
        let reopened = CcdPack::open(dir.pack()).unwrap();
        assert_eq!(reopened.get(&id("HOH")).unwrap(), None);
        assert_eq!(reopened.get(&id("NAG")).unwrap().as_deref(), Some(NAG));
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
        assert!(matches!(pack.get(&id("HOH")), Err(StructureError::CcdPack { .. })));
    }

    #[test]
    fn failed_creates_leave_the_old_pack() {
        let dir = TempDir::new("cancel");
        CcdPack::create(dir.pack(), Vec::new(), blocks(GLY), || false).unwrap();
        assert!(matches!(
            CcdPack::create(dir.pack(), Vec::new(), blocks(HOH), || true),
            Err(StructureError::Cancelled)
        ));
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
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../ccd");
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
        let batch_ids = ["HEM", "NAG", "ZN", "A1AAA"].map(id);
        let batch = pack.get_many(&batch_ids).unwrap();
        for comp_id in &batch_ids {
            assert!(batch.contains_key(comp_id), "{comp_id}");
        }
        let ala = pack.get(&id("ALA")).unwrap().unwrap();
        assert!(ala.contains("_chem_comp_atom.pdbx_backbone_atom_flag"));
        assert!(pack.get(&id("ALA_LSN3")).unwrap().is_some());
        assert!(pack.len() > 52_000);
    }
}
