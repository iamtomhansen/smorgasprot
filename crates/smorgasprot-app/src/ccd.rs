//! Chemical component definitions for opened structures.
//!
//! Each open structure owns the definitions it uses (`ViewerDataset::components`). Closing it
//! clears them from memory, and saving it embeds them in the session. [`CcdStore::provide`] fills
//! a newly opened structure's library with the definitions it lacks. Of the definitions available
//! locally, the one with the newest CCD modified date wins (on a tie, the first listed, which is
//! the cheapest to read):
//! - the bundled subset (`assets/ccd/subset.cif.gz`, built by `scripts/build-ccd-subset.py`),
//!   loaded at startup;
//! - (native) the definition folder's packs: `downloads.cif.gz` (definitions downloaded one at
//!   a time) and `dictionary.cif.gz` (the whole CCD, downloaded on request).
//!
//! What no local source has is downloaded from RCSB (when downloading is on), and appended to
//! `downloads.cif.gz` (when saving is on). Definitions a structure already has, i.e. from its
//! session, are kept, so a session reopens with exactly the definitions it was saved with. An ID
//! the CCD doesn't have (RCSB answers 404) is remembered for the rest of the run and not asked
//! for again.
//! 
//! ## Considerations
//! It feels a little redundant having each session carry each CCD definition, including common
//! ones like amino acids or water, but this maintains a single source of truth for each structure
//! which is important for reproducibility.

use crate::console::Console;
use crate::dataset::ViewerDataset;
use crate::jobs::{JobKind, JobOutput, JobQueue};
use crate::platform::ccd::{CcdParams, Download};
use smorgasprot_core::chemistry::ccd::{CcdLibrary, ComponentId, modified_date};
use std::collections::BTreeSet;
use std::sync::{Arc, Mutex, PoisonError};

/// The bundled subset of the CCD, available offline and in the browser.
const BUNDLED: &[u8] = include_bytes!("../../../assets/ccd/subset.cif.gz");

/// IDs listed by name in a console message before the rest are counted.
const LISTED_IDS: usize = 8;

/// Where opened structures' definitions come from.
pub struct CcdStore {
    /// The bundled subset, loaded at startup.
    bundled: CcdLibrary,
    /// The definition folder's packs, opened on first use and reopened when the folder changes.
    #[cfg(not(target_arch = "wasm32"))]
    packs: Option<Packs>,
    /// IDs the CCD has no definition for, learned this run.
    absent: BTreeSet<ComponentId>,
}

/// The packs in one definition folder.
#[cfg(not(target_arch = "wasm32"))]
struct Packs {
    dir: std::path::PathBuf,
    /// `None` until a downloaded definition is saved, or if the pack couldn't be read.
    downloads: Option<smorgasprot_core::chemistry::ccd::pack::CcdPack>,
    /// `None` unless the whole dictionary has been downloaded.
    dictionary: Option<smorgasprot_core::chemistry::ccd::pack::CcdPack>,
}

/// Where a structure's definition was found.
#[derive(Clone, Copy)]
enum Source {
    Bundled,
    #[cfg(not(target_arch = "wasm32"))]
    Downloads,
    #[cfg(not(target_arch = "wasm32"))]
    Dictionary,
}

/// What a batch of downloads found (a finished [`JobKind::Components`] job).
#[derive(Default)]
pub struct ComponentDownloads {
    /// Each downloaded definition's `data_` block.
    pub found: Vec<(ComponentId, String)>,
    /// IDs the CCD has no definition for.
    pub absent: Vec<ComponentId>,
    /// User-facing reasons downloads failed.
    pub failures: Vec<String>,
}

impl CcdStore {
    /// Loads the bundled subset.
    pub fn new() -> Self {
        let mut bundled = CcdLibrary::new();
        // The subset is built and checked by `scripts/build-ccd-subset.py`, and the test below
        // reads it, so a failure here can only come from a broken build.
        let _ = bundled.add_bytes("bundled CCD subset", BUNDLED);
        Self {
            bundled,
            #[cfg(not(target_arch = "wasm32"))]
            packs: None,
            absent: BTreeSet::new(),
        }
    }

    /// Adds to `ds`'s library every definition its structure uses and lacks: from local sources
    /// now, and from RCSB in a job (if `params` allow) for the rest.
    pub fn provide(
        &mut self,
        ds: &mut ViewerDataset,
        ctx: &egui::Context,
        jobs: &mut JobQueue,
        params: &CcdParams,
        console: &mut Console,
    ) {
        let Some(structure) = ds.complex.clone() else {
            return;
        };

        // 1. What the structure uses and doesn't have yet (a session brings its own).
        let missing: Vec<ComponentId> = ds
            .components
            .missing(&structure.component_ids())
            .into_iter()
            .filter(|id| !self.absent.contains(id))
            .collect();
        if missing.is_empty() {
            return;
        }

        // 2. Partition missing IDs by newest local source, then batch-read each pack once.
        #[cfg(not(target_arch = "wasm32"))]
        self.sync_packs(params, console);
        #[cfg(not(target_arch = "wasm32"))]
        let mut from_downloads = Vec::new();
        #[cfg(not(target_arch = "wasm32"))]
        let mut from_dictionary = Vec::new();
        let mut unresolved = Vec::new();
        for id in missing {
            match self.best_source(&id) {
                Some(Source::Bundled) => {
                    if let Some(block) = self.bundled.block_text(&id) {
                        ds.components.add_block(id, block);
                    }
                }
                #[cfg(not(target_arch = "wasm32"))]
                Some(Source::Downloads) => from_downloads.push(id),
                #[cfg(not(target_arch = "wasm32"))]
                Some(Source::Dictionary) => from_dictionary.push(id),
                None => unresolved.push(id),
            }
        }
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(packs) = &self.packs {
            for (ids, pack) in [
                (&from_downloads, packs.downloads.as_ref()),
                (&from_dictionary, packs.dictionary.as_ref()),
            ] {
                if ids.is_empty() {
                    continue;
                }
                let Some(pack) = pack else {
                    unresolved.extend(ids.iter().cloned());
                    continue;
                };
                match pack.get_many(ids) {
                    Ok(found) => {
                        for id in ids {
                            match found.get(id) {
                                Some(block) => ds.components.add_block(id.clone(), block.clone()),
                                None => unresolved.push(id.clone()),
                            }
                        }
                    }
                    Err(e) => {
                        console.warning(e.to_string());
                        unresolved.extend(ids.iter().cloned());
                    }
                }
            }
        }
        if unresolved.is_empty() {
            return;
        }

        // 3. Download the rest, or say why not.
        if params.download_missing {
            spawn_downloads(ctx, jobs, ds.instance_id(), unresolved);
        } else {
            console.info(format!("No local definition for {} and downloading is off.", list_ids(&unresolved)));
        }
    }

    /// Which local source holds `id`'s newest definition (cheaper sources win ties).
    fn best_source(&self, id: &ComponentId) -> Option<Source> {
        let mut candidates: Vec<(Option<&str>, Source)> = Vec::new();
        if let Some(block) = self.bundled.block_text(id) {
            candidates.push((modified_date(block), Source::Bundled));
        }
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(packs) = &self.packs {
            if let Some(entry) = packs.downloads.as_ref().and_then(|pack| pack.entry(id)) {
                candidates.push((entry.modified.as_deref(), Source::Downloads));
            }
            if let Some(entry) = packs.dictionary.as_ref().and_then(|pack| pack.entry(id)) {
                candidates.push((entry.modified.as_deref(), Source::Dictionary));
            }
        }

        let mut best: Option<(Option<&str>, Source)> = None;
        for candidate in candidates {
            if best.is_none_or(|(date, _)| candidate.0 > date) {
                best = Some(candidate);
            }
        }
        best.map(|(_, source)| source)
    }

    /// `id`'s newest local definition.
    #[cfg_attr(not(test), allow(dead_code))]
    fn find(&self, id: &ComponentId, console: &mut Console) -> Option<String> {
        #[cfg(target_arch = "wasm32")]
        let _ = console;
        match self.best_source(id)? {
            Source::Bundled => self.bundled.block_text(id).map(str::to_owned),
            #[cfg(not(target_arch = "wasm32"))]
            source => {
                let packs = self.packs.as_ref()?;
                let pack = match source {
                    Source::Downloads => packs.downloads.as_ref(),
                    _ => packs.dictionary.as_ref(),
                }?;
                pack.get(id).unwrap_or_else(|e| {
                    console.warning(e.to_string());
                    None
                })
            }
        }
    }

    /// Synchronizes `self.packs` with the configured definition folder on disk: switches folders
    /// if the setting changed, opens packs that appeared since last check, refreshes existing ones,
    /// and clears packs whose files were removed.
    #[cfg(not(target_arch = "wasm32"))]
    fn sync_packs(&mut self, params: &CcdParams, console: &mut Console) {
        use crate::platform::ccd::local;
        let Some(dir) = local::dir(params) else {
            self.packs = None;
            return;
        };
        if self.packs.as_ref().is_none_or(|p| p.dir != dir) {
            self.packs = Some(Packs { dir: dir.clone(), downloads: None, dictionary: None });
        }
        let packs = self.packs.as_mut().expect("just initialized");
        sync_pack(&mut packs.downloads, local::downloads_path(&dir), console);
        sync_pack(&mut packs.dictionary, local::dictionary_path(&dir), console);
    }

    /// Saves downloaded definitions (if `params` allow), gives them to the structure that asked
    /// (if still open), and reports what wasn't found. Returns `true` if the target dataset
    /// received at least one new definition (the signal to recompute CCD-dependent chemistry).
    pub fn finish_downloads(
        &mut self,
        datasets: &mut [ViewerDataset],
        dataset: u64,
        downloads: ComponentDownloads,
        params: &CcdParams,
        console: &mut Console,
    ) -> bool {
        let ComponentDownloads { found, absent, failures } = downloads;
        #[cfg(not(target_arch = "wasm32"))]
        if params.save_downloads
            && !found.is_empty()
            && let Err(e) = self.save_downloads(&found, params, console)
        {
            console.warning(format!("Downloaded definitions weren't saved: {e}"));
        }
        #[cfg(target_arch = "wasm32")]
        let _ = params;
        let mut updated = false;
        if let Some(ds) = datasets.iter_mut().find(|ds| ds.instance_id() == dataset) {
            for (id, block) in &found {
                if ds.components.add_bytes(id.as_str(), block.as_bytes()).is_ok_and(|n| n > 0) {
                    updated = true;
                }
            }
        }
        if !found.is_empty() {
            console.info(format!("Downloaded {} chemical component definitions from RCSB.", found.len()));
        }
        if !absent.is_empty() {
            console.warning(format!("The CCD has no definition for {}.", list_ids(&absent)));
            self.absent.extend(absent);
        }
        if let Some(first) = failures.first() {
            console.warning(format!("Couldn't download {} definitions: {first}", failures.len()));
        }
        updated
    }

    /// Appends `found` to the downloads pack, creating the folder and pack if needed.
    #[cfg(not(target_arch = "wasm32"))]
    fn save_downloads(
        &mut self,
        found: &[(ComponentId, String)],
        params: &CcdParams,
        console: &mut Console,
    ) -> Result<(), String> {
        use crate::platform::ccd::local;
        use smorgasprot_core::chemistry::ccd::pack::CcdPack;
        self.sync_packs(params, console);
        let packs = self.packs.as_mut().ok_or("no definition folder is set and no home folder was found")?;
        std::fs::create_dir_all(&packs.dir).map_err(|e| format!("couldn't create {}: {e}", packs.dir.display()))?;
        let pack = match &mut packs.downloads {
            Some(pack) => pack,
            empty => empty.insert(
                CcdPack::open(local::downloads_path(&packs.dir)).map_err(|e| e.to_string())?,
            ),
        };
        pack.append(found.iter().map(|(id, block)| (id, block.as_str())))
            .map_err(|e| e.to_string())?;
        Ok(())
    }

    /// Downloads the whole dictionary into the definition folder as one pack, replacing any
    /// earlier one, in a job. Nothing is loaded into memory.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn download_dictionary(
        &self,
        ctx: &egui::Context,
        jobs: &mut JobQueue,
        params: &CcdParams,
        console: &mut Console,
    ) {
        use crate::platform::ccd::{DICTIONARY_URLS, local};
        use smorgasprot_core::chemistry::ccd::CcdBlocks;
        use smorgasprot_core::chemistry::ccd::pack::CcdPack;
        if !params.save_downloads {
            console.warning("Turn on saving definitions to disk to download the whole dictionary.");
            return;
        }
        let Some(dir) = local::dir(params) else {
            console.warning("No definition folder is set and no home folder was found.");
            return;
        };
        jobs.cancel_kind(JobKind::Dictionary);
        jobs.spawn(ctx, JobKind::Dictionary, "Downloading the Chemical Component Dictionary…", move |cancel| {
            let started = web_time::Instant::now();
            std::fs::create_dir_all(&dir).map_err(|e| format!("Couldn't create {}: {e}", dir.display()))?;

            // 1. Open both downloads; the variants come first so the main dictionary's current
            //    parent amino acids replace the variants file's older copies.
            let mut provenance = Vec::new();
            let mut sources = Vec::new();
            for url in DICTIONARY_URLS {
                let (reader, about) = open_download(url)?;
                provenance.extend(about);
                sources.push(CcdBlocks::new(url, reader).map_err(|e| e.to_string())?);
            }

            // 2. Pack the blocks as they stream in.
            let blocks = sources.into_iter().flatten();
            let pack = CcdPack::create(
                local::dictionary_path(&dir),
                provenance,
                blocks,
                || cancel.is_cancelled(),
            )
            .map_err(|e| e.to_string())?;
            Ok(JobOutput::DictionaryInstalled { components: pack.len(), dir, elapsed: started.elapsed() })
        });
    }

    /// Forgets the open packs after the whole dictionary was replaced, so the next use reopens
    /// them.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn dictionary_installed(&mut self) {
        self.packs = None;
    }
}

impl Default for CcdStore {
    fn default() -> Self {
        Self::new()
    }
}

/// Keeps one pack handle in sync with `path` on disk: opens it if it appeared, refreshes it if
/// it changed, and clears it if both its data and index files were removed.
#[cfg(not(target_arch = "wasm32"))]
fn sync_pack(
    slot: &mut Option<smorgasprot_core::chemistry::ccd::pack::CcdPack>,
    path: std::path::PathBuf,
    console: &mut Console,
) {
    use smorgasprot_core::chemistry::ccd::pack::CcdPack;
    let exists = path.exists() || CcdPack::index_path_for(&path).exists();
    match (slot.as_mut(), exists) {
        (Some(_), false) => *slot = None,
        (Some(pack), true) => {
            if let Err(e) = pack.refresh() {
                console.warning(format!("Couldn't reread saved definitions: {e}"));
            }
        }
        (None, true) => {
            *slot = CcdPack::open(path)
                .map_err(|e| console.warning(format!("Couldn't read saved definitions: {e}")))
                .ok();
        }
        (None, false) => {}
    }
}

/// Starts streaming `url`, returning the body and provenance lines (source, ETag, Last-Modified)
/// for the pack index.
#[cfg(not(target_arch = "wasm32"))]
fn open_download(url: &str) -> Result<(impl std::io::Read + use<>, Vec<(String, String)>), String> {
    // The whole dictionary takes longer than any fixed timeout on a slow connection; the job's
    // Cancel button stops it instead.
    let request = ehttp::Request::get(url).with_timeout(None);
    let response = request.fetch_raw_native(true).map_err(|e| format!("Couldn't reach wwPDB: {e}"))?;
    if !response.status().is_success() {
        return Err(format!("wwPDB returned {} for {url}", response.status()));
    }
    let header = |name: &str| {
        let value = response.headers().get(name).and_then(|v| v.to_str().ok());
        value.unwrap_or("?").to_owned()
    };
    let provenance = vec![
        ("source".to_owned(), url.to_owned()),
        ("etag".to_owned(), header("etag")),
        ("last_modified".to_owned(), header("last-modified")),
    ];
    Ok((response.into_body().into_reader(), provenance))
}

/// Downloads `ids` for the dataset with instance id `dataset`, concurrently, as one job that
/// finishes when the last answer arrives.
fn spawn_downloads(ctx: &egui::Context, jobs: &mut JobQueue, dataset: u64, ids: Vec<ComponentId>) {
    /// Answers collected so far, and the completer the last one uses.
    struct Gather {
        downloads: ComponentDownloads,
        remaining: usize,
        completer: Option<crate::jobs::Completer>,
    }

    let label = format!("Downloading {} chemical component definitions…", ids.len());
    jobs.spawn_with(ctx, JobKind::Components, label, move |completer| {
        let gather = Arc::new(Mutex::new(Gather {
            downloads: ComponentDownloads::default(),
            remaining: ids.len(),
            completer: Some(completer),
        }));
        for id in ids {
            let gather = Arc::clone(&gather);
            let request = ehttp::Request::get(crate::platform::ccd::component_url(&id));
            ehttp::fetch(request, move |response| {
                let outcome = crate::platform::ccd::read_response(&id, response);
                let mut gather = gather.lock().unwrap_or_else(PoisonError::into_inner);
                match outcome {
                    Ok(Download::Found(block)) => gather.downloads.found.push((id, block)),
                    Ok(Download::Absent) => gather.downloads.absent.push(id),
                    Err(e) => gather.downloads.failures.push(e),
                }
                gather.remaining -= 1;
                if gather.remaining == 0
                    && let Some(completer) = gather.completer.take()
                {
                    let downloads = std::mem::take(&mut gather.downloads);
                    completer.finish(Ok(JobOutput::Components { dataset, downloads }));
                }
            });
        }
    });
}

/// `ids` joined for a message, the first [`LISTED_IDS`] by name.
fn list_ids(ids: &[ComponentId]) -> String {
    let mut sorted: Vec<&str> = ids.iter().map(ComponentId::as_str).collect();
    sorted.sort_unstable();
    let named = sorted.iter().take(LISTED_IDS).copied().collect::<Vec<_>>().join(", ");
    match sorted.len().saturating_sub(LISTED_IDS) {
        0 => named,
        more => format!("{named} and {more} more"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bundled_subset_has_the_core_components() {
        let store = CcdStore::new();
        for id in ["ALA", "HOH", "NAG", "HEM", "ZN", "ALA_LSN3"].map(ComponentId::new) {
            assert!(store.bundled.component(&id).is_ok(), "{id}");
        }
        // The variants file's older parent copies are left out: ALA is the main dictionary's.
        let ala = store.bundled.block_text(&ComponentId::new("ALA")).unwrap();
        assert!(ala.contains("_chem_comp_atom.pdbx_backbone_atom_flag"));
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn newer_definitions_win_and_ties_keep_the_cheaper_source() {
        use smorgasprot_core::chemistry::ccd::pack::CcdPack;
        let mut store = CcdStore::new();
        let mut console = Console::default();
        let hoh = ComponentId::new("HOH");
        let bundled = store.find(&hoh, &mut console).unwrap();
        assert_eq!(bundled, store.bundled.block_text(&hoh).unwrap());

        let dir = std::env::temp_dir().join(format!("smorgasprot-ccd-store-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let date = modified_date(&bundled).unwrap().to_owned();
        let same_date = format!("{bundled}# same date, different text\n");
        let newer = bundled.replace(&date, "2999-01-01");

        // A same-dated copy elsewhere doesn't displace the bundled one; a newer one does.
        let mut pack = CcdPack::open(dir.join("downloads.cif.gz")).unwrap();
        pack.append([(&hoh, same_date.as_str())]).unwrap();
        store.packs = Some(Packs { dir: dir.clone(), downloads: Some(pack.clone()), dictionary: None });
        assert_eq!(store.find(&hoh, &mut console).unwrap(), bundled);

        pack.append([(&hoh, newer.as_str())]).unwrap();
        store.packs = Some(Packs { dir: dir.clone(), downloads: Some(pack), dictionary: None });
        assert_eq!(store.find(&hoh, &mut console).unwrap(), newer);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

