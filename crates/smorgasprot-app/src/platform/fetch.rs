//! Fetching structures from the PDB: entry IDs, and where and how to download them.

use std::sync::Arc;

use smorgasprot_core::{param_choice, param_group};

param_choice! {
    /// A wwPDB partner site serving entry files.
    pub enum FetchServer {
        /// RCSB PDB (United States).
        Rcsb("rcsb", "RCSB PDB (US)"),
        /// PDBe at EMBL-EBI (United Kingdom).
        Pdbe("pdbe", "PDBe (UK)"),
        /// PDBj (Japan).
        Pdbj("pdbj", "PDBj (Japan)"),
    }
}

param_group! {
    /// Where entries are fetched from and whether they are kept.
    #[desc = "Downloading entries from the Protein Data Bank (mmCIF). Folders are ignored in the browser build, which keeps downloads in memory."]
    pub struct FetchParams("fetch", "PDB Fetching") {
        /// Which wwPDB site to download from.
        server: FetchServer = FetchServer::Rcsb, "Download server";
        /// Keep downloaded files so later fetches of the same entry are instant.
        save_downloads: bool = true, "Save downloads to disk";
        /// Where downloads are kept; empty uses the platform cache folder.
        cache_dir: PathBuf = "", "Download folder";
        /// A local mirror in the wwPDB divided layout (e.g. `mmCIF/jv/7jvb.cif.gz`), checked before
        /// downloading.
        mirror_dir: PathBuf = "", "Local PDB mirror";
    }
}

impl FetchServer {
    /// Short site name for messages.
    pub fn site_name(self) -> &'static str {
        match self {
            Self::Rcsb => "RCSB PDB",
            Self::Pdbe => "PDBe",
            Self::Pdbj => "PDBj",
        }
    }

    /// Where `id`'s mmCIF file downloads from: gzipped where the site serves it (about a quarter of
    /// the size), which ingest detects by content.
    pub fn url(self, id: &PdbId) -> String {
        let lower = id.as_str().to_ascii_lowercase();
        match self {
            Self::Rcsb => format!("https://files.rcsb.org/download/{id}.cif.gz"),
            Self::Pdbe => format!("https://www.ebi.ac.uk/pdbe/entry-files/download/{lower}.cif"),
            Self::Pdbj => format!("https://pdbj.org/rest/newweb/fetch/file?cat=pdb&type=mmcif&id={lower}"),
        }
    }

    /// The downloaded file's bytes, or a user-facing reason there are none.
    pub fn read_response(self, id: &PdbId, response: ehttp::Result<ehttp::Response>) -> Result<Arc<[u8]>, String> {
        let site = self.site_name();
        let response = response.map_err(|e| format!("Couldn't reach {site} to fetch {id}: {e}"))?;
        match response.status {
            200..=299 if !response.bytes.is_empty() => Ok(response.bytes.into()),
            200..=299 => Err(format!("{site} returned an empty file for {id}.")),
            404 => Err(format!("{id} was not found on {site}.")),
            status => Err(format!("{site} returned {status} {} for {id}.", response.status_text)),
        }
    }
}

/// Local copies of entries: a wwPDB mirror to read from, and the download folder fetches are kept in.
#[cfg(not(target_arch = "wasm32"))]
pub mod local {
    use super::{FetchParams, PdbId};
    use std::path::PathBuf;

    /// First two bytes of every gzip stream.
    const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

    /// A copy of `id` already on disk, from the mirror first, then the download folder.
    pub fn find(params: &FetchParams, id: &PdbId) -> Option<PathBuf> {
        mirror_candidates(params, id)
            .into_iter()
            .chain(download_dir(params).map(|dir| file_names(id).map(|name| dir.join(name))).into_iter().flatten())
            .find(|path| path.is_file())
    }

    /// Saves downloaded `bytes` to the download folder, named for what they are (gzipped or not).
    pub fn save(params: &FetchParams, id: &PdbId, bytes: &[u8]) -> Result<PathBuf, String> {
        let dir = download_dir(params).ok_or("no download folder is set and no home folder was found")?;
        std::fs::create_dir_all(&dir).map_err(|e| format!("couldn't create {}: {e}", dir.display()))?;
        let [gz, plain] = file_names(id);
        let path = dir.join(if bytes.starts_with(&GZIP_MAGIC) { gz } else { plain });
        std::fs::write(&path, bytes).map_err(|e| format!("couldn't write {}: {e}", path.display()))?;
        Ok(path)
    }

    /// The configured download folder, else `$XDG_CACHE_HOME/smorgasprot/pdb` or `~/.cache/smorgasprot/pdb`.
    fn download_dir(params: &FetchParams) -> Option<PathBuf> {
        if !params.cache_dir.as_os_str().is_empty() {
            return Some(params.cache_dir.clone());
        }
        let cache = std::env::var_os("XDG_CACHE_HOME")
            .filter(|s| !s.is_empty())
            .map(PathBuf::from)
            .or_else(|| std::env::var_os("HOME").filter(|s| !s.is_empty()).map(|home| PathBuf::from(home).join(".cache")))?;
        Some(cache.join(crate::config::APP_DIR_NAME).join("pdb"))
    }

    /// `id`'s file in the wwPDB divided layout, `mmCIF/<middle two characters>/<id>.cif.gz`.
    /// Classic IDs only; the archive has not published a layout for extended ones.
    fn mirror_candidates(params: &FetchParams, id: &PdbId) -> Vec<PathBuf> {
        let lower = id.as_str().to_ascii_lowercase();
        if params.mirror_dir.as_os_str().is_empty() || lower.len() != 4 {
            return Vec::new();
        }
        let dir = params.mirror_dir.join("mmCIF").join(&lower[1..3]);
        vec![dir.join(format!("{lower}.cif.gz")), dir.join(format!("{lower}.cif"))]
    }

    /// Names a download of `id` is saved under: gzipped, then plain.
    fn file_names(id: &PdbId) -> [String; 2] {
        [format!("{id}.cif.gz"), format!("{id}.cif")]
    }
}

/// A PDB entry ID: classic four characters (`7JVB`, stored upper case) or the extended form
/// (`pdb_00007jvb`, stored lower case).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PdbId(String);

impl PdbId {
    pub fn parse(text: &str) -> Option<Self> {
        let text = text.trim();
        let is_classic = text.len() == 4
            && text.chars().next().is_some_and(|c| matches!(c, '1'..='9'))
            && text.chars().all(|c| c.is_ascii_alphanumeric());
        if is_classic {
            return Some(Self(text.to_ascii_uppercase()));
        }
        let lower = text.to_ascii_lowercase();
        let is_extended = lower
            .strip_prefix("pdb_")
            .is_some_and(|rest| rest.len() == 8 && rest.chars().all(|c| c.is_ascii_alphanumeric()));
        is_extended.then_some(Self(lower))
    }

    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl std::fmt::Display for PdbId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

/// Splits `input` on whitespace and commas into valid IDs (deduplicated, in order) and the
/// tokens that are not IDs.
pub fn parse_pdb_ids(input: &str) -> (Vec<PdbId>, Vec<String>) {
    let mut ids: Vec<PdbId> = Vec::new();
    let mut invalid = Vec::new();
    for token in input.split(|c: char| c.is_whitespace() || c == ',').filter(|t| !t.is_empty()) {
        match PdbId::parse(token) {
            Some(id) if !ids.contains(&id) => ids.push(id),
            Some(_) => {}
            None => invalid.push(token.to_owned()),
        }
    }
    (ids, invalid)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_classic_and_extended_ids() {
        let (ids, invalid) = parse_pdb_ids("7jvb, 1A2B PDB_00001ABC 7JVB 0abc xyz");
        let ids: Vec<&str> = ids.iter().map(PdbId::as_str).collect();
        assert_eq!(ids, ["7JVB", "1A2B", "pdb_00001abc"]);
        assert_eq!(invalid, ["0abc", "xyz"]);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn local_copies_are_found_in_the_mirror_then_the_download_folder() {
        let root = std::env::temp_dir().join(format!("smorgasprot-fetch-test-{}", std::process::id()));
        let id = PdbId::parse("7jvb").unwrap();
        let params = FetchParams { cache_dir: root.join("downloads"), mirror_dir: root.join("mirror"), ..Default::default() };
        assert_eq!(local::find(&params, &id), None);

        let saved = local::save(&params, &id, &[0x1f, 0x8b, 0]).unwrap();
        assert_eq!(saved, root.join("downloads/7JVB.cif.gz"));
        assert_eq!(local::find(&params, &id), Some(saved));

        let mirrored = root.join("mirror/mmCIF/jv/7jvb.cif.gz");
        std::fs::create_dir_all(mirrored.parent().unwrap()).unwrap();
        std::fs::write(&mirrored, b"data_7JVB").unwrap();
        assert_eq!(local::find(&params, &id), Some(mirrored));
        std::fs::remove_dir_all(&root).unwrap();
    }
}
