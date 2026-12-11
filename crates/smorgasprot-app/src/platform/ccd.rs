//! The wwPDB Chemical Component Dictionary (CCD) outside memory: where definitions download
//! from, and where they are kept on disk.
//!
//! The definition folder holds two packs (`smorgasprot_core::chemistry::ccd::pack`): the whole
//! dictionary (`dictionary.cif.gz`, downloaded on request) and definitions downloaded one at a
//! time (`downloads.cif.gz`), each with its `.idx` index.

use smorgasprot_core::chemistry::ccd::{CcdBlocks, ComponentId};
use smorgasprot_core::param_group;

/// Serves the current release's definition of one component as `<ID>.cif`.
const COMPONENT_URL: &str = "https://files.rcsb.org/ligands/download";

/// The whole dictionary, in the order to save it: the amino-acid protonation and terminal
/// variants (e.g. `ALA_LSN3`, not served one component at a time), then the main dictionary. The
/// variants file also carries older copies of the 20 parent amino acids (e.g. `ALA` without the
/// backbone/terminal atom flags), which the main dictionary's current definitions then replace.
pub const DICTIONARY_URLS: [&str; 2] = [
    "https://files.wwpdb.org/pub/pdb/data/monomers/aa-variants-v1.cif.gz",
    "https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz",
];

param_group! {
    /// Whether chemical component definitions are downloaded and kept, and where.
    #[desc = "Definitions of residues and ligands from the wwPDB Chemical Component Dictionary (CCD). This is ignored in the browser build, which keeps definitions in memory."]
    pub struct CcdParams("ccd", "Chemical Components") {
        /// Download definitions an open structure needs that aren't saved.
        download_missing: bool = true, "Download missing definitions";
        /// Keep downloaded definitions so each downloads only once.
        save_downloads: bool = true, "Save definitions to disk";
        /// Where definitions are kept; empty uses the platform cache folder.
        cache_dir: PathBuf = "", "Definition folder";
    }
}

/// What a download of one component's definition found.
pub enum Download {
    /// The definition's `data_` block, verbatim.
    Found(String),
    /// The CCD has no component with this ID.
    Absent,
}

/// Where `id`'s definition downloads from.
pub fn component_url(id: &ComponentId) -> String {
    format!("{COMPONENT_URL}/{id}.cif")
}

/// Reads a download of `id`'s definition. A 404 is the CCD's answer that no such component
/// exists; any other failure is an `Err` with a user-facing reason. The file must be a CCD block
/// for `id`, so nothing else reaches memory or the folder.
pub fn read_response(id: &ComponentId, response: ehttp::Result<ehttp::Response>) -> Result<Download, String> {
    let response = response.map_err(|e| format!("couldn't reach RCSB for {id}: {e}"))?;
    match response.status {
        404 => Ok(Download::Absent),
        200..=299 => {
            let block = CcdBlocks::new(id.as_str(), &response.bytes[..])
                .map_err(|e| e.to_string())?
                .next()
                .transpose()
                .map_err(|e| e.to_string())?;
            match block {
                Some((found, text)) if found == *id => Ok(Download::Found(text)),
                _ => Err(format!("RCSB's file for {id} isn't a CCD definition of {id}")),
            }
        }
        status => Err(format!("RCSB returned {status} {} for {id}", response.status_text)),
    }
}

/// Where the definition folder and its packs are. Skipped on WebAssembly, which keeps definitions
/// in memory.
#[cfg(not(target_arch = "wasm32"))]
pub mod local {
    use super::CcdParams;
    use std::path::{Path, PathBuf};

    /// The configured definition folder, else `$XDG_CACHE_HOME/smorgasprot/ccd` or
    /// `~/.cache/smorgasprot/ccd`.
    pub fn dir(params: &CcdParams) -> Option<PathBuf> {
        if !params.cache_dir.as_os_str().is_empty() {
            return Some(params.cache_dir.clone());
        }
        crate::config::user_cache_dir("ccd")
    }

    /// The whole-dictionary pack in `dir`.
    pub fn dictionary_path(dir: &Path) -> PathBuf {
        dir.join("dictionary.cif.gz")
    }

    /// The pack of individually downloaded definitions in `dir`.
    pub fn downloads_path(dir: &Path) -> PathBuf {
        dir.join("downloads.cif.gz")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn response(status: u16, body: &str) -> ehttp::Result<ehttp::Response> {
        Ok(ehttp::Response {
            url: String::new(),
            ok: (200..300).contains(&status),
            status,
            status_text: String::new(),
            headers: ehttp::Headers::default(),
            bytes: body.as_bytes().to_vec(),
        })
    }

    #[test]
    fn responses_distinguish_absent_from_failed() {
        let hoh = ComponentId::new("HOH");
        let block = "data_HOH\n_chem_comp.id HOH\n";
        assert!(matches!(read_response(&hoh, response(200, block)), Ok(Download::Found(text)) if text == block));
        assert!(matches!(read_response(&hoh, response(404, "<html>")), Ok(Download::Absent)));
        assert!(read_response(&hoh, response(200, "data_GLY\n")).is_err());
        assert!(read_response(&hoh, response(200, "<html>")).is_err());
        assert!(read_response(&hoh, response(503, "")).is_err());
    }
}
