//! Fetching structures from the PDB: entry IDs, and where and how to download them.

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
}
