# SmörgåsProt

[![Web app](https://img.shields.io/badge/GitHub_Pages-Launch_WebApp-blue?logo=githubpages)](https://iamtomhansen.github.io/smorgasprot/)

Protein interface analysis tool. <small>*Smörgås: An open-faced sandwich.*</small>

In **SmörgåsProt**, you "slice" a protein structure file (`.pdb`, `.cif`, optionally gzipped, or fetched directly from the [Protein Data Bank](https://www.rcsb.org/)) into interfaces. Those interfaces can then be analyzed as flat surfaces, allowing you to view them in 2D as a sandwich alongside full 3D molecular context. *(Planned: Support for common molecular filetypes, SMILES codes, etc.)*

## Summary

This program aims to provide a full set of tools to analyze protein interfaces:

* **Interface visualization**: This is the key innovation of SmörgåsProt. Complex 3D interfaces can be projected, flattened, and analyzed in 2D space, easing human inspection and producing publication-ready figures.
* **Cross-interface contacts**: Scientifically accurate atomic contact classification (H-bonds, salt bridges, hydrophobic contacts, aromatic/cation-π, steric clashes). *(Planned: bonding energy estimation.)*
* **Cavity detection**: Detects sub-solvent voids and probe-accessible cavities, measures their dimensions (volume, surface area, internal/bottleneck radii, lining residues), and classifies them as buried pockets or solvent-exposed channels.

<span style="color: red;">This is an early release with known bugs and planned improvements coming shortly. Use with care.</span>

## Getting Started

* **Web browser**: Try the [WebAssembly build directly on GitHub Pages](https://iamtomhansen.github.io/smorgasprot) (no installation required). If you would like to (for some reason) run the web version locally, `web/serve.sh` compiles and runs the WASM release.
* **Desktop binaries**: Pre-built executables for Linux (`x86_64`), macOS (Apple Silicon & Intel), and Windows (`x86_64`) are published on the [Releases](https://github.com/iamtomhansen/smorgasprot/releases) page.
* **Build from source** (requires Rust 1.85+ / Edition 2024):
  ```bash
  git clone https://github.com/iamtomhansen/smorgasprot.git
  cd smorgasprot
  cargo run --release
  ```

## Compatibility

This program is designed for the broadest possible compatibility. It will work on your computer, HPC workstation via X forwarding, phone, or smart fridge.

There is a desktop binary for Linux, macOS, and Windows. You can also use it in your web browser.

### Tech details

3D rendering is done with `wgpu`, enabling both native GPU acceleration (Vulkan, Metal, DX12) and a browser-compatible WebAssembly release (WebGPU / WebGL2). Where GPU features are unavailable, SmörgåsProt falls back automatically to a CPU renderer. For very large structures or low-power machines, a variety of display modes (faceted/unlit shaders, 2D representations) are provided to keep interaction smooth.

## Documentation

* [`docs/algorithms.md`](docs/algorithms.md) — Scientific methods, SASA, contact detection, cavity analysis, and 2D relaxation
* [`docs/architecture.md`](docs/architecture.md) — Crate layout, rendering pipeline, and UI architecture
* [`docs/visual_grammar.md`](docs/visual_grammar.md) — Visual encoding and cartographic conventions
* [`docs/REFERENCES.md`](docs/REFERENCES.md) — Literature references

## License

Dual-licensed under either of:

* [MIT License](LICENSE-MIT)
* [Apache License, Version 2.0](LICENSE-APACHE)

at your option.

## Citing

Until publication, please cite this GitHub repository:

> Hansen, Thomas. (2026). *SmörgåsProt*. https://github.com/iamtomhansen/smorgasprot
