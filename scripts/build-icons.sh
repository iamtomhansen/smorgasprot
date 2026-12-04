#!/usr/bin/env bash
# Regenerates assets/icon.png (256x256) and assets/icon.ico (multi-size) from assets/icon.svg.
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"

inkscape assets/icon.svg --export-type=png --export-filename=assets/icon.png --export-width=256 --export-height=256
magick assets/icon.png -define icon:auto-resize=256,128,64,48,32,16 assets/icon.ico