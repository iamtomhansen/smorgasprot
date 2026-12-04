#!/usr/bin/env bash
# Builds the browser version and serves it on localhost (Ctrl-C stops it).
# Packaging mirrors .github/workflows/ci.yml; --release matches what Pages ships.
#
# Usage: web/serve.sh [--release] [--port N]
set -euo pipefail

app=smorgasprot-app
profile=dev
port=8765
while [[ $# -gt 0 ]]; do
    case "$1" in
        --release) profile=web-release ;;
        --port) port="$2"; shift ;;
        -h|--help) sed -n '2,6s/^# \{0,1\}//p' "$0"; exit 0 ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
    shift
done

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"
target_dir=$(cargo metadata --format-version 1 --no-deps | sed -n 's/.*"target_directory":"\([^"]*\)".*/\1/p')
out="$target_dir/web-dist"
# Cargo's dev profile writes to target/<triple>/debug.
profile_dir=$([[ $profile == dev ]] && echo debug || echo "$profile")

# The wasm-bindgen CLI must match the library version in Cargo.lock exactly.
lock_version=$(grep -A1 '^name = "wasm-bindgen"$' Cargo.lock | sed -n 's/^version = "\(.*\)"$/\1/p')
cli_version=$(wasm-bindgen --version 2>/dev/null | awk '{print $2}' || true)
if [[ "$cli_version" != "$lock_version" ]]; then
    echo "wasm-bindgen CLI is '${cli_version:-missing}', Cargo.lock needs $lock_version." >&2
    echo "Install it with: cargo install wasm-bindgen-cli --version $lock_version" >&2
    exit 1
fi

cargo build -p "$app" --profile "$profile" --target wasm32-unknown-unknown

rm -rf "$out"
mkdir -p "$out"
wasm-bindgen --out-dir "$out" --out-name "$app" --target web --no-typescript \
    "$target_dir/wasm32-unknown-unknown/$profile_dir/$app.wasm"
if [[ $profile == web-release ]]; then
    if command -v wasm-opt >/dev/null; then
        wasm-opt -O3 --all-features -o "$out/${app}_bg.wasm" "$out/${app}_bg.wasm"
    else
        echo "warning: wasm-opt not found (binaryen); serving unoptimized wasm, unlike CI." >&2
    fi
fi
cp web/index.html assets/icon.svg assets/icon.png "$out/"

echo "Serving $out at http://127.0.0.1:$port/ (append ?backend=webgl2 etc. to pick a backend)"
exec python3 -I -m http.server "$port" --bind 127.0.0.1 --directory "$out"
