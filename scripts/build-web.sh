#!/bin/sh
# Builds the WebAssembly module and assembles the static page in web/dist/.
# POSIX sh; run from any directory.
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
target="${CARGO_TARGET_DIR:-$here/target}"
(cd "$here" && cargo build --release -p echowell-wasm --target wasm32-unknown-unknown)
dist="$here/web/dist"
rm -rf "$dist"
mkdir -p "$dist"
cp "$target/wasm32-unknown-unknown/release/echowell_wasm.wasm" "$dist/echowell.wasm"
for f in index.html style.css app.js view.js icon.svg; do
  cp "$here/web/src/$f" "$dist/$f"
done
echo "page assembled in $dist"
