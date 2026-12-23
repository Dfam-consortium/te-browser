#!/bin/bash
# Rebuild comsa.wasm from a comsa-rs checkout (which is not modified).
#   comsa/build.sh ../../comsa-rs
# Needs: rustup target add wasm32-unknown-unknown
set -euo pipefail
src=$(cd "${1:?usage: build.sh <comsa-rs checkout>}" && pwd)
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -r "$src/src" "$tmp/src"
rm "$tmp/src/main.rs"
cp "$here"/overlay/*.rs "$tmp/src/"
echo 'mod wasm;' >> "$tmp/src/lib.rs"
sed -i -e 's/liblzma::stream::Error/std::string::String/' -e 's/Error::Lzma(e) => Some(e)/Error::Lzma(_) => None/' "$tmp/src/error.rs"
cat > "$tmp/Cargo.toml" <<'T'
[package]
name = "comsa-wasm"
version = "0.1.0"
edition = "2024"
license = "GPL-3.0-only"
[lib]
name = "comsa"
crate-type = ["cdylib"]
[dependencies]
lzma-rust2 = { version = "0.27", default-features = false, features = ["std", "xz"] }
[profile.release]
lto = true
codegen-units = 1
panic = "abort"
strip = true
T
cd "$tmp"
cargo build --release --target wasm32-unknown-unknown
cp target/wasm32-unknown-unknown/release/comsa.wasm "$here/comsa.wasm"
ls -l "$here/comsa.wasm"
