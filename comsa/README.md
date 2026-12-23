# CoMSA decoder

Optional module that lets the browser open `.smsac` and `.msac` files. It is fetched only when such a file is opened.

**Licence.** `comsa.wasm` is compiled from [comsa-rs](https://github.com/Dfam-consortium/comsa-rs), which is GPL-3.0 (`LICENSE` here). The rest of TE browser is CC0. To ship a CC0-only copy, delete this directory: Stockholm and FASTA files, plain or gzipped, still work, and opening a CoMSA file gives an error. `comsa.js` itself is CC0.

**Rebuild** with `./build.sh <comsa-rs checkout>`. It copies the sources to a temporary directory and replaces the C liblzma binding with the pure Rust `lzma-rust2`, which is what makes a WebAssembly build possible.
