//! Decode-only replacement for comsa-rs `src/lzma.rs`, using a pure Rust decoder so that the
//! crate builds for WebAssembly without a C toolchain.
use std::io::Read;

use crate::error::Result;

pub fn compress(_: &[u8], _: u32, _: bool) -> Result<Vec<u8>> {
    unimplemented!("the browser build only decompresses")
}

pub fn decompress(input: &[u8]) -> Result<Vec<u8>> {
    if input.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    lzma_rust2::XzReader::new(input, true).read_to_end(&mut out)?;
    Ok(out)
}
