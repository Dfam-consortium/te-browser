//! C-style exports for JavaScript. A result is a pointer to [status u32][length u32][bytes]:
//! status 0 = decoded text, 1 = UTF-8 error message.
use crate::{Result, codec, fasta, stockholm};

#[unsafe(no_mangle)]
pub extern "C" fn alloc(n: usize) -> *mut u8 {
    Box::leak(vec![0u8; n].into_boxed_slice()).as_mut_ptr()
}

fn finish(r: Result<Vec<u8>>) -> *const u8 {
    let (status, body) = match r {
        Ok(b) => (0u32, b),
        Err(e) => (1, e.to_string().into_bytes()),
    };
    let mut out = Vec::with_capacity(body.len() + 8);
    out.extend_from_slice(&status.to_le_bytes());
    out.extend_from_slice(&(body.len() as u32).to_le_bytes());
    out.extend_from_slice(&body);
    Box::leak(out.into_boxed_slice()).as_ptr()
}

/// One family block of a `.smsac` archive to Stockholm text.
/// # Safety
/// `p` must point to `n` initialized bytes from `alloc`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn decode_stockholm(p: *const u8, n: usize) -> *const u8 {
    let data = unsafe { std::slice::from_raw_parts(p, n) };
    finish(codec::decompress_family(data, 1).and_then(|f| {
        let mut text = Vec::new();
        stockholm::write_family(&mut text, &f)?;
        Ok(text)
    }))
}

/// A whole `.msac` file to aligned FASTA text.
/// # Safety
/// `p` must point to `n` initialized bytes from `alloc`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn decode_fasta(p: *const u8, n: usize) -> *const u8 {
    let data = unsafe { std::slice::from_raw_parts(p, n) };
    finish(codec::decompress_fasta(data, 1).and_then(|(names, seqs)| {
        let mut text = Vec::new();
        fasta::write(&mut text, &names, &seqs, 0)?;
        Ok(text)
    }))
}
