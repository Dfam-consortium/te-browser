// Opens CoMSA archives (.smsac, .msac). The decoder, comsa.wasm, is GPL-3.0; see README.md here.
import {parseStockholm, parseAlignedFasta} from '../src/formats/text.js'

let modulePromise
const wasmBytes = async () => {
    // A single-file build can supply the decoder inline
    if (globalThis.TE_BROWSER_COMSA_WASM) return Uint8Array.from(atob(globalThis.TE_BROWSER_COMSA_WASM), c => c.charCodeAt(0))
    const url = new URL('./comsa.wasm', import.meta.url)
    if (url.protocol === 'file:' && typeof process !== 'undefined') return (await import('node:fs')).readFileSync(url)
    const r = await fetch(url)
    if (!r.ok) throw new Error(`Cannot load the CoMSA decoder (HTTP ${r.status})`)
    return r.arrayBuffer()
}

async function decode(entry, bytes) {
    modulePromise ??= wasmBytes().then(b => WebAssembly.compile(b))
    // A fresh instance per call: its memory is released afterwards, and a trap cannot affect later calls
    const {exports: x} = await WebAssembly.instantiate(await modulePromise, {})
    let p
    try {
        const input = x.alloc(bytes.length)
        new Uint8Array(x.memory.buffer).set(bytes, input)
        p = x[entry](input, bytes.length) >>> 0
    } catch (e) {
        throw new Error('CoMSA archive is damaged or unsupported')
    }
    const view = new DataView(x.memory.buffer)
    const text = new TextDecoder().decode(new Uint8Array(x.memory.buffer, p + 8, view.getUint32(p + 4, true)))
    if (view.getUint32(p, true)) throw new Error(`CoMSA: ${text}`)
    return text
}

/** The footer lists every family, so one family can be decoded without touching the others. */
export function readFooter(bytes) {
    const bad = () => new Error('Not a CoMSA archive, or it is truncated')
    if (bytes.length < 8) throw bad()
    const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength)
    const u64 = o => Number(view.getBigUint64(o, true))
    const size = u64(bytes.length - 8), end = bytes.length - 8
    if (size > end) throw bad()
    let pos = end - size
    const dataSize = pos
    const varint = () => {
        // One length byte (0-8), then that many little-endian bytes
        const n = bytes[pos++]
        if (n > 8 || pos + n > end) throw bad()
        let v = 0
        for (let i = n - 1; i >= 0; i--) v = v * 256 + bytes[pos + i]
        pos += n
        return v
    }
    const string = () => {
        const z = bytes.indexOf(0, pos)
        if (z < 0 || z >= end) throw bad()
        const s = new TextDecoder().decode(bytes.subarray(pos, z))
        pos = z + 1
        return s
    }
    const families = []
    while (pos < end) {
        const [nSequences, nColumns, , , offset] = [varint(), varint(), varint(), varint(), varint()]
        const id = string(), ac = string()
        if (offset + 8 > dataSize) throw bad()
        const length = u64(offset)
        if (offset + 8 + length > dataSize) throw bad()
        families.push({id, ac, nSequences, nColumns, offset: offset + 8, length})
    }
    return families
}

export async function openComsa(bytes, name) {
    if (/\.msac$/i.test(name)) {
        const families = parseAlignedFasta(await decode('decode_fasta', bytes), name.replace(/\.msac$/i, ''))
        return {families, load: i => families[i]}
    }
    const families = readFooter(bytes)
    return {
        families,
        load: async i => parseStockholm(await decode('decode_stockholm', bytes.subarray(families[i].offset, families[i].offset + families[i].length)))[0]
    }
}
