import {parseStockholm, parseAlignedFasta} from './text.js'

const alignmentFormats = []

/**
 * Add an alignment format. `test({name, bytes, head})` recognises it;
 * `open(bytes, name)` returns {families: [{id, ac}], load(i) -> family} (may be async).
 */
export function registerAlignmentFormat(format) {
    alignmentFormats.unshift(format)
}

const text = parse => async (bytes, name) => {
    const families = parse(new TextDecoder().decode(bytes), name.replace(/\.[^.]*$/, ''))
    return {families, load: i => families[i]}
}
registerAlignmentFormat({name: 'fasta', test: ({head}) => head.trimStart()[0] === '>', open: text(parseAlignedFasta)})
registerAlignmentFormat({name: 'stockholm', test: ({head}) => head.startsWith('# STOCKHOLM'), open: text(parseStockholm)})

/** Bytes of a source: {url} | {file} | {text} | {bytes}. Gzip is undone transparently. */
export async function readBytes(source) {
    let bytes
    if (source.text !== undefined) bytes = new TextEncoder().encode(source.text)
    else if (source.bytes) bytes = new Uint8Array(source.bytes)
    else if (source.file) bytes = new Uint8Array(await source.file.arrayBuffer())
    else {
        const r = await fetch(source.url)
        if (!r.ok) throw new Error(`${source.url}: HTTP ${r.status}`)
        bytes = new Uint8Array(await r.arrayBuffer())
    }
    if (bytes[0] === 0x1f && bytes[1] === 0x8b) {
        const s = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))
        bytes = new Uint8Array(await new Response(s).arrayBuffer())
    }
    return bytes
}

export function sourceName(source) {
    const n = source.name || source.file?.name || (source.url || '').split(/[?#]/)[0].split('/').pop() || ''
    return n.replace(/\.gz$/i, '')
}

export async function openAlignment(source) {
    const bytes = await readBytes(source), name = sourceName(source)
    const head = new TextDecoder().decode(bytes.subarray(0, 200))
    const format = source.format
        ? alignmentFormats.find(f => f.name === source.format)
        : alignmentFormats.find(f => f.test({name, bytes, head}))
    if (!format) throw new Error(`Unrecognised alignment format${name ? ': ' + name : ''}`)
    return format.open(bytes, name)
}
