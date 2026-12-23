// Text parsers. Alignment parsers return a list of families:
//   {id, ac, description, meta, rf, rows: [{name, seq}]}

/** Stockholm, single- or multi-family, sequential or interleaved. */
export function parseStockholm(text) {
    const families = []
    let f, index
    const begin = () => {
        f = {id: '', ac: '', description: '', meta: {}, rf: '', rows: []}
        index = new Map()
    }
    const finish = () => {
        if (f && f.rows.length) {
            f.rows = f.rows.map(r => ({name: r.name, seq: r.parts.length === 1 ? r.parts[0] : r.parts.join('')}))
            const n = f.rows[0].seq.length
            const bad = f.rows.find(r => r.seq.length !== n)
            if (bad) throw new Error(`Stockholm: "${bad.name}" has ${bad.seq.length} columns, expected ${n}`)
            if (f.rf && f.rf.length !== n) throw new Error(`Stockholm: RF line has ${f.rf.length} columns, expected ${n}`)
            families.push(f)
        }
        f = undefined
    }
    for (let line of text.split(/\r?\n/)) {
        if (!line) continue
        if (line.startsWith('//')) { finish(); continue }
        if (!f) begin()
        if (line[0] === '#') {
            const m = /^#=(GF|GC)\s+(\S+)\s+(.*)$/.exec(line)
            if (!m) continue
            const [, kind, tag, value] = m
            if (kind === 'GC') {
                if (tag === 'RF') f.rf += value.trim()
            } else {
                f.meta[tag] = f.meta[tag] ? f.meta[tag] + '\n' + value : value
                if (tag === 'ID') f.id = value.trim()
                else if (tag === 'AC') f.ac = value.trim()
                else if (tag === 'DE') f.description = value.trim()
            }
            continue
        }
        const m = /^(\S+)\s+(\S+)\s*$/.exec(line)
        if (!m) continue
        const known = index.get(m[1])
        if (known) known.parts.push(m[2])
        else {
            const row = {name: m[1], parts: [m[2]]}
            index.set(m[1], row)
            f.rows.push(row)
        }
    }
    finish()
    if (!families.length) throw new Error('No alignment found in Stockholm input')
    return families
}

/** FASTA records. Used for both aligned FASTA and plain sequences. */
export function parseFastaRecords(text) {
    const records = []
    let r
    for (const line of text.split(/\r?\n/)) {
        if (line[0] === '>') records.push(r = {name: line.slice(1).trim().split(/\s+/)[0], parts: []})
        else if (r && line) r.parts.push(line.trim())
    }
    return records.map(({name, parts}) => ({name, seq: parts.join('')}))
}

/** Aligned FASTA. A record named "consensus", "RF" or "ref" (any case) is used as the consensus. */
export function parseAlignedFasta(text, id = '') {
    const rows = parseFastaRecords(text)
    if (!rows.length) throw new Error('No sequences found in FASTA input')
    const n = rows[0].seq.length
    const bad = rows.find(r => r.seq.length !== n)
    if (bad) throw new Error(`FASTA is not an alignment: "${bad.name}" has ${bad.seq.length} columns, expected ${n}`)
    const i = rows.findIndex(r => /^(consensus|rf|ref)$/i.test(r.name))
    const rf = i >= 0 ? rows.splice(i, 1)[0].seq : ''
    return [{id, ac: '', description: '', meta: {}, rf, rows}]
}

/** BED3 to BED12. Coordinates are 0-based half-open positions on the consensus. */
export function parseBed(text) {
    const features = []
    for (const line of text.split(/\r?\n/)) {
        if (!line || /^(#|track|browser)/.test(line)) continue
        const t = line.includes('\t') ? line.split('\t') : line.trim().split(/\s+/)
        const start = parseInt(t[1]), end = parseInt(t[2])
        if (!(end > start)) continue
        const f = {chr: t[0], start, end}
        if (t[3] && t[3] !== '.') f.name = t[3]
        if (t[4] && t[4] !== '.') f.score = Number(t[4])
        if (t[5] === '+' || t[5] === '-') f.strand = t[5]
        if (t[8] && t[8].includes(',')) f.color = `rgb(${t[8]})`
        if (t.length >= 12) {
            const size = t[10].split(',').map(Number), off = t[11].split(',').map(Number)
            f.exons = Array.from({length: Number(t[9])}, (_, i) => ({start: start + off[i], end: start + off[i] + size[i]}))
        }
        features.push(f)
    }
    return features
}
