// Alignment model: every coordinate the tracks use is a 0-based position on the consensus.

export const ABSENT = 0, DELETION = 1, MATCH = 2, TRANSITION = 3, TRANSVERSION = 4, CPG = 5, AMBIGUOUS = 6
const GAP = 45
const BASE_INDEX = new Int8Array(128).fill(-1)
;[...'ACGT'].forEach((c, i) => { BASE_INDEX[c.charCodeAt(0)] = i })
BASE_INDEX[85] = 3  // U

const isGap = c => c === 45 || c === 46 || c === 126 || c === 95

// LUT[(consensus base 0-4 + 5 * CpG state) * 128 + residue] -> class
const LUT = new Uint8Array(15 * 128).fill(AMBIGUOUS)
for (let cpg = 0; cpg < 3; cpg++) for (let r = 0; r < 5; r++) for (let c = 0; c < 128; c++) {
    const b = BASE_INDEX[c]
    let k = AMBIGUOUS
    if (c === GAP) k = DELETION
    else if (r < 4 && b >= 0) {
        if (b === r) k = MATCH
        else if ((b ^ r) === 2) k = (cpg === 1 && b === 3) || (cpg === 2 && b === 0) ? CPG : TRANSITION
        else k = TRANSVERSION
    }
    LUT[(r + 5 * cpg) * 128 + c] = k
}

export class Msa {

    /** @param family {id, ac, description, meta, rf, rows: [{name, seq}]} */
    constructor(family) {
        Object.assign(this, {id: family.id, ac: family.ac, description: family.description, meta: family.meta || {}})
        const nCols = this.nColumns = family.rows[0].seq.length
        this.rows = family.rows.map(({name, seq}, index) => {
            const cells = new Uint8Array(nCols)
            for (let i = 0; i < nCols; i++) {
                let c = seq.charCodeAt(i)
                if (isGap(c)) c = GAP
                else if (c > 96) c -= 32
                cells[i] = c & 127
            }
            return {name, index, cells, strand: strandOf(name)}
        })
        this.#setConsensus(family.rf)
        this.#measure()
    }

    #setConsensus(rf) {
        // The RF line marks consensus columns. It normally spells the consensus, but may only be "x" marks;
        // without one, columns filled in at least half of the sequences that span them are used.
        const n = this.nColumns, counts = new Uint32Array(n * 4), cols = [], bases = []
        const spelled = rf && !/^[xX.\-~_]*$/.test(rf)
        this.consensusSource = spelled ? 'RF line' : rf ? 'majority base at RF columns' : 'majority base'
        const spanning = new Int32Array(n + 1)
        if (!spelled) for (const {cells} of this.rows) {
            let a = 0, b = n - 1
            while (a < n && cells[a] === GAP) a++
            while (b >= a && cells[b] === GAP) b--
            if (a > b) continue
            spanning[a]++
            spanning[b + 1]--
            for (let i = a; i <= b; i++) {
                const k = BASE_INDEX[cells[i]]
                if (k >= 0) counts[i * 4 + k]++
            }
        }
        for (let i = 0, span = 0; i < n; i++) {
            span += spanning[i]
            if (rf ? isGap(rf.charCodeAt(i)) : false) continue
            if (spelled) bases.push(rf[i].toUpperCase())
            else {
                let best = 0, total = 0
                for (let k = 0; k < 4; k++) {
                    total += counts[i * 4 + k]
                    if (counts[i * 4 + k] > counts[i * 4 + best]) best = k
                }
                if (!rf && total * 2 < span || !total) continue
                bases.push('ACGT'[best])
            }
            cols.push(i)
        }
        this.columns = Int32Array.from(cols)
        this.consensus = bases.join('').replace(/U/g, 'T')
        this.length = cols.length
        if (!this.length) throw new Error('The alignment has no consensus columns')
        this.codes = consensusCodes(this.consensus)
    }

    #measure() {
        const L = this.length, {columns, codes} = this
        // Per position: A C G T, deletion, other, transitions, transversions, CpG changes
        this.counts = Array.from({length: 9}, () => new Uint32Array(L))
        const [, , , , del, other, ts, tv, cpg] = this.counts
        this.insertionCounts = new Uint32Array(this.nColumns)   // residues in each non-consensus column
        for (const row of this.rows) {
            const {cells} = row
            let s = 0, e = L
            while (s < L && cells[columns[s]] === GAP) s++
            while (e > s && cells[columns[e - 1]] === GAP) e--
            row.start = s
            row.end = e
            row.insertions = []
            let aligned = 0, mismatches = 0, cpgs = 0, deleted = 0, inserted = 0
            for (let p = s; p < e; p++) {
                const c = cells[columns[p]], k = LUT[codes[p] * 128 + c]
                if (k === DELETION) { del[p]++; deleted++ } else {
                    const b = BASE_INDEX[c]
                    if (b >= 0) this.counts[b][p]++; else other[p]++
                    if (k !== AMBIGUOUS) aligned++
                    if (k === TRANSITION) { ts[p]++; mismatches++ }
                    else if (k === TRANSVERSION) { tv[p]++; mismatches++ }
                    else if (k === CPG) { cpg[p]++; cpgs++ }
                }
                if (p + 1 < e) {
                    let len = 0
                    for (let i = columns[p] + 1; i < columns[p + 1]; i++) if (cells[i] !== GAP) {
                        len++
                        this.insertionCounts[i]++
                    }
                    if (len) { row.insertions.push({pos: p + 1, len}); inserted += len }
                }
            }
            Object.assign(row, {aligned, mismatches, cpgs, deleted, inserted})
            row.divergence = aligned ? mismatches / aligned : 0
        }
        const a = this.rows.reduce((t, r) => t + r.aligned, 0), m = this.rows.reduce((t, r) => t + r.mismatches, 0)
        this.divergence = a ? m / a : 0
    }

    classAt(row, p) {
        return p < row.start || p >= row.end ? ABSENT : LUT[this.codes[p] * 128 + row.cells[this.columns[p]]]
    }

    baseAt(row, p) {
        return p < row.start || p >= row.end ? '' : String.fromCharCode(row.cells[this.columns[p]])
    }

    /** Number of sequences spanning a position (including those with a deletion there). */
    depthAt(p) {
        const c = this.counts
        return c[0][p] + c[1][p] + c[2][p] + c[3][p] + c[4][p] + c[5][p]
    }

    sequenceOf(row) {
        return String.fromCharCode(...row.cells.filter(c => c !== GAP))
    }
}

export function consensusCodes(consensus) {
    const codes = new Uint8Array(consensus.length)
    for (let p = 0; p < codes.length; p++) {
        const b = BASE_INDEX[consensus.charCodeAt(p) & 127]
        const cpg = consensus[p] === 'C' && consensus[p + 1] === 'G' ? 1 : consensus[p] === 'G' && consensus[p - 1] === 'C' ? 2 : 0
        codes[p] = (b < 0 ? 4 : b) + 5 * cpg
    }
    return codes
}

export const classify = (code, residue) => LUT[code * 128 + (residue & 127)]

/** Dfam names end in the source range; a descending range means the copy was reverse-complemented. */
function strandOf(name) {
    const m = /:(\d+)-(\d+)$/.exec(name)
    return m && Number(m[1]) > Number(m[2]) ? '-' : '+'
}
