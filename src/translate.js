// Places the residues of a protein on the bases that encode them.

const CODE = {}
;[...'TCAG'].forEach((a, i) => [...'TCAG'].forEach((b, j) => [...'TCAG'].forEach((c, k) => {
    CODE[a + b + c] = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[i * 16 + j * 4 + k]
})))
const COMPLEMENT = {A: 'T', C: 'G', G: 'C', T: 'A'}

/** The consensus positions of a coding region in the order they are translated. Exons are in that order too. */
export function codingPositions(exons, strand) {
    const at = []
    for (const {start, end} of exons) {
        if (strand === '-') for (let p = end - 1; p >= start; p--) at.push(p)
        else for (let p = start; p < end; p++) at.push(p)
    }
    return at
}

const translate = codon => CODE[codon]
const reader = (consensus, at, strand) => strand === '-' ? i => COMPLEMENT[consensus[at[i]]] : i => consensus[at[i]]
// An unreadable codon (N in the consensus) agrees with X only
const agrees = (own, aa) => own ? own === aa : aa === 'X'

/** Residue i on bases 3i to 3i+2 */
export function inFrame(consensus, at, strand, protein) {
    const base = reader(consensus, at, strand)
    return Array.from({length: Math.min(protein.length, Math.floor(at.length / 3))}, (_, i) => {
        const aa = protein[i].toUpperCase()
        return {i, aa, at: at.slice(i * 3, i * 3 + 3), same: agrees(translate(base(i * 3) + base(i * 3 + 1) + base(i * 3 + 2)), aa)}
    })
}

const SAME = 4, UNLIKE = -2, CODON_GAP = 6, SHIFT = 10, NEVER = -1e9

/**
 * The same, allowing for frameshifts and missing codons. A residue that has no codon is left out, and one
 * that follows skipped or missing bases has `shift`: how many bases the reading frame moved by there.
 */
export function placeResidues(consensus, at, strand, protein) {
    const simple = inFrame(consensus, at, strand, protein), fit = simple.filter(c => c.same).length
    if (fit >= 0.9 * simple.length || protein.length > 6000) return simple
    // Global alignment in a band around the diagonal. Rows are residues, columns are bases.
    const n = protein.length, m = at.length, band = Math.abs(m - 3 * n) + 150, W = 2 * band + 1
    const base = reader(consensus, at, strand), own = Array.from({length: m}, (_, j) => j >= 2 ? translate(base(j - 2) + base(j - 1) + base(j)) : undefined)
    const from = new Uint8Array((n + 1) * W)        // 1: codon, 2-4: skip 1-3 bases, 5: residue without a codon
    let last, row = new Int32Array(W).fill(NEVER)
    for (let i = 0; i <= n; i++) {
        last = row
        row = new Int32Array(W).fill(NEVER)
        const aa = i ? protein[i - 1].toUpperCase() : ''
        for (let k = 0; k < W; k++) {
            const j = 3 * i - band + k
            if (j < 0 || j > m) continue
            let best = i || j ? NEVER : 0, how = 0
            const take = (score, h) => { if (score > best) { best = score; how = h } }
            // The previous row is 3 bases behind, so the same k is one codon back
            if (i && j >= 3) take(last[k] + (agrees(own[j - 1], aa) ? SAME : aa === 'X' || !own[j - 1] ? 0 : UNLIKE), 1)
            if (k >= 1) take(row[k - 1] - SHIFT, 2)
            if (k >= 2) take(row[k - 2] - SHIFT, 3)
            if (k >= 3) take(row[k - 3] - CODON_GAP, 4)
            if (i && k + 3 < W) take(last[k + 3] - CODON_GAP, 5)
            row[k] = best
            from[i * W + k] = how
        }
    }
    const placed = []
    for (let i = n, j = m; i > 0 || j > 0;) {
        const how = from[i * W + j - 3 * i + band]
        if (!how) break
        if (how === 1) {
            placed.push({i: i - 1, j: j - 3})
            i--
            j -= 3
        } else if (how === 5) i--
        else j -= how - 1
    }
    let next = 0
    const result = placed.reverse().map(({i, j}) => {
        const aa = protein[i].toUpperCase(), shift = (j - next) % 3
        next = j + 3
        return {i, aa, at: at.slice(j, j + 3), same: agrees(own[j + 2], aa), ...(shift ? {shift} : {})}
    })
    // A protein unrelated to these bases is better shown as it is stored
    return result.filter(c => c.same).length > fit ? result : simple
}
