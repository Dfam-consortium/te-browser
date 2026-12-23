// Orders sequences into groups that share linked variants, so subfamily structure shows up as blocks.
// This is a display aid, not a subfamily call (use COSEG or similar for that).

const GAP = 45

/**
 * Split recursively on the variant most strongly linked to other variants, then refine each split
 * with a few 2-means passes so that fragments not covering that position are placed by the rest.
 * CpG sites are ignored: they mutate too often to be informative.
 * @returns {{rows: number[], variants: string[]}[]}
 */
export function clusterRows(msa, {maxGroups = 12, minFraction = 0.02, maxSites = 60} = {}) {
    const minSize = Math.max(5, Math.ceil(msa.rows.length * minFraction))
    let groups = [msa.rows.map(r => r.index)]
    const settled = new Set()
    while (groups.length < maxGroups) {
        const g = groups.filter(x => !settled.has(x)).sort((a, b) => b.length - a.length)[0]
        if (!g) break
        const parts = split(msa, g, minSize, maxSites)
        if (parts) groups.splice(groups.indexOf(g), 1, ...parts)
        else settled.add(g)
    }
    return groups.map(rows => ({
        rows: rows.sort((a, b) => msa.rows[a].start - msa.rows[b].start || msa.rows[a].divergence - msa.rows[b].divergence),
        variants: groups.length > 1 ? diagnostic(msa, rows) : []
    }))
}

function tally(msa, rows, p) {
    const c = msa.columns[p], n = {65: 0, 67: 0, 71: 0, 84: 0}
    let total = 0
    for (const i of rows) {
        const r = msa.rows[i]
        if (p < r.start || p >= r.end) continue
        const b = r.cells[c]
        if (n[b] !== undefined) { n[b]++; total++ }
    }
    return {n, total}
}

function split(msa, rows, minSize, maxSites) {
    if (rows.length < 2 * minSize) return
    const sites = []
    for (let p = 0; p < msa.length; p++) {
        if (msa.codes[p] >= 5) continue
        const {n, total} = tally(msa, rows, p)
        if (total < Math.max(minSize * 2, rows.length * 0.2)) continue
        const [major, minor] = Object.keys(n).map(Number).sort((a, b) => n[b] - n[a])
        const f = n[minor] / total
        if (n[minor] >= minSize && f >= 0.08) sites.push({p, col: msa.columns[p], major, minor, f})
    }
    if (sites.length < 2) return
    sites.sort((a, b) => b.f - a.f)
    sites.length = Math.min(sites.length, maxSites)
    // 1 = minor allele, 0 = major, -1 = other or not covered
    const state = sites.map(s => Int8Array.from(rows, i => {
        const r = msa.rows[i]
        if (s.p < r.start || s.p >= r.end) return -1
        return r.cells[s.col] === s.minor ? 1 : r.cells[s.col] === s.major ? 0 : -1
    }))
    let best = -1, bestScore = 0
    for (let a = 0; a < sites.length; a++) {
        let score = 0
        for (let b = 0; b < sites.length; b++) {
            // Neighbouring differences can be one mutation event, so they do not count as linkage
            if (Math.abs(sites[a].p - sites[b].p) < 3) continue
            const r2 = correlation(state[a], state[b])
            if (r2 > 0.1) score += r2
        }
        if (score > bestScore) { bestScore = score; best = a }
    }
    if (best < 0 || bestScore < 0.25) return

    let side = Int8Array.from(state[best])
    for (let pass = 0; pass < 4; pass++) {
        const sum = [new Float64Array(sites.length), new Float64Array(sites.length)]
        const cnt = [new Float64Array(sites.length), new Float64Array(sites.length)]
        for (let j = 0; j < sites.length; j++) for (let i = 0; i < rows.length; i++) {
            if (side[i] < 0 || state[j][i] < 0) continue
            sum[side[i]][j] += state[j][i]
            cnt[side[i]][j]++
        }
        const freq = (k, j) => (sum[k][j] + 0.5) / (cnt[k][j] + 1)
        const w1 = sites.map((_, j) => Math.log(freq(1, j) / freq(0, j)))
        const w0 = sites.map((_, j) => Math.log((1 - freq(1, j)) / (1 - freq(0, j))))
        side = side.map((_, i) => {
            let s = 0
            for (let j = 0; j < sites.length; j++) if (state[j][i] >= 0) s += state[j][i] ? w1[j] : w0[j]
            return s > 0 ? 1 : 0
        })
    }
    const parts = [rows.filter((_, i) => side[i] === 0), rows.filter((_, i) => side[i] === 1)]
    return parts.every(x => x.length >= minSize) ? parts : undefined
}

function correlation(a, b) {
    let n = 0, x = 0, y = 0, xy = 0
    for (let i = 0; i < a.length; i++) if (a[i] >= 0 && b[i] >= 0) { n++; x += a[i]; y += b[i]; xy += a[i] & b[i] }
    const d = x * (n - x) * y * (n - y)
    return n < 10 || !d ? 0 : (n * xy - x * y) ** 2 / d
}

/** Up to five variants that are common in this group and much rarer in the others. */
function diagnostic(msa, rows) {
    const inside = new Set(rows), rest = msa.rows.map(r => r.index).filter(i => !inside.has(i)), found = []
    for (let p = 0; p < msa.length; p++) {
        if (msa.codes[p] >= 5) continue
        const a = tally(msa, rows, p), b = tally(msa, rest, p)
        if (a.total < 5 || b.total < 5) continue
        for (const k of [65, 67, 71, 84]) {
            const base = String.fromCharCode(k)
            if (base === msa.consensus[p]) continue
            const d = a.n[k] / a.total - b.n[k] / b.total
            if (d > 0.4) found.push({d, p, text: `${msa.consensus[p]}${p + 1}${base}`})
        }
    }
    return found.sort((x, y) => y.d - x.d).slice(0, 5).sort((x, y) => x.p - y.p).map(x => x.text)
}
