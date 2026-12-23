// Joins alignments to the same family when only a simple insertion or deletion separates them.
// Anything less obvious (overlaps, other orders, unrelated stretches on both sides) is left apart.

const FUZZ = 10         // alignments often run a few bases past the true end, so they may overlap by this much
const SMALL = 30        // bases that do not count as a gap

/** Bases of the consensus, and of the other family, between two neighbouring fragments. Negative: they overlap. */
export function gapBetween(p, q, strand) {
    return {gap: q.start - p.end, unaligned: strand === '-' ? p.ostart - q.oend : q.ostart - p.oend}
}

function joinable(p, q, strand) {
    if (q.start <= p.start || q.end <= p.end) return false
    const {gap, unaligned} = gapBetween(p, q, strand)
    if (gap < -FUZZ || unaligned < -FUZZ) return false
    // Extra bases on one side only, or a stretch too different to align with about the same length in both
    return Math.min(gap, unaligned) <= SMALL || Math.abs(gap - unaligned) <= SMALL
}

/**
 * @param features  hits as ChainTrack takes them: `ostart` 1-based, `components` with 0-based `ostart`
 * @returns the same hits, those that could be joined replaced by one with several components, in consensus order
 */
export function joinFragments(features) {
    const groups = new Map(), result = []
    for (const f of features) {
        // Already joined, or without the positions needed
        if (f.components?.length > 1 || !f.name || !(f.osize > 0)) { result.push(f); continue }
        const key = [f.name, f.strand, f.osize].join('\t')
        groups.has(key) ? groups.get(key).push(f) : groups.set(key, [f])
    }
    for (const group of groups.values()) {
        const {strand} = group[0]
        let left = group.map(f => ({f, part: f.components?.[0] || {start: f.start, end: f.end, ostart: f.ostart - 1, oend: f.oend}}))
            .sort((a, b) => a.part.start - b.part.start || a.part.end - b.part.end)
        // Take the best chain, then the best of what remains
        while (left.length) {
            const best = left.map(() => 0), from = left.map(() => -1)
            let top = 0
            left.forEach((q, j) => {
                for (let i = 0; i < j; i++) {
                    const p = left[i]
                    if (!joinable(p.part, q.part, strand)) continue
                    const {gap, unaligned} = gapBetween(p.part, q.part, strand)
                    const s = best[i] - 0.01 * (Math.abs(gap) + Math.abs(unaligned))    // prefer the nearest
                    if (s > best[j]) { best[j] = s; from[j] = i }
                }
                best[j] += q.f.score || 1
                if (best[j] > best[top]) top = j
            })
            const chain = []
            for (let i = top; i >= 0; i = from[i]) chain.unshift(left[i])
            left = left.filter(x => !chain.includes(x))
            if (chain.length === 1) { result.push(chain[0].f); continue }
            const parts = chain.map(c => c.part)
            result.push({
                ...chain[0].f, components: parts, joined: chain.length,
                start: parts[0].start, end: Math.max(...parts.map(p => p.end)),
                ostart: Math.min(...parts.map(p => p.ostart)) + 1, oend: Math.max(...parts.map(p => p.oend)),
                score: chain.reduce((n, c) => n + (c.f.score || 0), 0)
            })
        }
    }
    return result
}
