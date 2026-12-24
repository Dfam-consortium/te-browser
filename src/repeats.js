// Turns pairwise self-alignments into the structures behind them. An array of n tandem units, or a
// repeat with n copies, gives up to n(n-1)/2 overlapping pairs; it is reported here once.

const size = ([s, e]) => e - s
const overlap = (a, b) => Math.min(a[1], b[1]) - Math.max(a[0], b[0])
/** Shared fraction of the longer interval */
const reciprocal = (a, b) => overlap(a, b) / Math.max(size(a), size(b))
/** Fraction of a that lies in b */
const within = (a, b) => overlap(a, b) / size(a)
const median = v => [...v].sort((a, b) => a - b)[v.length >> 1]

/**
 * @param pairs [{a: [start, end], b: [start, end], inverted, source}], a starting no later than b
 *   A forward pair whose halves are the same interval stands for a whole tandem array: the Dfam API
 *   collapses arrays to such records.
 * @param consensus the sequence, or just its length (unit lengths are then taken from the pairs)
 * @returns [{kind, start, end, pairs, ...}] by position:
 *   tandem      {period, copies, mixed}   units touching or overlapping; mixed: some are reversed.
 *                                         period is undefined when it cannot be told
 *                                         units: [{start, end}] when there are just two
 *   palindrome  {}                        reads the same on both strands
 *   repeat      {copies: [{start, end, reversed}], terminal}   two or more separate copies
 */
export function findStructures(pairs, consensus) {
    const sequence = typeof consensus === 'string' ? consensus : '', length = sequence.length || consensus
    const same = p => !p.inverted && p.a[0] === p.b[0] && p.a[1] === p.b[1]
    pairs = pairs.filter(p => size(p.a) > 0 && size(p.b) > 0 && !(same(p) && p.a[0] === 0 && p.a[1] === length))
    const out = [], rest = []

    // Tandem arrays: the sequence aligns to itself shifted by less than about its own length
    let arrays = []
    for (const p of pairs) {
        const gap = p.b[0] - p.a[1], isTandem = !p.inverted && gap <= Math.max(5, 0.1 * Math.min(size(p.a), size(p.b)))
        if (isTandem) arrays.push({span: [p.a[0], Math.max(p.a[1], p.b[1])], pairs: [p]})
        else rest.push(p)
    }
    for (let merged = true; merged;) {
        merged = false
        search: for (let i = 0; i < arrays.length; i++) for (let j = i + 1; j < arrays.length; j++) {
            const x = arrays[i], y = arrays[j]
            if (overlap(x.span, y.span) < 0.5 * Math.min(size(x.span), size(y.span))) continue
            // Neighbouring arrays with unrelated periods stay apart unless one contains the other
            const [p, q] = [shortest(x), shortest(y)].sort((a, b) => a - b), ratio = q / p || 0
            if (Math.abs(ratio - Math.round(ratio)) > 0.15 && Math.max(within(x.span, y.span), within(y.span, x.span)) < 0.9) continue
            arrays[i] = {span: [Math.min(x.span[0], y.span[0]), Math.max(x.span[1], y.span[1])], pairs: [...x.pairs, ...y.pairs]}
            arrays.splice(j, 1)
            merged = true
            break search
        }
    }
    // Grow arrays: join those with the same unit that meet, and take in pairs that are in step with the unit
    const shiftsOf = t => t.pairs.filter(p => !p.inverted && !same(p)).map(shift)
    const measure = t => {
        const shifts = shiftsOf(t)
        t.period = unitFromSequence(sequence.slice(...t.span)) || (shifts.length ? unit(shifts) : undefined)
        return t
    }
    const extend = (t, [s, e], more) => { t.span = [Math.min(t.span[0], s), Math.max(t.span[1], e)]; t.pairs.push(...more) }
    arrays.forEach(measure)
    for (let grown = true; grown;) {
        grown = false
        for (const t of arrays) {
            if (!t.period) continue
            const meets = q => overlap(q, t.span) > -t.period
            const twin = arrays.findIndex(o => o !== t && o.period && Math.abs(o.period / t.period - 1) < 0.06 && meets(o.span))
            if (twin >= 0) {
                extend(t, arrays[twin].span, arrays[twin].pairs)
                arrays.splice(twin, 1)
                grown = true
                break
            }
            for (let i = rest.length - 1; i >= 0; i--) {
                const p = rest[i], units = shift(p) / t.period
                if (p.inverted || Math.abs(units - Math.round(units)) > 0.15 || !meets(p.a) || !meets(p.b)) continue
                if (Math.max(within(p.a, t.span), within(p.b, t.span)) < 0.8) continue
                const before = size(t.span)
                extend(t, [p.a[0], p.b[1]], [p])
                rest.splice(i, 1)
                grown ||= size(t.span) > before
            }
        }
    }
    const separate = [], links = new Map()
    for (const p of rest) {
        const home = q => arrays.findIndex(t => within(q, t.span) > 0.8), i = home(p.a), j = home(p.b)
        if (i < 0 || j < 0) separate.push(p)
        else if (i === j) {         // units further apart in the same array, or facing the other way
            arrays[i].pairs.push(p)
            arrays[i].mixed ||= p.inverted
        } else {                    // the two arrays resemble each other: one link, not one per unit
            const key = [Math.min(i, j), Math.max(i, j), p.inverted].join(), [a, b] = [arrays[i].span, arrays[j].span].sort((x, y) => x[0] - y[0])
            if (!links.has(key)) links.set(key, {a, b, inverted: p.inverted, members: []})
            links.get(key).members.push(p)
        }
    }
    separate.push(...links.values())
    for (const t of arrays) {
        const shifts = shiftsOf(t)
        let [start, end] = t.span
        const {period} = measure(t)
        // A collapsed record stops one unit short, because it covers only the first half of each pair
        if (period && !shifts.length && end + period <= length + 2 && similarity(sequence, end - period, end, period) >= 0.6) end = Math.min(length, end + period)
        const units = !t.mixed && twoUnits(t.pairs, period)
        if (units) out.push({kind: 'tandem', start, end, period: units[1].start - units[0].start, copies: 2, units, mixed: false, pairs: t.pairs})
        else out.push({kind: 'tandem', start, end, period, copies: period && (end - start) / period, mixed: !!t.mixed, pairs: t.pairs})
    }

    // Palindromes: a stretch aligned to its own reverse complement
    const palindromes = [], apart = []
    for (const p of separate) {
        if (!p.inverted || reciprocal(p.a, p.b) < 0.5) { apart.push(p); continue }
        const span = [p.a[0], Math.max(p.a[1], p.b[1])], known = palindromes.find(q => reciprocal(q.span, span) > 0.7)
        if (known) {
            known.span = [Math.min(known.span[0], span[0]), Math.max(known.span[1], span[1])]
            known.pairs.push(p)
        } else palindromes.push({span, pairs: [p]})
    }
    for (const {span, pairs} of palindromes) out.push({kind: 'palindrome', start: span[0], end: span[1], pairs})

    // Separate copies: intervals covering the same stretch are one copy; pairs link copies into a family
    const copies = []
    const copyFor = interval => {
        let c = copies.find(q => reciprocal(q.span, interval) >= 0.7)
        if (!c) copies.push(c = {span: interval, links: []})
        return c
    }
    for (const p of [...apart].sort((x, y) => size(y.a) - size(x.a))) {
        const a = copyFor(p.a), b = copyFor(p.b)
        a.links.push({to: b, inverted: p.inverted, pair: p})
        b.links.push({to: a, inverted: p.inverted, pair: p})
    }
    copies.sort((x, y) => x.span[0] - y.span[0])
    const seen = new Set()
    for (const first of copies) {
        if (seen.has(first)) continue
        const members = [], used = new Set(), queue = [[first, false]]
        seen.add(first)
        while (queue.length) {
            const [c, reversed] = queue.shift()
            members.push({start: c.span[0], end: c.span[1], reversed})
            for (const l of c.links) {
                used.add(l.pair)
                if (!seen.has(l.to)) { seen.add(l.to); queue.push([l.to, reversed !== l.inverted]) }
            }
        }
        members.sort((x, y) => x.start - y.start)
        const start = members[0].start, end = Math.max(...members.map(m => m.end)), edge = Math.max(10, 0.05 * length)
        out.push({kind: 'repeat', start, end, copies: members, terminal: members.length === 2 && start <= edge && end >= length - edge, pairs: [...used].flatMap(p => p.members || p)})
    }
    return out.sort((x, y) => x.start - y.start || y.end - x.end)
}

const shift = p => ((p.b[0] - p.a[0]) + (p.b[1] - p.a[1])) / 2
const shortest = t => Math.min(...t.pairs.map(shift).filter(s => s > 0))     // Infinity for collapsed records

/**
 * The two copies of a tandem duplication, or nothing if the array may have more. One copy can be longer than
 * the other (as in Alu, a dimer), so dividing the length by the unit would give a part of a third.
 * An array of more than two units aligns to itself over more than one, so that its pairs overlap.
 */
function twoUnits(pairs, period) {
    const {a, b} = pairs.reduce((x, y) => size(y.a) > size(x.a) ? y : x), unit = b[0] - a[0]
    if (overlap(a, b) > 0.05 * unit || period < 0.75 * unit) return      // each half may itself be several units
    if (pairs.every(p => !p.inverted && reciprocal(p.a, a) >= 0.7 && reciprocal(p.b, b) >= 0.7)) return [a, b].map(([start, end]) => ({start, end}))
}

/** Fraction of [from, to) that matches the sequence `lag` positions later */
function similarity(s, from, to, lag) {
    let same = 0
    for (let i = from; i < to; i++) if (s[i] === s[i + lag]) same++
    return same / (to - from)
}

/**
 * Unit length of a tandem array: the smallest shift at which it matches itself nearly as well as at
 * its best shift. Undefined when no shift stands out from what base composition alone would give.
 */
export function unitFromSequence(s) {
    const n = s.length, counts = {}, step = Math.max(1, Math.floor(n * Math.min(n / 1.8, 5000) / 5e6))
    for (const c of s) counts[c] = (counts[c] || 0) + 1
    const chance = Object.values(counts).reduce((t, v) => t + (v / n) ** 2, 0), above = []
    let best = 0
    for (let k = 1; k <= n / 1.8 && k <= 5000; k++) {
        let m = 0, of = 0
        for (let i = k; i < n; i += step, of++) if (s[i] === s[i - k]) m++
        above[k] = m / of - chance
        best = Math.max(best, above[k])
    }
    if (best < 0.2) return
    for (let k = 1; k < above.length; k++) if (above[k] >= 0.8 * best) {
        while (above[k + 1] > above[k]) k++
        return k
    }
}

/**
 * Unit length from the shifts between aligned stretches. Aligners often miss the closest units, so
 * the smallest shift may be several units: a smaller unit is accepted when it explains most shifts.
 */
function unit(shifts) {
    const min = Math.min(...shifts)
    const distinct = [...shifts].sort((a, b) => a - b).filter((s, i, all) => !i || s - all[i - 1] > 0.05 * min)
    const fits = (p, s) => Math.abs(s / p - Math.round(s / p)) <= 0.1
    for (let k = 1; k <= 6 && distinct.length >= 3; k++) {
        let p = min / k
        const close = distinct.filter(s => fits(p, s))
        if (close.length < 2) continue
        p = median(close.map(s => s / Math.round(s / p)))
        if (p >= 2 && distinct.filter(s => fits(p, s)).length >= 0.75 * distinct.length) return p
    }
    return min
}

export function describeStructure(s) {
    const bp = n => `${Math.round(n).toLocaleString('en-US')} bp`
    if (s.kind === 'tandem') return `Tandem, ${s.period ? `~${bp(s.period)} unit × ${s.units ? s.units.length : s.copies.toFixed(s.copies < 5 ? 1 : 0)}` : `${bp(s.end - s.start)}, unit unclear`}${s.mixed ? ', both directions' : ''}`
    if (s.kind === 'palindrome') return `Palindrome, ${bp(s.end - s.start)}`
    const sizes = s.copies.map(c => c.end - c.start), lo = Math.min(...sizes), hi = Math.max(...sizes)
    const len = hi - lo > 0.05 * hi ? `${lo}–${bp(hi)}` : bp(hi), mixed = s.copies.some(c => c.reversed)
    if (s.copies.length > 2) return `${s.copies.length} copies, ${len}${mixed ? ', both directions' : ''}`
    return `${s.terminal ? 'Terminal ' : ''}${mixed ? 'inverted' : 'direct'} repeat, ${len}`.replace(/^./, c => c.toUpperCase())
}
