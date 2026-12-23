import {Track} from './track.js'
import {classify, consensusCodes, MATCH, AMBIGUOUS} from '../msa.js'
import {findStructures, describeStructure} from '../repeats.js'
import {FONT, MONO, INK, INK2, DEL, INS, GRID, classColor, classOf} from '../theme.js'

const BOX = 11
const UNLIKE = '#d9e0e8', UNLIKE_ALT = '#e6ebf0'    // protein residues that do not match

/** Boxes on the consensus: tandem repeats, domains, BED files. Base class for the homology tracks. */
export class FeatureTrack extends Track {

    constructor(config, browser) {
        super(config, browser)
        this.display = (config.displayMode || 'expanded').toLowerCase() === 'expanded' ? 'expanded' : 'compact'
        this.colorBy = config.colorBy || 'class'
        this.sortBy = config.sortBy || 'position'
        this.version = 0
        this.setFeatures(config.features || [])
    }

    setFeatures(features) {
        const chr = this.config.chr     // a BED file may cover several families
        this.features = features.filter(f => !chr || !f.chr || f.chr === chr).map(f => ({...f, source: f}))
        this.version++
    }

    /** The features to show, in packing order. */
    visible() { return this.features }
    summary() { return this.features.length === 1 ? '1 feature' : `${this.features.length} features` }

    controls() {
        if (this.features.length < 2) return []
        const set = key => v => { this[key] = v; this.version++ }
        return [
            {type: 'select', label: 'Display', value: this.display, options: [['expanded', 'Expanded'], ['compact', 'Compact']], set: set('display')},
            {type: 'select', label: 'Colour', value: this.colorBy, options: [['class', 'Repeat class'], ['supplied', 'As supplied']], set: set('colorBy')}
        ]
    }
    color(f) { return this.colorBy === 'supplied' && f.color ? f.color : classColor(f.name) }

    get rowH() { return this.display === 'compact' ? BOX + 2 : BOX + 17 }
    label(f) { return f.name || '' }
    /** Pixels needed left and right of the box, given its extent and the width of the whole consensus */
    margins() { return [0, 0] }

    /** Packing and drawing share these extents, so they cannot disagree. Pixels are relative to column 0. */
    layout(view) {
        const key = [this.version, view.scale.toFixed(6), view.axis.columns].join()
        if (this.cached?.key === key) return this.cached
        const order = {
            position: (a, b) => a.start - b.start || b.end - a.end, score: (a, b) => (b.score || 0) - (a.score || 0),
            length: (a, b) => (b.end - b.start) - (a.end - a.start), name: (a, b) => (a.name || '').localeCompare(b.name || '')
        }[this.sortBy]
        const rows = [], items = [], total = view.axis.columns * view.scale
        measure.font = `10px ${FONT}`
        for (const f of [...this.visible()].sort(order)) {
            const x0 = view.axis.x0(f.start) * view.scale, x1 = Math.max(x0 + 2, view.axis.x1(f.end) * view.scale)
            const [l, r] = this.display === 'compact' ? [0, 0] : this.margins(f, x0, x1, total)
            const text = this.label(f, x0, x1, total), width = this.display === 'compact' ? 0 : measure.measureText(text).width
            // A label that would run off the end is shifted left
            const lx = Math.max(0, Math.min(x0, total - width))
            const a = Math.min(x0 - l, width ? lx : x0), b = Math.max(x1 + r, lx + width) + 6
            let row = rows.findIndex(used => used.every(([s, e]) => b <= s || a >= e))
            if (row < 0) row = rows.push([]) - 1
            rows[row].push([a, b])
            items.push({f, row, x0, x1, a, b, lx, width, text, l, r})
        }
        return this.cached = {key, items, rows: rows.length}
    }

    contentHeight(view) { return Math.max(1, this.layout(view).rows) * this.rowH + 4 }

    draw(ctx, view, {top, height}) {
        const origin = view.px(0), expanded = this.display === 'expanded'
        ctx.save()
        view.clip(ctx, height)
        for (const it of this.layout(view).items) {
            const y = it.row * this.rowH - top + 2
            if (y > height || y + this.rowH < 0 || origin + it.b < view.left || origin + it.a > view.right) continue
            const boxY = expanded ? y + 13 : y, x0 = origin + it.x0, x1 = origin + it.x1
            ctx.fillStyle = this.color(it.f)
            this.drawBody(ctx, it.f, x0, x1, boxY, view)
            if (!expanded) continue
            this.drawMargins(ctx, it.f, x0, x1, boxY + BOX / 2, it)
            if (it.width) {
                ctx.font = `10px ${FONT}`
                ctx.textAlign = 'left'
                ctx.textBaseline = 'middle'
                ctx.fillStyle = INK
                // Keep the label in view while its feature is
                const x = Math.max(origin + it.lx, Math.min(view.left + 2, x1 - it.width))
                ctx.fillText(it.text, x, y + 6)
            }
        }
        ctx.restore()
    }

    drawBody(ctx, f, x0, x1, y, view) {
        if (f.exons?.length > 1) {
            ctx.fillRect(x0, y + BOX / 2 - 0.5, x1 - x0, 1)
            for (const e of f.exons) ctx.fillRect(view.x0(e.start), y, Math.max(1, view.x1(e.end) - view.x0(e.start)), BOX)
        } else ctx.fillRect(x0, y, x1 - x0, BOX)
        this.chevrons(ctx, f.strand, x0, x1, y, view)
    }
    drawMargins() {}

    chevrons(ctx, strand, x0, x1, y, view) {
        if ((strand !== '+' && strand !== '-') || x1 - x0 < 12) return
        const d = strand === '+' ? 2 : -2, m = y + BOX / 2
        ctx.strokeStyle = 'rgba(255,255,255,0.85)'
        ctx.lineWidth = 1
        ctx.beginPath()
        const n = Math.max(1, Math.floor((x1 - x0) / 28))
        for (let i = 0; i < n; i++) {
            const x = x0 + (i + 0.5) * (x1 - x0) / n
            if (x < view.left - 5 || x > view.right + 5) continue
            ctx.moveTo(x - d, m - 2.5)
            ctx.lineTo(x + d / 2, m)
            ctx.lineTo(x - d, m + 2.5)
        }
        ctx.stroke()
    }

    hit(x, y, view) {
        const u = x - view.px(0), row = Math.floor((y - 2) / this.rowH)
        const it = this.layout(view).items.filter(i => i.row === row).find(i => u >= i.a && u <= i.b - 4)
        return it && x >= view.left ? this.describe(it.f, view.axis.position(view.col(x))) : undefined
    }
    describe(f) {
        const fields = [['Consensus', `${f.start + 1} to ${f.end}${f.strand ? ` (${f.strand})` : ''}`]]
        if (f.score !== undefined) fields.push(['Score', f.score])
        return {title: f.name || this.name, fields, copy: [['Copy name', () => f.name || '']]}
    }
}

const measure = typeof document === 'undefined' ? {measureText: t => ({width: t.length * 6})} : document.createElement('canvas').getContext('2d')

/**
 * Alignments of other families to this consensus. Feature-level ostart/oend are 1-based and always on
 * the other family's forward strand; component ostart is 0-based (as DfamTEBrowser writes them).
 */
export class ChainTrack extends FeatureTrack {
    constructor(config, browser) {
        super({sortBy: 'score', ...config}, browser)
        this.filter = config.filterMode === 'SHOWALL' ? 'all' : 'top'
        this.overlap = config.filterOverlapThreshold ?? 0.8
        this.codes = consensusCodes(browser.consensus)
    }
    controls() {
        const set = key => v => { this[key] = v; this.version++ }
        return [
            {type: 'select', label: 'Show', value: this.filter, options: [['top', 'Top hits'], ['all', 'All hits']], set: set('filter')},
            {type: 'select', label: 'Sort', value: this.sortBy, options: [['score', 'Score'], ['length', 'Length'], ['position', 'Position'], ['name', 'Name']], set: set('sortBy')},
            ...super.controls()
        ]
    }
    summary() {
        const n = this.visible().length
        return this.filter === 'top' ? `${n} top hits of ${this.features.length}` : `${n} hits`
    }
    /** Top hits: drop a hit when a better one covers most of it. */
    visible() {
        if (this.filter === 'all') return this.features
        if (this.top?.of === this.features) return this.top.list
        const list = []
        for (const f of [...this.features].sort((a, b) => (b.score || 0) - (a.score || 0))) {
            if (!list.some(g => Math.min(f.end, g.end) - Math.max(f.start, g.start) >= this.overlap * (f.end - f.start))) list.push(f)
        }
        this.top = {of: this.features, list}
        return list
    }
    /** Unaligned bases of the other family beyond the left and right ends, as drawn. */
    static unaligned(f) {
        const before = f.ostart - 1, after = f.osize - f.oend
        return f.strand === '-' ? [after, before] : [before, after]
    }
    margins(f, x0, x1, total) {
        return ChainTrack.unaligned(f).map((n, i) => {
            const w = 26 + 6 * String(n).length
            return n > 0 && (i ? x1 + w <= total : x0 >= w) ? w : 0
        })
    }
    /** At the ends of the consensus there is no room for an arm, so the number joins the label */
    label(f, x0, x1, total) {
        const [l, r] = ChainTrack.unaligned(f), [ml, mr] = this.margins(f, x0, x1, total)
        return `${l > 0 && !ml ? `← ${l}\u00a0 ` : ''}${f.name || ''}${r > 0 && !mr ? `\u00a0 ${r} →` : ''}`
    }
    drawMargins(ctx, f, x0, x1, y, it) {
        const [left, right] = ChainTrack.unaligned(f)
        ctx.font = `9px ${FONT}`
        ctx.textBaseline = 'middle'
        for (const [n, x, d, align] of [[left, x0, -1, 'right'], [right, x1, 1, 'left']]) {
            if (!(n > 0 && (d < 0 ? it.l : it.r))) continue
            ctx.strokeStyle = DEL
            ctx.lineWidth = 1
            ctx.setLineDash([2, 2])
            ctx.beginPath()
            ctx.moveTo(x + d, y)
            ctx.lineTo(x + d * 16, y)
            ctx.stroke()
            ctx.setLineDash([])
            ctx.fillStyle = INK2
            ctx.textAlign = align
            ctx.fillText(String(n), x + d * 19, y)
        }
    }
    static operations(c) {
        return c.ops ??= [...(c.cigar || '').matchAll(/(\d+)([MIDNSHP=X])/g)].map(m => [Number(m[1]), m[2]])
    }
    drawBody(ctx, f, x0, x1, y, view) {
        const color = ctx.fillStyle, parts = f.components?.length ? f.components : [f]
        // Joins: solid when the other family is contiguous across the gap, dashed when it skips bases
        for (let i = 1; i < parts.length; i++) {
            const p = parts[i - 1], q = parts[i], contiguous = f.strand === '-' ? q.oend === p.ostart : q.ostart === p.oend
            ctx.strokeStyle = color
            ctx.lineWidth = 1
            ctx.setLineDash(contiguous ? [] : [3, 3])
            ctx.beginPath()
            ctx.moveTo(view.x1(p.end), y + BOX / 2)
            ctx.lineTo(view.x0(q.start), y + BOX / 2)
            ctx.stroke()
            ctx.setLineDash([])
        }
        const detail = view.scale >= 1.5
        for (const c of parts) {
            const a = view.x0(c.start), b = Math.max(a + 2, view.x1(c.end)), ops = detail && c.seq ? ChainTrack.operations(c) : []
            ctx.fillStyle = color
            if (!ops.length) {
                ctx.fillRect(a, y, b - a, BOX)
                this.chevrons(ctx, f.strand, a, b, y, view)
                continue
            }
            const ins = [], letters = []
            let p = c.start, s = 0
            for (const [n, op] of ops) {
                if (op === 'M' || op === '=' || op === 'X') {
                    ctx.fillRect(view.x0(p), y, view.x1(p + n) - view.x0(p), BOX)
                    if (view.scale >= 7) for (let i = 0; i < n; i++) {
                        const base = (c.seq[s + i] || '').toUpperCase(), k = classify(this.codes[p + i], base.charCodeAt(0))
                        if (k !== MATCH && k !== AMBIGUOUS) letters.push([base, view.x0(p + i)])
                    }
                    p += n
                    s += n
                } else if (op === 'D' || op === 'N') {
                    ctx.fillRect(view.x0(p), y + BOX / 2 - 0.5, view.x1(p + n) - view.x0(p), 1)
                    p += n
                } else if (op === 'I') { ins.push(p); s += n } else if (op === 'S') s += n
            }
            if (view.scale < 7) this.chevrons(ctx, f.strand, a, b, y, view)
            ctx.fillStyle = INS
            for (const q of ins) ctx.fillRect(view.x0(q) - 1, y - 1, 2, BOX + 2)
            ctx.font = `bold 10px ${MONO}`
            ctx.textAlign = 'center'
            ctx.textBaseline = 'middle'
            ctx.fillStyle = '#fff'
            for (const [t, x] of letters) if (x > view.left - 20 && x < view.right) ctx.fillText(t, x + view.scale / 2, y + BOX / 2 + 0.5)
        }
    }
    describe(f) {
        const d = super.describe(f), [l, r] = ChainTrack.unaligned(f)
        d.fields.push(['Class', classOf(f.name) || 'none'], ['Other family', `${f.ostart} to ${f.oend} of ${f.osize}`], ['Unaligned', `${l} bp left, ${r} bp right`])
        const seq = f.components?.map(c => c.seq || '').join('')
        if (seq) d.copy.push(['Copy sequence', () => `>${f.name}\n${seq}\n`])
        return d
    }
}

const CODE = {}
;[...'TCAG'].forEach((a, i) => [...'TCAG'].forEach((b, j) => [...'TCAG'].forEach((c, k) => {
    CODE[a + b + c] = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[i * 16 + j * 4 + k]
})))
const COMPLEMENT = {A: 'T', C: 'G', G: 'C', T: 'A'}

/** Protein homology with the aligned amino acids; residues unlike the translated consensus are marked. */
export class ProteinTrack extends FeatureTrack {
    codons(f) {
        if (f.codons) return f.codons
        const bases = []
        for (const e of [...(f.exons || [f])].sort((a, b) => a.start - b.start)) for (let p = e.start; p < e.end; p++) bases.push(p)
        if (f.strand === '-') bases.reverse()
        const seq = this.browser.consensus
        return f.codons = Array.from({length: Math.min(f.oSequence.length, Math.floor(bases.length / 3))}, (_, i) => {
            const at = bases.slice(i * 3, i * 3 + 3)
            const own = CODE[at.map(p => f.strand === '-' ? COMPLEMENT[seq[p]] : seq[p]).join('')], aa = f.oSequence[i].toUpperCase()
            return {at, aa, same: own === aa}
        })
    }
    drawBody(ctx, f, x0, x1, y, view) {
        super.drawBody(ctx, f, x0, x1, y, view.scale * 3 >= 8 && f.oSequence ? {...view, left: 0, right: -1, x0: p => view.x0(p), x1: p => view.x1(p)} : view)
        if (view.scale * 3 < 8 || !f.oSequence) return
        ctx.font = `bold 10px ${MONO}`
        ctx.textAlign = 'center'
        ctx.textBaseline = 'middle'
        this.codons(f).forEach(({at, aa, same}, i) => {
            // A codon split between exons is drawn at its middle base
            const joined = Math.abs(at[2] - at[0]) === 2, a = view.x0(joined ? Math.min(...at) : at[1]), b = view.x1((joined ? Math.max(...at) : at[1]) + 1)
            if (b < view.left || a > view.right) return
            if (!same || i % 2) {
                ctx.fillStyle = same ? 'rgba(255,255,255,0.14)' : i % 2 ? UNLIKE : UNLIKE_ALT
                ctx.fillRect(a, y, b - a, BOX)
            }
            ctx.fillStyle = same ? '#fff' : INK2
            ctx.fillText(aa, (a + b) / 2, y + BOX / 2 + 0.5)
        })
    }
    legend() { return this.browser.view.scale * 3 >= 8 ? [{label: 'Differs from translated consensus', color: UNLIKE}] : [] }
    describe(f, p) {
        const d = super.describe(f)
        d.fields[1] && (d.fields[1][0] = 'E-value')
        if (f.oSequence) {
            const c = this.codons(f), i = c.findIndex(q => q.at.includes(p))
            if (i >= 0) d.fields.unshift([`Residue ${i + 1}`, c[i].aa])
            d.copy.push(['Copy protein', () => `>${f.name}\n${f.oSequence}\n`])
        }
        return d
    }
}

const FORWARD = '#2b7f8c', REVERSED = '#7a4fb5'

/**
 * Self-similarity: a cartoon of what a dot plot shows (tandem arrays, repeated copies and their
 * directions, palindromes), or the dot plot itself.
 */
export class SelfPairTrack extends FeatureTrack {
    constructor(config, browser) {
        super(config, browser)
        this.mode = config.mode || 'cartoon'
    }
    setFeatures(features) {
        this.pairs = features.map(f => {
            const [ps, pe] = [f.pstart, f.pend].sort((a, b) => a - b), [ss, se] = [f.sstart, f.send].sort((a, b) => a - b)
            const [a, b] = ps < ss || (ps === ss && pe <= se) ? [[ps, pe], [ss, se]] : [[ss, se], [ps, pe]]
            return {a, b, inverted: f.strand === '-', source: f}
        })
        super.setFeatures(findStructures(this.pairs, this.browser.consensus).map(s => ({...s, name: describeStructure(s)})))
    }
    summary() {
        const n = this.features.length, p = this.pairs.length
        return `${n} structure${n === 1 ? '' : 's'} from ${p} alignment${p === 1 ? '' : 's'}`
    }
    controls() {
        return [{type: 'segment', label: 'View', primary: true, value: this.mode, options: [['cartoon', 'Cartoon'], ['dotplot', 'Dot plot']], set: v => { this.mode = v }}]
    }
    legend() { return [{label: 'Forward', color: FORWARD}, {label: 'Reverse complement', color: REVERSED}] }
    get scaled() { return this.mode === 'dotplot' }

    contentHeight(view) { return this.mode === 'dotplot' ? Math.max(120, this.plotHeight) : super.contentHeight(view) }
    draw(ctx, view, port) { this.mode === 'dotplot' ? this.drawDotPlot(ctx, view, port.height) : super.draw(ctx, view, port) }

    drawBody(ctx, s, x0, x1, y, view) {
        const m = y + BOX / 2
        const arrow = (start, end, reversed, shade = 1) => {
            const a = view.x0(start), b = Math.max(a + 2, view.x1(end)), t = Math.min(6, (b - a) / 2)
            if (b < view.left || a > view.right) return
            ctx.fillStyle = reversed ? REVERSED : FORWARD
            ctx.globalAlpha = shade
            ctx.beginPath()
            if (reversed) { ctx.moveTo(b, y); ctx.lineTo(a + t, y); ctx.lineTo(a, m); ctx.lineTo(a + t, y + BOX); ctx.lineTo(b, y + BOX) }
            else { ctx.moveTo(a, y); ctx.lineTo(b - t, y); ctx.lineTo(b, m); ctx.lineTo(b - t, y + BOX); ctx.lineTo(a, y + BOX) }
            ctx.closePath()
            ctx.fill()
            ctx.globalAlpha = 1
        }
        if (s.kind === 'tandem') {
            if (!s.period || s.period * view.scale < 5) {    // units unknown or too small to draw one by one
                ctx.fillStyle = FORWARD
                ctx.fillRect(x0, y, x1 - x0, BOX)
                this.chevrons(ctx, '+', x0, x1, y, view)
            } else for (let i = 0; i < s.copies - 0.05; i++) {
                arrow(Math.round(s.start + i * s.period), Math.min(s.end, Math.round(s.start + (i + 1) * s.period)), false, i % 2 ? 0.6 : 1)
            }
        } else if (s.kind === 'palindrome') {
            const mid = Math.round((s.start + s.end) / 2)
            arrow(s.start, mid, false)
            arrow(mid, s.end, true)
        } else {
            ctx.strokeStyle = DEL
            ctx.lineWidth = 1
            ctx.setLineDash([3, 3])
            ctx.beginPath()
            for (let i = 1, reach = s.copies[0].end; i < s.copies.length; i++) {
                if (s.copies[i].start > reach) { ctx.moveTo(view.x1(reach), m); ctx.lineTo(view.x0(s.copies[i].start), m) }
                reach = Math.max(reach, s.copies[i].end)
            }
            ctx.stroke()
            ctx.setLineDash([])
            for (const c of s.copies) arrow(c.start, c.end, c.reversed)
        }
    }

    /** Line ends of every alignment in both halves of the plot: [x, y] to [x, y] in consensus positions */
    #segments() {
        return this.pairs.flatMap(p => {
            const {a, b} = p
            if (!p.inverted && a[0] === b[0] && a[1] === b[1]) return []      // a whole array, drawn as a block
            const line = p.inverted ? [a[0], b[1], a[1], b[0]] : [a[0], b[0], a[1], b[1]]
            return [[line, p], [[line[1], line[0], line[3], line[2]], p]]
        })
    }
    #plotY(height) {
        const L = this.browser.consensus.length
        return p => height - 8 - (height - 16) * p / L
    }

    drawDotPlot(ctx, view, height) {
        const L = this.browser.consensus.length, yOf = this.#plotY(height)
        const step = [10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000].find(s => L / s <= Math.max(2, height / 40)) || 20000
        ctx.font = `10px ${FONT}`
        ctx.textBaseline = 'middle'
        for (let t = 0; t <= L; t += step) {
            ctx.fillStyle = GRID
            ctx.fillRect(view.left, yOf(t) - 0.5, view.width, 1)
            ctx.fillStyle = INK2
            ctx.textAlign = 'right'
            ctx.fillText(t.toLocaleString('en-US'), view.left - 8, yOf(t))
        }
        ctx.textAlign = 'left'
        ctx.fillText('Consensus', 10, height / 2 - 6)
        ctx.fillText('against itself', 10, height / 2 + 6)
        ctx.save()
        view.clip(ctx, height)
        const line = ([x0, y0, x1, y1], color, width) => {
            ctx.strokeStyle = color
            ctx.lineWidth = width
            ctx.beginPath()
            ctx.moveTo(view.x0(x0), yOf(y0))
            ctx.lineTo(view.x0(x1), yOf(y1))
            ctx.stroke()
        }
        line([0, 0, L, L], '#aab3bd', 1)
        for (const p of this.pairs) if (!p.inverted && p.a[0] === p.b[0] && p.a[1] === p.b[1] && p.a[1] - p.a[0] < L) {
            ctx.globalAlpha = 0.25
            ctx.fillStyle = FORWARD
            ctx.fillRect(view.x0(p.a[0]), yOf(p.a[1]), view.x1(p.a[1]) - view.x0(p.a[0]), yOf(p.a[0]) - yOf(p.a[1]))
            ctx.globalAlpha = 1
        }
        for (const [s, p] of this.#segments()) line(s, p.inverted ? REVERSED : FORWARD, 2)
        ctx.restore()
    }

    hit(x, y, view, height) {
        if (this.mode !== 'dotplot') return super.hit(x, y, view)
        if (x < view.left) return
        const yOf = this.#plotY(height)
        let best, near = 6
        for (const [[x0, y0, x1, y1], p] of this.#segments()) {
            const ax = view.x0(x0), ay = yOf(y0), dx = view.x0(x1) - ax, dy = yOf(y1) - ay
            const t = Math.max(0, Math.min(1, ((x - ax) * dx + (y - ay) * dy) / (dx * dx + dy * dy || 1)))
            const d = Math.hypot(x - ax - t * dx, y - ay - t * dy)
            if (d < near) { near = d; best = p }
        }
        return best && {
            title: best.inverted ? 'Reverse-complement alignment' : 'Forward alignment', copy: [],
            fields: [['First', `${best.a[0] + 1} to ${best.a[1]}`], ['Second', `${best.b[0] + 1} to ${best.b[1]}`], ...identity([best])]
        }
    }
    describe(s) {
        const fields = [['Consensus', `${s.start + 1} to ${s.end}`]]
        if (s.kind === 'repeat') s.copies.forEach((c, i) => fields.push([`Copy ${i + 1}`, `${c.start + 1} to ${c.end}${c.reversed ? ', reversed' : ''}`]))
        fields.push(['Alignments', s.pairs.length], ...identity(s.pairs))
        return {title: s.name, fields, copy: [['Copy sequence', () => (s.kind === 'repeat' ? s.copies : [s]).map(c => `>${this.browser.name}:${c.start + 1}-${c.end}\n${this.browser.consensus.slice(c.start, c.end)}\n`).join('')]]}
    }
}

function identity(pairs) {
    const v = pairs.map(p => p.source.identity).filter(Number.isFinite)
    if (!v.length) return []
    const lo = Math.min(...v), hi = Math.max(...v)
    return [['Identity', hi - lo < 1 ? `${hi.toFixed(0)}%` : `${lo.toFixed(0)} to ${hi.toFixed(0)}%`]]
}
