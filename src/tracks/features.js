import {Track} from './track.js'
import {classify, consensusCodes, MATCH, AMBIGUOUS} from '../msa.js'
import {joinFragments, gapBetween} from '../chain.js'
import {codingPositions, inFrame, placeResidues} from '../translate.js'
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

    get rowH() { return this.display === 'compact' ? BOX + 2 : this.boxTop + BOX + 4 }
    /** Where the boxes start in a row; labels go above */
    get boxTop() { return this.display === 'compact' ? 0 : 13 }
    label(f) { return f.name || '' }
    /** Pixels needed left and right of the box, given its extent and the width of the whole consensus */
    margins() { return [0, 0] }

    order() {
        return {
            position: (a, b) => a.start - b.start || b.end - a.end, score: (a, b) => (b.score || 0) - (a.score || 0),
            length: (a, b) => (b.end - b.start) - (a.end - a.start), name: (a, b) => (a.name || '').localeCompare(b.name || '')
        }[this.sortBy]
    }

    /** Packing and drawing share these extents, so they cannot disagree. Pixels are relative to column 0. */
    layout(view) {
        const key = [this.version, view.scale.toFixed(6), view.axis.columns].join()
        if (this.cached?.key === key) return this.cached
        const order = this.order()
        const rows = [], items = [], total = view.axis.columns * view.scale
        for (const f of [...this.visible()].sort(order)) {
            const x0 = view.axis.x0(f.start) * view.scale, x1 = Math.max(x0 + 2, view.axis.x1(f.end) * view.scale)
            const [l, r] = this.display === 'compact' ? [0, 0] : this.margins(f, x0, x1, total, view.scale)
            const text = this.label(f, x0, x1, total, view.scale)
            measure.font = `10px ${FONT}`
            const width = this.display === 'compact' ? 0 : measure.measureText(text).width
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
        this.drawBackground(ctx, view, top)
        for (const it of this.layout(view).items) {
            const y = it.row * this.rowH - top + 2
            if (y > height || y + this.rowH < 0 || origin + Math.max(it.b, it.stick ?? it.b) < view.left || origin + it.a > view.right) continue
            const boxY = y + this.boxTop, x0 = origin + it.x0, x1 = origin + it.x1
            ctx.fillStyle = this.color(it.f)
            this.drawBody(ctx, it.f, x0, x1, boxY, view)
            if (!expanded) continue
            this.drawMargins(ctx, it.f, x0, x1, boxY, it, view)
            if (it.width) {
                ctx.font = `10px ${FONT}`
                ctx.textAlign = 'left'
                ctx.textBaseline = 'middle'
                ctx.fillStyle = INK
                // Keep the label in view while its feature is
                const x = Math.max(origin + it.lx, Math.min(view.left + 2, origin + (it.stick ?? it.x1) - it.width))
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
    drawBackground() {}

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
        const inRow = this.layout(view).items.filter(i => i.row === row)
        const it = inRow.find(i => u >= i.x0 - i.l && u <= i.x1 + i.r) || inRow.find(i => u >= i.a && u <= i.b - 4)
        return it && x >= view.left ? this.describe(it.f, view.axis.position(view.col(x))) : undefined
    }
    describe(f) {
        const fields = [['Consensus', `${f.start + 1} to ${f.end}${f.strand ? ` (${f.strand})` : ''}`]]
        if (f.score !== undefined) fields.push(['Score', f.score])
        return {title: f.name || this.name, fields, copy: [['Copy name', () => f.name || '']]}
    }
}

const measure = typeof document === 'undefined' ? {measureText: t => ({width: t.length * 6})} : document.createElement('canvas').getContext('2d')

const LANE = 6              // the raised line of unaligned bases, above the top of the boxes
const TO_SCALE = 60         // longest arm drawn to scale, in pixels
const VISIBLE = 4           // shorter arms are left out
const bp = n => `${n.toLocaleString('en-US')}bp`
const smallWidth = text => { measure.font = `9px ${FONT}`; return measure.measureText(text).width }

/**
 * Alignments of other families to this consensus, drawn like the RepeatMasker track of the UCSC browser:
 * a chain of fragments, with what is not aligned in the other family as a dashed line raised above them.
 * A line without a number is to scale. A number means that it is not.
 *
 *        464      1053 ---981bp-->
 *        [ > > > > > ]
 *
 * Feature-level ostart/oend are 1-based and always on the other family's forward strand; component
 * ostart is 0-based (as DfamTEBrowser writes them).
 */
export class ChainTrack extends FeatureTrack {
    constructor(config, browser) {
        super({sortBy: 'score', ...config}, browser)
        this.filter = config.filterMode === 'SHOWALL' ? 'all' : 'top'
        this.overlap = config.filterOverlapThreshold ?? 0.8
        this.join = config.join !== false
        this.codes = consensusCodes(browser.consensus)
    }
    controls() {
        const set = key => v => { this[key] = v; this.version++ }
        return [
            {type: 'select', label: 'Show', value: this.filter, options: [['top', 'Top hits'], ['all', 'All hits']], set: set('filter')},
            {type: 'select', label: 'Sort', value: this.sortBy, options: [['score', 'Score'], ['length', 'Length'], ['position', 'Position'], ['name', 'Name']], set: set('sortBy')},
            {type: 'toggle', label: 'Join fragments', title: 'Join pieces of the same family that are only a simple insertion or deletion apart', value: this.join, set: set('join')},
            ...super.controls()
        ]
    }
    get boxTop() { return this.display === 'compact' ? 0 : 28 }
    summary() {
        const n = this.visible().length, families = new Set(this.visible().map(f => f.name)).size, all = this.chains().length
        const text = `${n} hit${n === 1 ? '' : 's'} to ${families} famil${families === 1 ? 'y' : 'ies'}`
        return n < all ? `${text}, of ${all} hits in all` : text
    }
    chains() {
        if (!this.join) return this.features
        if (this.joined?.of !== this.features) this.joined = {of: this.features, list: joinFragments(this.features)}
        return this.joined.list
    }
    static parts(f) { return f.components?.length ? f.components : [{start: f.start, end: f.end, ostart: f.ostart - 1, oend: f.oend}] }
    /** Top hits: the families with a hit that no better one mostly covers, and all the pieces of those families. */
    visible() {
        const all = this.chains()
        if (this.filter === 'all') return all
        if (this.top?.of === all) return this.top.list
        const list = [], size = f => ChainTrack.parts(f).reduce((n, p) => n + p.end - p.start, 0)
        const shared = (f, g) => ChainTrack.parts(f).reduce((n, p) => n + ChainTrack.parts(g).reduce((m, q) => m + Math.max(0, Math.min(p.end, q.end) - Math.max(p.start, q.start)), 0), 0)
        for (const f of [...all].sort((a, b) => (b.score || 0) - (a.score || 0))) {
            if (!list.some(g => shared(f, g) >= this.overlap * size(f))) list.push(f)
        }
        const names = new Set(list.map(f => f.name))
        this.top = {of: all, list: all.filter(f => names.has(f.name))}
        return this.top.list
    }
    /** Unaligned bases of the other family beyond the left and right ends, as drawn. */
    static unaligned(f) {
        const before = f.ostart - 1, after = f.osize - f.oend
        return f.strand === '-' ? [after, before] : [before, after]
    }
    /** Width of the arm for n unaligned bases */
    static arm(n, scale) { return n * scale <= TO_SCALE ? n * scale : 30 + smallWidth(bp(n)) }
    margins(f, x0, x1, total, scale) {
        return ChainTrack.unaligned(f).map((n, i) => {
            const w = n > 0 ? ChainTrack.arm(n, scale) : 0
            return w >= VISIBLE && (i ? x1 + w + 2 <= total : x0 >= w + 2) ? w : 0
        })
    }
    /** At the ends of the consensus there is no room for an arm, so its number joins the label */
    label(f, x0, x1, total, scale) {
        const [l, r] = ChainTrack.unaligned(f), [ml, mr] = this.margins(f, x0, x1, total, scale)
        const cut = (n, m) => n > 0 && !m && n * scale >= VISIBLE
        return `${cut(l, ml) ? `← ${bp(l)}\u00a0 ` : ''}${f.name || ''}${cut(r, mr) ? `\u00a0 ${bp(r)} →` : ''}`
    }
    /**
     * The pieces of one family share a block of rows, which other families do not enter. Only the first
     * piece has the family's name.
     */
    layout(view) {
        const key = [this.version, view.scale.toFixed(6), view.axis.columns].join()
        if (this.cached?.key === key) return this.cached
        const {scale, axis} = view, total = axis.columns * scale, compact = this.display === 'compact', families = new Map()
        for (const f of [...this.visible()].sort(this.order())) families.has(f.name) ? families.get(f.name).push(f) : families.set(f.name, [f])
        const items = [], blocks = [], free = (row, a, b) => row.every(([s, e]) => b <= s || a >= e)
        for (const pieces of families.values()) {
            // Rows of the block: the boxes with their arms, and the text above them, are packed separately
            const rows = [], own = []
            pieces.sort((p, q) => p.start - q.start || q.end - p.end).forEach((f, i) => {
                const x0 = axis.x0(f.start) * scale, x1 = Math.max(x0 + 2, axis.x1(f.end) * scale)
                const [l, r] = compact ? [0, 0] : this.margins(f, x0, x1, total, scale)
                const text = compact ? '' : this.label(i ? {...f, name: ''} : f, x0, x1, total, scale).trim()
                measure.font = `10px ${FONT}`
                const width = text ? measure.measureText(text).width : 0, lx = Math.max(0, Math.min(x0, total - width))
                const box = [x0 - l, x1 + r + 6], words = [lx, lx + width + (width ? 6 : 0)]
                let row = rows.findIndex(u => free(u.boxes, ...box) && (!width || free(u.words, ...words)))
                if (row < 0) row = rows.push({boxes: [], words: []}) - 1
                rows[row].boxes.push(box)
                if (width) rows[row].words.push(words)
                own.push({f, row, x0, x1, a: width ? Math.min(box[0], lx) : box[0], b: Math.max(box[1], words[1]), lx, width, text, l, r})
            })
            const a = Math.min(...own.map(i => i.a)), b = Math.max(...own.map(i => i.b)) + (own.length > 1 ? 4 : 0), n = rows.length
            let at = 0
            while (blocks.some(o => at < o.row + o.rows && o.row < at + n && a < o.b && b > o.a)) at++
            for (const i of own) i.row += at
            own[0].stick = Math.max(...own.map(i => i.x1))      // the name stays in view while any piece is
            blocks.push({row: at, rows: n, a, b, pieces: own.length})
            items.push(...own)
        }
        return this.cached = {key, items, blocks, rows: Math.max(0, ...blocks.map(o => o.row + o.rows))}
    }
    /** A band behind the pieces of one family */
    drawBackground(ctx, view, top) {
        ctx.fillStyle = '#f0f3f6'
        for (const o of this.layout(view).blocks) {
            if (o.pieces < 2) continue
            const x0 = Math.max(view.left, view.px(0) + o.a - 3), x1 = Math.min(view.right, view.px(0) + o.b - 5)
            if (x1 > x0) ctx.fillRect(x0, o.row * this.rowH - top + 1, x1 - x0, o.rows * this.rowH - 2)
        }
    }
    #dashes(ctx, x0, x1, y) {
        ctx.setLineDash([3, 2])
        ctx.beginPath()
        ctx.moveTo(x0, y)
        ctx.lineTo(x1, y)
        ctx.stroke()
        ctx.setLineDash([])
    }
    /** Dashes with the number in the middle */
    #numbered(ctx, x0, x1, y, n) {
        const text = bp(n), w = smallWidth(text), m = (x0 + x1) / 2
        this.#dashes(ctx, x0, m - w / 2 - 2, y)
        this.#dashes(ctx, m + w / 2 + 2, x1, y)
        this.#number(ctx, m, y + 0.5, text)
    }
    #number(ctx, x, y, text) {
        ctx.fillStyle = INK2
        ctx.font = `9px ${FONT}`
        ctx.textAlign = 'center'
        ctx.textBaseline = 'middle'
        ctx.fillText(text, x, y)
    }
    #path(ctx, ...points) {
        ctx.beginPath()
        points.forEach(([x, y], i) => i ? ctx.lineTo(x, y) : ctx.moveTo(x, y))
        ctx.stroke()
    }
    /** The arms: to scale and ending in a bar, or numbered and ending in an arrow */
    drawMargins(ctx, f, x0, x1, top, it, view) {
        const y = top - LANE, [left, right] = ChainTrack.unaligned(f)
        ctx.strokeStyle = INK2
        ctx.lineWidth = 1
        for (const [n, x, d, w] of [[left, x0, -1, it.l], [right, x1, 1, it.r]]) {
            if (!w) continue
            const end = x + d * w, s = Math.min(x, end), e = Math.max(x, end)
            this.#path(ctx, [x, top], [x, y])
            if (n * view.scale <= TO_SCALE) {
                this.#dashes(ctx, s, e, y)
                this.#path(ctx, [end, y - 3], [end, y + 3])
            } else {
                this.#numbered(ctx, s, e, y, n)
                this.#path(ctx, [end - d * 4, y - 3], [end, y], [end - d * 4, y + 3])
            }
        }
        this.drawPositions(ctx, f, y, view)
    }
    /**
     * How the bases between two fragments are drawn: `peak` when the other family skips none (or repeats
     * some), otherwise a raised line from `a` to `b`, which is wider or narrower than the gap below it.
     */
    static between(p, q, strand, view) {
        const {gap, unaligned} = gapBetween(p, q, strand), x0 = view.x1(p.end), x1 = view.x0(q.start)
        if (unaligned <= 0) return {x0, x1, unaligned, peak: true, over: x0 > x1 ? (x0 - x1) / 2 + 3 : 0}
        const mid = (x0 + x1) / 2, width = unaligned * view.scale
        const spread = 0.3 * Math.min(view.x1(p.end) - view.x0(p.start), view.x1(q.end) - view.x0(q.start))
        const room = Math.max(0, x1 - x0) + 2 * spread, text = smallWidth(bp(unaligned)) + 4
        const scaled = width <= Math.max(x1 - x0, Math.min(room, TO_SCALE))
        const w = scaled ? width : Math.min(room, Math.max(text, x1 - x0 + 12))
        // Half a piece on either side, so that the numbers of neighbouring joins cannot meet
        const fits = text / 2 <= Math.min(mid - (view.x0(p.start) + x0) / 2, (x1 + view.x1(q.end)) / 2 - mid)
        const a = mid - w / 2, b = mid + w / 2
        return {x0, x1, gap, unaligned, scaled, a, b, fits, over: Math.max(0, x0 - (scaled || !fits ? a : Math.min(a, mid - text / 2)))}
    }
    drawJoin(ctx, p, q, f, top, view) {
        const j = ChainTrack.between(p, q, f.strand, view), y = top - LANE
        ctx.strokeStyle = INK2
        ctx.lineWidth = 1
        if (j.peak) return this.#path(ctx, [j.x0, top], [(j.x0 + j.x1) / 2, y], [j.x1, top])
        this.#path(ctx, [j.x0, top], [j.a, y])
        this.#path(ctx, [j.x1, top], [j.b, y])
        if (j.scaled) this.#dashes(ctx, j.a, j.b, y)
        else if (j.fits) {
            // Above the line: the lines sweeping up from the boxes would run through it
            this.#dashes(ctx, j.a, j.b, y)
            this.#number(ctx, (j.a + j.b) / 2, y - 6.5, bp(j.unaligned))
        }
        else {      // no room for the number: two strokes say that the line is not to scale
            const m = (j.a + j.b) / 2
            if (j.b - j.a > 10) { this.#dashes(ctx, j.a, m - 3, y); this.#dashes(ctx, m + 3, j.b, y) }
            this.#path(ctx, [m - 3, y + 3], [m, y - 3])
            this.#path(ctx, [m, y + 3], [m + 3, y - 3])
        }
    }
    /** Where each fragment starts and ends in the other family, above its edges */
    drawPositions(ctx, f, y, view) {
        const parts = ChainTrack.parts(f), joins = parts.slice(1).map((q, i) => ChainTrack.between(parts[i], q, f.strand, view).over)
        ctx.font = `9px ${FONT}`
        ctx.textBaseline = 'middle'
        ctx.fillStyle = INK2
        parts.forEach((p, i) => {
            const [l, r] = (f.strand === '-' ? [p.oend, p.ostart + 1] : [p.ostart + 1, p.oend]).map(String)
            const a = view.x0(p.start) + (joins[i - 1] || 0) + 3, b = view.x1(p.end) - (joins[i] || 0) - 3
            if (smallWidth(l) + smallWidth(r) + 8 > b - a) return
            ctx.textAlign = 'left'
            ctx.fillText(l, a, y + 0.5)
            ctx.textAlign = 'right'
            ctx.fillText(r, b, y + 0.5)
        })
    }
    static operations(c) {
        return c.ops ??= [...(c.cigar || '').matchAll(/(\d+)([MIDNSHP=X])/g)].map(m => [Number(m[1]), m[2]])
    }
    drawBody(ctx, f, x0, x1, y, view) {
        const color = ctx.fillStyle, parts = ChainTrack.parts(f)
        for (let i = 1; i < parts.length; i++) {
            if (this.display !== 'compact') { this.drawJoin(ctx, parts[i - 1], parts[i], f, y, view); continue }
            ctx.fillStyle = color
            ctx.fillRect(view.x1(parts[i - 1].end), y + BOX / 2 - 0.5, view.x0(parts[i].start) - view.x1(parts[i - 1].end), 1)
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
        // Fragments that touch or overlap are one block of colour without a line between them
        ctx.fillStyle = '#fff'
        for (let i = 1; i < parts.length; i++) if (parts[i].start <= parts[i - 1].end) ctx.fillRect(view.x0(parts[i].start) - 0.5, y, 1, BOX)
    }
    describe(f) {
        const d = super.describe(f), [l, r] = ChainTrack.unaligned(f)
        d.fields.push(['Class', classOf(f.name) || 'none'], ['Other family', `${f.ostart} to ${f.oend} of ${f.osize}`], ['Unaligned', `${l} bp left, ${r} bp right`])
        if (f.components?.length > 1) f.components.forEach((c, i) => d.fields.push([`Fragment ${i + 1}`, `${c.start + 1} to ${c.end}, other family ${c.ostart + 1} to ${c.oend}`]))
        if (f.joined) d.fields.push(['Joined', `${f.joined} hits, a simple insertion or deletion apart`])
        const seq = f.components?.map(c => c.seq || '').join('')
        if (seq) d.copy.push(['Copy sequence', () => `>${f.name}\n${seq}\n`])
        return d
    }
}

/** Protein homology with the aligned amino acids; residues unlike the translated consensus are marked. */
export class ProteinTrack extends FeatureTrack {
    codons(f) {
        const exons = [...(f.exons || [f])].sort((a, b) => f.strand === '-' ? b.start - a.start : a.start - b.start)
        return f.codons ??= inFrame(this.browser.consensus, codingPositions(exons, f.strand), f.strand, f.oSequence)
    }
    drawBody(ctx, f, x0, x1, y, view) {
        super.drawBody(ctx, f, x0, x1, y, view.scale * 3 >= 8 && f.oSequence ? {...view, left: 0, right: -1, x0: p => view.x0(p), x1: p => view.x1(p)} : view)
        this.drawResidues(ctx, f, y, view)
        ctx.fillStyle = INS
        for (const p of this.shifts(f)) ctx.fillRect((f.strand === '-' ? view.x1(p + 1) : view.x0(p)) - 1, y - 2, 2, BOX + 4)
    }
    /** First bases after a frameshift */
    shifts(f) { return f.shifts || [] }
    drawResidues(ctx, f, y, view) {
        if (view.scale * 3 < 8 || !f.oSequence) return
        ctx.font = `bold 10px ${MONO}`
        ctx.textAlign = 'center'
        ctx.textBaseline = 'middle'
        this.codons(f).forEach(({at, aa, same, i}) => {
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
    legend() {
        return [...(this.features.some(f => this.shifts(f).length) ? [{label: 'Frameshift', color: INS}] : []),
            ...(this.browser.view.scale * 3 >= 8 ? [{label: 'Differs from translated consensus', color: UNLIKE}] : [])]
    }
    describe(f, p) {
        const d = super.describe(f)
        d.fields[1] && (d.fields[1][0] = 'E-value')
        if (f.shifts?.length) d.fields.push(['Frameshifts', f.shifts.length])
        if (f.oSequence) {
            const c = this.codons(f), i = c.findIndex(q => q.at.includes(p))
            if (i >= 0) d.fields.unshift([`Residue ${c[i].i + 1}`, c[i].aa])
            d.copy.push(['Copy protein', () => `>${f.name}\n${f.oSequence}\n`])
        }
        return d
    }
}

const CURATED = '#0f766e'       // no repeat class has this colour

/**
 * Coding sequences annotated by curators. Drawn like the protein homology, but in one colour of their own.
 * `exons` are in the order they are translated: some sequences run off the end of the consensus and on at
 * its start. The stored protein may have been read through frameshifts, so its residues are aligned to the bases.
 */
export class CodingTrack extends ProteinTrack {
    color() { return CURATED }
    controls() { return super.controls().filter(c => c.label === 'Display') }
    codons(f) { return f.codons ??= f.oSequence ? placeResidues(this.browser.consensus, codingPositions(f.exons, f.strand), f.strand, f.oSequence) : [] }
    shifts(f) { return this.codons(f).filter(c => c.shift).map(c => c.at[0]) }
    describe(f, p) {
        const d = super.describe(f, p), residue = d.fields.filter(([k]) => k.startsWith('Residue')), {info = {}} = f
        const length = f.exons.reduce((n, e) => n + e.end - e.start, 0)
        d.fields = [...residue, ['Consensus', `${f.exons.map(e => `${e.start + 1} to ${e.end}`).join(', ')}${f.strand === '-' ? ' (-)' : ''}`],
            ['Length', `${length.toLocaleString('en-US')} bp${f.oSequence ? `, ${f.oSequence.length.toLocaleString('en-US')} aa` : ''}`],
            ...Object.entries(info).filter(([, v]) => v !== null && v !== undefined && v !== '')]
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
            } else if (s.units) s.units.forEach((u, i) => arrow(u.start, u.end, false, i % 2 ? 0.6 : 1))
            else for (let i = 0; i < s.copies - 0.05; i++) {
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
        const copies = s.kind === 'repeat' ? s.copies : s.units || []
        copies.forEach((c, i) => fields.push([`Copy ${i + 1}`, `${c.start + 1} to ${c.end}${c.reversed ? ', reversed' : ''}`]))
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
