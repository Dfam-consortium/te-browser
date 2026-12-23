import {Track} from './track.js'
import {ABSENT, DELETION, MATCH, TRANSITION, TRANSVERSION, CPG, AMBIGUOUS} from '../msa.js'
import {clusterRows} from '../cluster.js'
import {FONT, MONO, INK, INK2, FAINT, GRID, BAR, DEL, TS, TV, INS, CPG_COLOR, OTHER, BASES, ramp, rgb, fit, pct} from '../theme.js'

const CLASS_COLORS = {[TRANSITION]: TS, [TRANSVERSION]: TV, [CPG]: CPG_COLOR, [AMBIGUOUS]: OTHER}
const CHANGE = {[TRANSITION]: 'transition', [TRANSVERSION]: 'transversion', [CPG]: 'CpG change', [AMBIGUOUS]: 'ambiguous'}
const GROUP_HEAD = 18, GROUP_DEPTH = 40, GROUP_GAP = 4       // of a group in the overview
const LETTER = 7      // smallest column width for letters
const FULL_RAMP = 0.5 // difference shown with the darkest overview colour

export class MsaTrack extends Track {

    static modes = [['overview', 'Overview'], ['differences', 'Differences'], ['residues', 'Residues'], ['fragments', 'Fragments']]

    constructor(config, browser) {
        super({name: 'Seed alignment', ...config}, browser)
        this.plotHeight = config.height || 420
        this.msa = browser.msa
        const big = this.msa.rows.length > 100
        this.mode = config.mode || (big ? 'overview' : 'differences')
        // Grouping belongs to the overview; the other views only sort. `groups` was once a view of its own.
        this.groupBy = config.groupBy || (config.mode === 'groups' ? 'variants' : 'none')
        this.groupDepth = config.groupDepth ?? config.mode === 'groups'
        this.sequences = config.mode !== 'groups'
        if (config.mode === 'groups') this.mode = 'overview'
        this.sortBy = config.sortBy || 'start'
        this.colorBy = config.colorBy || 'change'
        this.rowHeight = config.rowHeight || (big ? 5 : 11)
        this.pack = !!config.pack
        this.inView = !!config.inView
        // Old families differ nearly everywhere: averaging along the sequence shows regional patterns instead
        this.smooth = config.smooth ?? (this.msa.divergence > 0.1 ? 9 : 1)
        const prefix = /^[^:]+:/.exec(this.msa.rows[0].name)?.[0]
        this.prefix = prefix && this.msa.rows.length > 1 && this.msa.rows.every(r => r.name.startsWith(prefix)) ? prefix.length : 0
        this.version = 0
        this.groupCache = {}
    }

    get scaled() { return this.mode === 'overview' ? this.showsSequences : this.mode === 'fragments' }
    /** Without its sequences a group is only its depth and change, so one of the two is always shown. */
    get showsSequences() { return this.sequences || !this.groupDepth || !this.grouped }
    /** True if the overview has groups to tell apart. A single one would only repeat the depth track. */
    get grouped() { return this.mode === 'overview' && this.groupBy !== 'none' && this.groups().length > 1 }
    get fitLimit() { return 1200 }      // thousands of rows would push the other tracks off the page

    summary() {
        const m = this.msa
        return `${m.rows.length.toLocaleString('en-US')} sequences · ${pct(m.divergence)} mean divergence, excluding CpG`
    }

    controls() {
        const change = (key, f) => v => { this[key] = v; this.version++; f?.(v) }
        const list = [{type: 'segment', label: 'View', primary: true, value: this.mode, options: MsaTrack.modes, set: v => this.setMode(v)}]
        if (this.mode === 'fragments') return list
        const overview = this.mode === 'overview'
        if (overview) {
            const options = [['none', 'None'], ['variants', 'Linked variants'], ['divergence', 'Divergence'], ['start', '5′ start']]
            list.push({type: 'select', label: 'Group', value: this.groupBy, options, set: change('groupBy')})
            if (this.grouped) {
                list.push({type: 'toggle', label: 'Depth and change', title: 'Show the depth of each group, and where it differs from the consensus', value: this.groupDepth, set: change('groupDepth')})
                if (this.groupDepth) list.push({type: 'toggle', label: 'Sequences', title: 'Show the sequences of each group', value: this.sequences, set: change('sequences')})
                if (!this.showsSequences) return list
            }
        }
        const base = /^base:(\d+)$/.exec(this.sortBy)
        list.push({
            type: 'select', label: 'Sort', value: overview && this.sortBy === 'variants' ? 'start' : this.sortBy, set: change('sortBy'),
            options: [...(overview ? [] : [['variants', 'Linked variants']]), ['start', 'Start'], ['divergence', 'Divergence'], ['length', 'Length'], ['strand', 'Strand'], ['name', 'Name'], ['file', 'File order'],
                ...(base ? [[this.sortBy, `Base at ${Number(base[1]) + 1}`]] : [])]
        })
        if (this.mode === 'overview') {
            const options = [1, 5, 9, 21, 51].filter(n => n === 1 || n < this.msa.length / 4).map(n => [String(n), n === 1 ? 'None' : `${n} bp`])
            list.push({type: 'select', label: 'Smoothing', value: String(this.smooth), options, set: v => { this.smooth = Number(v); this.version++ }})
            return list
        }
        list.push({type: 'select', label: 'Colour', value: this.colorBy, options: [['change', 'Change type'], ['base', 'Base']], set: change('colorBy')})
        list.push({type: 'toggle', label: 'Share rows', title: 'Put fragments that do not overlap on the same row', value: this.pack, set: change('pack')})
        list.push({type: 'toggle', label: 'Only rows in view', title: 'Hide sequences that do not cover the visible range', value: this.inView, set: change('inView')})
        if (this.mode === 'differences') list.push({type: 'range', label: 'Row height', value: this.rowHeight, min: 1, max: 16, set: change('rowHeight')})
        return list
    }

    setMode(mode) {
        this.mode = mode
        this.version++
        if (mode === 'residues' && this.browser.view.scale < 9) this.browser.zoomToScale(10)
    }

    legend() {
        const change = [{label: 'Transition', color: TS}, {label: 'Transversion', color: TV}, {label: 'CpG change', color: CPG_COLOR}]
        if (this.mode === 'overview') return [...(this.grouped && this.groupDepth ? change : []), ...(this.showsSequences ? [{label: 'Identical to consensus', color: rgb(ramp(0))}, {label: `${FULL_RAMP * 100}% different`, color: rgb(ramp(1))}, {label: 'White: no sequence'}] : [])]
        if (this.mode === 'fragments') return [{label: '1 copy', color: rgb(ramp(0.25))}, {label: 'Most copies', color: rgb(ramp(1))}]
        return [...(this.colorBy === 'base' ? Object.entries(BASES).map(([label, color]) => ({label, color})) : change),
            {label: 'Insertion', color: INS}, {label: 'Deletion', color: DEL, shape: 'line'}]
    }

    // ---- Row order ------------------------------------------------------------------------------

    groups() {
        const by = this.mode === 'overview' ? this.groupBy : this.sortBy === 'variants' ? 'variants' : 'none'
        return this.groupCache[by] ??= this.#makeGroups(by).filter(g => g.rows.length)
    }

    #makeGroups(by) {
        const rows = this.msa.rows
        if (by === 'variants') {
            return clusterRows(this.msa).map(g => ({rows: g.rows, label: g.variants.join(' ') || 'No variants of its own'}))
        }
        if (by === 'divergence') {
            const order = [...rows].sort((a, b) => a.divergence - b.divergence), n = order[0].divergence === order.at(-1).divergence ? 1 : Math.min(4, order.length)
            return Array.from({length: n}, (_, i) => {
                const part = order.slice(Math.floor(i * order.length / n), Math.floor((i + 1) * order.length / n))
                return {rows: part.map(r => r.index), label: `Divergence ${pct(part[0].divergence)} to ${pct(part.at(-1).divergence)}`}
            })
        }
        if (by === 'start') {
            const edges = [0, 0.05, 0.25, 0.5, 0.75, 1.01], L = this.msa.length
            return edges.slice(1).map((hi, i) => ({
                rows: rows.filter(r => r.start / L >= edges[i] && r.start / L < hi).map(r => r.index),
                label: i ? `Starts at ${Math.floor(edges[i] * L) + 1} to ${Math.min(L, Math.floor(hi * L))}` : '5′ end present'
            }))
        }
        return [{rows: rows.map(r => r.index), label: ''}]
    }

    /** Why a grouping shows no groups */
    ungrouped() {
        const n = this.msa.rows.length
        if (this.mode !== 'overview' || this.groupBy === 'none' || this.groups().length > 1) return ''
        if (n === 1) return 'Not grouped: there is only one sequence.'
        const all = `all ${n.toLocaleString('en-US')} sequences`
        return `Not grouped: ${{
            divergence: `${all} have the same divergence`, start: `${all} start in the same part of the consensus`
        }[this.groupBy] || `no linked variants found in ${all}`}.`
    }

    /** Height of the overview that does not depend on the number of sequences: headings and depths */
    get groupHeight() {
        if (!this.grouped) return this.ungrouped() ? GROUP_HEAD : 0
        return this.layout().spans.length * (GROUP_HEAD + (this.groupDepth ? GROUP_DEPTH : 0) + (this.showsSequences ? GROUP_GAP : 0))
    }
    /** Where the parts of the overview are: a heading, depth and sequences for each group, in `height` pixels. */
    blocks(height) {
        const {lines, spans} = this.layout(), room = height - this.groupHeight, depth = this.grouped && this.groupDepth ? GROUP_DEPTH : 0
        const head = this.groupHeight ? GROUP_HEAD : 0, least = this.showsSequences ? Math.min(6, room / spans.length) : 0
        let y = 0
        return spans.map(s => {
            const map = this.showsSequences ? least + (room - least * spans.length) * (s.to - s.from) / lines.length : 0
            const b = {...s, y, depthY: y + head, mapY: y + head + depth, map}
            y = b.mapY + map + (this.grouped && this.showsSequences ? GROUP_GAP : 0)
            return {...b, end: y}
        })
    }
    resize(height) { this.plotHeight = this.mode === 'overview' ? Math.max(60, height - this.groupHeight) : height }

    /** Lines of row indices, in display order, with the extent of each group. */
    layout() {
        const detail = this.mode === 'differences' || this.mode === 'residues'
        const [a, b] = this.inView && detail ? this.browser.view.range() : [0, Infinity]
        const key = [this.version, a, b].join()
        if (this.cached?.key === key) return this.cached
        const {rows} = this.msa, lines = [], spans = [], shown = i => b === Infinity || (rows[i].start < b && rows[i].end > a)
        const cmp = this.#comparator()
        const pack = this.pack && detail
        for (const g of this.groups()) {
            const from = lines.length, members = g.rows.filter(shown)
            if (!members.length) continue
            if (pack) {
                const ends = []
                for (const i of members.sort((a, b) => rows[a].start - rows[b].start)) {
                    let k = ends.findIndex(e => e + 10 <= rows[i].start)
                    if (k < 0) { k = ends.length; lines.push([]) }
                    ends[k] = rows[i].end
                    lines[from + k].push(i)
                }
            } else for (const i of members.sort((a, b) => cmp(rows[a], rows[b]) || a - b)) lines.push([i])
            spans.push({from, to: lines.length, label: g.label, count: members.length, group: g})
        }
        return this.cached = {key, lines, spans, pack}
    }

    #comparator() {
        const at = /^base:(\d+)$/.exec(this.sortBy)
        if (at) {
            const p = Number(at[1]), rank = r => { const i = 'ACGT-'.indexOf(this.msa.baseAt(r, p) || '?'); return i < 0 ? 9 : i }
            return (a, b) => rank(a) - rank(b)
        }
        return {
            variants: (a, b) => a.start - b.start || b.end - a.end,     // within a group
            start: (a, b) => a.start - b.start || b.end - a.end,
            divergence: (a, b) => a.divergence - b.divergence,
            length: (a, b) => (b.end - b.start) - (a.end - a.start),
            strand: (a, b) => (a.strand === '-') - (b.strand === '-') || a.start - b.start,
            name: (a, b) => a.name.localeCompare(b.name, undefined, {numeric: true}),
            file: () => 0
        }[this.sortBy] || (() => 0)
    }

    get rowH() { return this.mode === 'residues' ? 15 : this.rowHeight }

    contentHeight() {
        if (this.mode === 'fragments') return Math.max(200, this.plotHeight)
        if (this.mode === 'overview') {
            const {lines, spans} = this.layout()
            return this.groupHeight + (this.showsSequences ? Math.min(this.plotHeight, Math.max(lines.length * 5, spans.length * 10)) : 0)
        }
        return this.layout().lines.length * this.rowH
    }

    // ---- Drawing --------------------------------------------------------------------------------

    draw(ctx, view, port) {
        this[{overview: 'drawOverview', fragments: 'drawFragments'}[this.mode] || 'drawRows'](ctx, view, port)
    }

    /** Bands beside the rows of each group; names when rows are tall enough. */
    #gutter(ctx, view, {top, height}, rowH) {
        const {lines, spans, pack} = this.layout()
        ctx.save()
        ctx.beginPath()
        ctx.rect(0, 0, view.left, height)
        ctx.clip()
        const names = rowH >= 9 && !pack
        ctx.textBaseline = 'middle'
        if (names) {
            ctx.font = `${Math.min(10, rowH - 1)}px ${FONT}`
            ctx.fillStyle = INK2
            ctx.textAlign = 'right'
            for (let l = Math.floor(top / rowH); l < Math.min(lines.length, (top + height) / rowH); l++) {
                ctx.fillText(fit(ctx, this.msa.rows[lines[l][0]].name.slice(this.prefix), view.left - 20), view.left - 8, (l + 0.5) * rowH - top)
            }
        }
        if (spans.length > 1 || (!names && spans.length)) spans.forEach((s, k) => {
            const y0 = Math.max(0, s.from * rowH - top), y1 = Math.min(height, s.to * rowH - top)
            if (y1 <= y0) return
            ctx.fillStyle = k % 2 ? '#aab5c0' : '#6f7d8b'
            if (spans.length > 1) ctx.fillRect(view.left - 5, y0, 3, Math.max(1, y1 - y0 - 1))
            if (names) return
            ctx.font = `10px ${FONT}`
            ctx.textAlign = 'left'
            ctx.fillStyle = INK2
            const text = s.label ? s.label.split(' ') : [], out = [`${s.count.toLocaleString('en-US')} sequences`]
            // Wrap the label over as many lines as the band has room for
            for (const w of text) {
                const last = out.length > 1 ? `${out.at(-1)} ${w}` : ''
                if (last && ctx.measureText(last).width < view.left - 26) out[out.length - 1] = last
                else out.push(w)
            }
            out.slice(0, Math.floor((y1 - y0) / 12)).forEach((t, i) => ctx.fillText(t, 10, y0 + 8 + i * 12))
        })
        ctx.restore()
    }

    #separators(ctx, view, {top, height}, rowH) {
        ctx.fillStyle = '#6f7d8b'
        for (const s of this.layout().spans.slice(1)) {
            const y = s.from * rowH - top
            if (y > 0 && y < height) ctx.fillRect(view.left, y - 0.5, view.width, 1)
        }
    }

    drawOverview(ctx, view, {top, height}) {
        const {axis} = view, c0 = Math.max(0, Math.floor(view.start)), c1 = Math.min(axis.columns, Math.ceil(view.end))
        const full = this.showsSequences ? height : this.groupHeight, note = this.ungrouped()
        const key = [this.version, c0, c1, Math.round(view.width), axis.columns].join()
        if (this.images?.key !== key) this.images = {key, list: new Map()}
        this.blocks(full).forEach((b, k) => {
            if (b.y > top + height || b.end < top) return
            const n = `${b.count.toLocaleString('en-US')} sequence${b.count === 1 ? '' : 's'}`
            ctx.textBaseline = 'middle'
            ctx.textAlign = 'left'
            ctx.fillStyle = INK2
            if (this.grouped) {
                const divergence = `${pct(this.#profile(b.group).divergence)} mean divergence`
                ctx.font = `11px ${FONT}`
                ctx.fillText(fit(ctx, `${b.label} · ${divergence}`, view.width), view.left, b.y - top + 10)
                ctx.font = `bold 11px ${FONT}`
                ctx.fillStyle = INK
                ctx.fillText(n, 10, b.y - top + 10)
                ctx.fillStyle = k % 2 ? '#aab5c0' : '#6f7d8b'
                ctx.fillRect(view.left - 5, b.depthY - top, 3, b.mapY + b.map - b.depthY)
                if (this.groupDepth) this.#drawDepth(ctx, view, b.group, b.depthY - top, GROUP_DEPTH - 5)
            } else {
                ctx.font = `11px ${FONT}`
                if (note) ctx.fillText(fit(ctx, note, view.width), view.left, 10 - top)
                ctx.font = `10px ${FONT}`
                ctx.fillText(n, 10, b.mapY - top + 8)
            }
            if (!b.map) return
            const H = Math.max(1, Math.min(b.to - b.from, Math.round(b.map))), at = `${k},${H}`
            if (!this.images.list.has(at)) {
                if (this.images.list.size > 40) this.images.list.clear()        // while the height is dragged
                this.images.list.set(at, this.#shade(this.layout().lines.slice(b.from, b.to), axis, c0, c1, view, H))
            }
            ctx.save()
            view.clip(ctx, height)
            ctx.imageSmoothingEnabled = false
            ctx.drawImage(this.images.list.get(at), view.px(c0), b.mapY - top, view.px(c1) - view.px(c0), b.map)
            ctx.restore()
        })
    }

    /** An image of these sequences, shaded by their difference from the consensus */
    #shade(lines, axis, c0, c1, view, H) {
        const {msa} = this, n = c1 - c0, W = Math.max(1, Math.min(n, Math.round(view.width)))
        const present = new Float32Array(W * H), different = new Float32Array(W * H), xCells = new Uint32Array(W), yCells = new Uint32Array(H)
        const xOf = Int32Array.from({length: n}, (_, i) => Math.floor(i * W / n))
        for (let i = 0; i < n; i++) xCells[xOf[i]]++
        lines.forEach((line, l) => {
            const y = Math.floor(l * H / lines.length), row = msa.rows[line[0]]
            yCells[y]++
            // Only the part this copy covers
            const from = Math.max(0, axis.x0(row.start) - c0), to = Math.min(n, axis.x1(row.end) - c0)
            for (let i = from; i < to; i++) {
                const ins = axis.insertion(c0 + i), o = y * W + xOf[i]
                if (ins >= 0) { if (row.cells[ins] !== 45) present[o]++; continue }
                const k = msa.classAt(row, axis.expanded ? axis.position(c0 + i) : c0 + i)
                if (k === ABSENT || k === DELETION) continue
                present[o]++
                if (k === TRANSITION || k === TRANSVERSION) different[o]++
                else if (k === CPG) different[o] += 0.35     // recessive here too
            }
        })
        // Smoothing averages the difference over neighbouring cells of the same row, weighted by bases present
        const half = Math.floor(this.smooth * W / n / 2)
        const share = (o, x) => {
            let p = 0, d = 0
            for (let i = Math.max(0, x - half); i <= Math.min(W - 1, x + half); i++) { p += present[o + i]; d += different[o + i] }
            return d / p
        }
        const canvas = document.createElement('canvas')
        canvas.width = W
        canvas.height = H
        const g = canvas.getContext('2d'), image = g.createImageData(W, H)
        for (let y = 0; y < H; y++) for (let x = 0; x < W; x++) {
            const o = y * W + x, cells = xCells[x] * yCells[y]
            if (!present[o]) continue
            const [r, gg, b] = ramp(share(y * W, x) / FULL_RAMP)
            image.data.set([r, gg, b, Math.round(255 * present[o] / cells)], o * 4)
        }
        g.putImageData(image, 0, 0)
        return canvas
    }

    drawRows(ctx, view, port) {
        const {lines} = this.layout(), {msa} = this, {axis} = view, h = this.rowH, {top, height} = port
        this.#gutter(ctx, view, port, h)
        ctx.save()
        view.clip(ctx, height)
        const residues = this.mode === 'residues', letters = view.scale >= LETTER && h >= 10
        const [a, b] = view.range(), gap = h >= 4 ? 1 : 0, barH = h - gap, w = Math.max(1, view.scale)
        const color = (k, c) => this.colorBy === 'base' && k !== AMBIGUOUS ? BASES[c] || OTHER : CLASS_COLORS[k]
        // Collected per colour, then drawn in layers
        const bars = [], dels = [], marks = new Map(), ticks = [], text = [], inserted = []
        for (let l = Math.floor(top / h); l < Math.min(lines.length, Math.ceil((top + height) / h)); l++) {
            const y = l * h - top
            for (const i of lines[l]) {
                const row = msa.rows[i], s = Math.max(a, row.start), e = Math.min(b, row.end)
                if (s >= e) continue
                let from = s, k = msa.classAt(row, s)
                for (let p = s; p < e; p++) {
                    const next = p + 1 < e ? msa.classAt(row, p + 1) : -1
                    if (k !== MATCH && k !== DELETION) {
                        const c = msa.baseAt(row, p), key = color(k, c)
                        if (!marks.has(key)) marks.set(key, [])
                        marks.get(key).push(view.x0(p), y)
                        if (letters) text.push(c, view.x0(p), y, '#fff')
                    } else if (letters && residues && k === MATCH) text.push(msa.baseAt(row, p), view.x0(p), y, INK2)
                    if (next === -1 || (next === DELETION) !== (k === DELETION)) {
                        (k === DELETION ? dels : bars).push(view.x0(from), y, view.x1(p + 1) - view.x0(from))
                        from = p + 1
                    }
                    k = next
                }
                if (axis.expanded) for (let d = axis.x0(s); d < axis.x1(e); d++) {
                    const ins = axis.insertion(d)
                    if (ins < 0) continue
                    if (row.cells[ins] !== 45) {
                        inserted.push(view.px(d), y)
                        if (letters) text.push(String.fromCharCode(row.cells[ins]), view.px(d), y, '#fff')
                    }
                } else for (const {pos, len} of row.insertions) if (pos > a && pos < b) ticks.push(view.x0(pos), y, len)
            }
        }
        ctx.fillStyle = BAR
        for (let i = 0; i < bars.length; i += 3) ctx.fillRect(bars[i], bars[i + 1], bars[i + 2], barH)
        if (axis.expanded) {    // insertion columns: blank unless the sequence has a base there
            ctx.fillStyle = '#fff'
            for (let d = Math.max(0, Math.floor(view.start)); d < Math.min(axis.columns, view.end); d++) {
                if (axis.insertion(d) >= 0) ctx.fillRect(view.px(d), 0, view.scale + 0.3, height)
            }
        }
        ctx.fillStyle = DEL
        for (let i = 0; i < dels.length; i += 3) ctx.fillRect(dels[i], dels[i + 1] + barH / 2 - 0.5, dels[i + 2], Math.min(1, barH))
        for (const [c, list] of marks) {
            ctx.fillStyle = c
            for (let i = 0; i < list.length; i += 2) ctx.fillRect(list[i], list[i + 1], w, barH)
        }
        ctx.fillStyle = INS
        for (let i = 0; i < inserted.length; i += 2) ctx.fillRect(inserted[i], inserted[i + 1], w, barH)
        for (let i = 0; i < ticks.length; i += 3) {
            const x = ticks[i], y = ticks[i + 1]
            ctx.fillRect(x - 0.75, y, 1.5, barH)
            if (barH >= 8) { ctx.fillRect(x - 2.5, y, 5, 1.5); ctx.fillRect(x - 2.5, y + barH - 1.5, 5, 1.5) }
        }
        if (letters) {
            ctx.font = `${Math.min(11, h - 2)}px ${MONO}`
            ctx.textAlign = 'center'
            ctx.textBaseline = 'middle'
            for (let i = 0; i < text.length; i += 4) {
                ctx.fillStyle = text[i + 3]
                ctx.fillText(text[i], text[i + 1] + view.scale / 2, text[i + 2] + barH / 2 + 0.5)
            }
        }
        this.#separators(ctx, view, port, h)
        ctx.restore()
    }

    #profile(group) {
        if (group.profile) return group.profile
        const {msa} = this, L = msa.length
        const d = {depth: new Uint32Array(L), present: new Uint32Array(L), ts: new Uint32Array(L), tv: new Uint32Array(L), cpg: new Uint32Array(L)}
        let aligned = 0, mismatches = 0
        for (const i of group.rows) {
            const r = msa.rows[i]
            aligned += r.aligned
            mismatches += r.mismatches
            for (let p = r.start; p < r.end; p++) {
                const k = msa.classAt(r, p)
                d.depth[p]++
                if (k !== DELETION) d.present[p]++
                if (k === TRANSITION) d.ts[p]++; else if (k === TRANSVERSION) d.tv[p]++; else if (k === CPG) d.cpg[p]++
            }
        }
        d.divergence = aligned ? mismatches / aligned : 0
        return group.profile = d
    }

    /** Grey height: share of the group present. Colour: share of those that differ. */
    #drawDepth(ctx, view, group, y, H) {
        const [a, b] = view.range(), f = this.#profile(group), n = group.rows.length, bins = new Map()
        ctx.save()
        ctx.beginPath()
        ctx.rect(view.left, y, view.width, H + 1)
        ctx.clip()
        for (let p = a; p < b; p++) {
            const [x, w] = view.bar(p), dp = f.depth[p] || 1
            const v = [f.present[p] / n, f.ts[p] / dp, f.tv[p] / dp, f.cpg[p] / dp, w], q = bins.get(x)
            if (!q) bins.set(x, v)
            else {
                q[0] = Math.max(q[0], v[0])
                if (v[1] + v[2] + v[3] > q[1] + q[2] + q[3]) q.splice(1, 3, v[1], v[2], v[3])
            }
        }
        const gap = view.scale >= 4 ? 1 : 0
        ctx.fillStyle = '#ebeef2'      // lighter than the sequences below
        for (const [x, q] of bins) ctx.fillRect(x, y + H * (1 - q[0]), q[4], H * q[0])
        // Changes are a share of the sequences covering the position, drawn within the grey area
        ;[[TS, 1], [TV, 2], [CPG_COLOR, 3]].forEach(([c, i]) => {
            ctx.fillStyle = c
            for (const [x, q] of bins) {
                let y0 = 0
                for (let j = 1; j <= i; j++) y0 += q[j]
                ctx.fillRect(x, y + H - H * q[0] * y0, q[4] - gap, H * q[0] * q[i])
            }
        })
        ctx.fillStyle = FAINT
        ctx.fillRect(view.left, y + H, view.width, 1)
        ctx.restore()
    }

    #fragmentBins(view, height) {
        const size = 4, L = this.msa.length, H = height - 30, bins = new Map()
        const yOf = end => 10 + H * (1 - end / L)
        for (const r of this.msa.rows) {
            if (r.end <= r.start) continue
            const x = Math.floor((view.x0(r.start) - view.left) / size), y = Math.floor(yOf(r.end) / size), key = `${x},${y}`
            if (!bins.has(key)) bins.set(key, {x: view.left + x * size, y: y * size, rows: []})
            bins.get(key).rows.push(r)
        }
        return {bins, size, yOf, H, L}
    }

    /** Each copy placed by where it starts (across) and ends (up). */
    drawFragments(ctx, view, {height}) {
        const {bins, size, yOf, L} = this.#fragmentBins(view, height)
        ctx.font = `10px ${FONT}`
        ctx.textBaseline = 'middle'
        const step = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000].find(s => L / s <= 6) || 20000
        for (let t = 0; t <= L; t += step) {
            const y = yOf(t)
            ctx.fillStyle = GRID
            ctx.fillRect(view.left, y - 0.5, view.width, 1)
            ctx.fillStyle = INK2
            ctx.textAlign = 'right'
            ctx.fillText(t.toLocaleString('en-US'), view.left - 8, y)
        }
        ctx.textAlign = 'left'
        ctx.fillText('Copy ends at', 10, height / 2 - 6)
        ctx.fillText('(up = 3′)', 10, height / 2 + 6)
        ctx.textAlign = 'right'
        ctx.fillText('Copy starts at →', view.right, height - 7)
        ctx.save()
        view.clip(ctx, height)
        ctx.strokeStyle = FAINT
        ctx.lineWidth = 1
        ctx.beginPath()
        ctx.moveTo(view.x0(0), yOf(0))
        ctx.lineTo(view.x1(L), yOf(L))
        ctx.stroke()
        const max = Math.max(1, ...[...bins.values()].map(b => b.rows.length))
        for (const b of bins.values()) {
            ctx.fillStyle = rgb(ramp(0.25 + 0.75 * Math.log(b.rows.length) / Math.log(Math.max(2, max))))
            ctx.fillRect(b.x, b.y, size, size)
        }
        ctx.restore()
    }

    // ---- Interaction ----------------------------------------------------------------------------

    /** Overview rows can be thinner than a pixel, so details there are shown only on a click. */
    hover(x, y, view, height) {
        if (this.mode !== 'overview') return this.hit(x, y, view, height)
        const b = this.grouped && this.#blockAt(y, height)
        return b && y < b.mapY ? this.hit(x, y, view, height) : undefined
    }
    #blockAt(y, height) { return this.blocks(this.showsSequences ? height : this.groupHeight).find(b => y >= b.y && y < b.end) }
    hit(x, y, view, height) {
        const {msa} = this, p = view.axis.position(view.col(x))
        if (this.mode === 'fragments') {
            const {bins} = this.#fragmentBins(view, height)
            let best, bd = 100
            for (const b of bins.values()) { const d = (b.x + 2 - x) ** 2 + (b.y + 2 - y) ** 2; if (d < bd) { bd = d; best = b } }
            if (!best) return
            const r = best.rows[0]
            return best.rows.length === 1 ? this.#rowInfo(r, -1) : {
                title: `${best.rows.length} copies`,
                fields: [['Near', `${r.start + 1} to ${r.end}`], ...best.rows.slice(0, 6).map(q => ['', q.name]), ...(best.rows.length > 6 ? [['', `and ${best.rows.length - 6} more`]] : [])],
                copy: [['Copy names', () => best.rows.map(q => q.name).join('\n')]]
            }
        }
        const block = this.mode === 'overview' && this.#blockAt(y, height)
        if (this.mode === 'overview' && (!block || (!this.grouped && y < block.mapY))) return
        if (block && y < block.mapY) {
            const g = block.group
            const f = this.#profile(g), fields = [['Sequences', g.rows.length], ['Divergence', pct(f.divergence)]]
            if (x >= view.left && p >= 0) {
                const n = {}
                for (const i of g.rows) { const c = msa.baseAt(msa.rows[i], p); if (c) n[c] = (n[c] || 0) + 1 }
                fields.push([`Position ${p + 1} (${msa.consensus[p]})`, Object.entries(n).sort((q, r) => r[1] - q[1]).map(([c, v]) => `${c} ${pct(v / f.depth[p], 0)}`).join('  ') || 'not covered'])
            }
            return {title: g.label || 'All sequences', fields, copy: [['Copy names', () => g.rows.map(i => msa.rows[i].name).join('\n')]]}
        }
        const {lines} = this.layout()
        const line = lines[block ? block.from + Math.min(block.to - block.from - 1, Math.floor((y - block.mapY) / block.map * (block.to - block.from))) : Math.floor(y / this.rowH)]
        if (!line) return
        const i = line.length === 1 ? line[0] : line.find(q => p >= msa.rows[q].start && p < msa.rows[q].end)
        return i === undefined ? undefined : this.#rowInfo(msa.rows[i], x >= view.left ? p : -1, view.axis.insertion(view.col(x)))
    }

    #rowInfo(r, p, insertion = -1) {
        const {msa} = this, fields = []
        if (insertion >= 0) fields.push([`After ${p + 1}`, r.cells[insertion] === 45 ? 'no insertion' : `inserted ${String.fromCharCode(r.cells[insertion])}`])
        else if (p >= 0) {
            const k = msa.classAt(r, p), c = msa.baseAt(r, p)
            fields.push([`Position ${p + 1}`, k === ABSENT ? 'not covered' : k === DELETION ? `${msa.consensus[p]} deleted` : k === MATCH ? c : `${msa.consensus[p]} to ${c}, ${CHANGE[k]}`])
            const near = r.insertions.filter(q => Math.abs(q.pos - p - 0.5) <= Math.max(1, 3 / this.browser.view.scale))[0]
            if (near) fields.push(['Insertion', `${near.len} bp after ${near.pos}`])
        }
        fields.push(['Covers', `${r.start + 1} to ${r.end}`], ['Divergence', `${pct(r.divergence)} (${r.mismatches} of ${r.aligned}), plus ${r.cpgs} CpG`], ['Indels', `${r.deleted} bp deleted, ${r.inserted} bp inserted`])
        return {
            title: r.name, fields,
            copy: [['Copy sequence', () => `>${r.name}\n${msa.sequenceOf(r)}\n`], ['Copy aligned', () => `>${r.name}\n${String.fromCharCode(...r.cells)}\n`], ['Copy name', () => r.name]]
        }
    }

    menu(x, y, view) {
        const p = view.axis.position(view.col(x))
        if (x < view.left || p < 0 || this.mode === 'fragments' || !this.showsSequences) return []
        return [[`Sort by base at ${p + 1}`, () => { this.sortBy = `base:${p}`; this.version++ }]]
    }
}
