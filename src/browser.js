import {Axis, View} from './axis.js'
import {Msa} from './msa.js'
import {SvgContext} from './svg-context.js'
import {openAlignment, readBytes, sourceName} from './formats/load.js'
import {parseBed, parseFastaRecords} from './formats/text.js'
import {RulerTrack} from './tracks/ruler.js'
import {ConservationTrack} from './tracks/conservation.js'
import {MsaTrack} from './tracks/msa.js'
import {FeatureTrack, ChainTrack, ProteinTrack, CodingTrack, SelfPairTrack} from './tracks/features.js'
import {CSS} from './style.js'
import {FONT, INK, INK2} from './theme.js'

const GUTTER = 156, MIN_HEIGHT = 40, RIGHT = 18, MAX_SCALE = 24
const trackTypes = new Map([['msa', MsaTrack], ['conservation', ConservationTrack], ['annotation', FeatureTrack],
    ['chain', ChainTrack], ['protein', ProteinTrack], ['coding', CodingTrack], ['selfpair', SelfPairTrack]])

/** Add a track type: a subclass of Track. */
export const registerTrack = (type, constructor) => trackTypes.set(type, constructor)

const el = (tag, props = {}, ...children) => {
    const {style, ...rest} = props, e = Object.assign(document.createElement(tag), rest)
    if (style) Object.assign(e.style, style)
    e.append(...children)
    return e
}

export class TEBrowser {

    constructor(container, config = {}) {
        this.config = config
        this.tracks = []
        this.crosshair = !!config.crosshair
        this.minInsertion = config.insertions          // undefined = insertion columns hidden
        if (!document.getElementById('teb-style')) document.head.append(el('style', {id: 'teb-style', textContent: CSS}))
        this.#buildShell(container)
        this.resizer = new ResizeObserver(() => { if (this.consensus) this.#resized() })
        this.resizer.observe(this.root)
    }

    destroy() {
        this.resizer.disconnect()
        this.root.remove()
    }

    // ---- Loading --------------------------------------------------------------------------------

    /** config.alignment: {url|file|text|bytes, format?, family?}, or config.consensus: a sequence */
    async load(config = this.config) {
        this.config = config
        try {
            this.message('')
            if (config.alignment) {
                this.archive = await openAlignment(config.alignment)
                const {families} = this.archive, want = config.alignment.family
                const i = want === undefined ? 0 : families.findIndex(f => f.id === want || f.ac === want || f.ac.split('.')[0] === want)
                if (i < 0) throw new Error(`Family ${want} is not in this file`)
                await this.showFamily(i)
            } else {
                const c = config.consensus || ''
                const [r] = c.trimStart()[0] === '>' ? parseFastaRecords(c) : [{name: config.name || '', seq: c.replace(/\s/g, '')}]
                if (!r?.seq) throw new Error('Nothing to show: give an alignment or a consensus')
                this.archive = undefined
                await this.#start(undefined, r.seq.toUpperCase().replace(/U/g, 'T'), r.name)
            }
        } catch (e) {
            this.message(e.message)
            throw e
        }
        return this
    }

    async showFamily(i) {
        const msa = new Msa(await this.archive.load(i))
        this.familyIndex = i
        await this.#start(msa, msa.consensus, msa.ac || msa.id)
    }

    async #start(msa, consensus, name) {
        Object.assign(this, {msa, consensus, name})
        this.axis = new Axis(consensus.length, msa, msa ? this.minInsertion : undefined)
        this.tracks.forEach(t => t.dom.remove())
        this.tracks = []
        this.#measure()
        this.view = new View(this.axis, 0, this.axis.columns, GUTTER, this.plotWidth)
        this.#add(new RulerTrack({}, this))
        if (msa) {
            this.#add(new ConservationTrack({}, this))
            this.#add(new MsaTrack(this.config.msa || {}, this))
        }
        this.#buildBar()
        for (const t of this.config.tracks || []) await this.addTrack(t)
        this.render()
    }

    /** {type, name, features | url | file | text, ...}; urls and files are read as BED. */
    async addTrack(config) {
        config = {...config}
        let {type = 'annotation'} = config
        if (type === 'annotation' && config.features?.some(f => f.oSequence)) type = 'protein'
        const Type = trackTypes.get(type.toLowerCase())
        if (!Type) throw new Error(`Unknown track type "${type}"`)
        if (!config.features && (config.url || config.file || config.text)) {
            config.name ||= sourceName(config)
            const all = parseBed(new TextDecoder().decode(await readBytes(config)))
            // Names in a BED may be this family's, or anything if the file covers only one sequence
            const own = all.filter(f => [this.name, this.msa?.id, this.msa?.ac?.split('.')[0]].includes(f.chr))
            config.features = own.length || new Set(all.map(f => f.chr)).size > 1 ? own : all
            if (!config.features.length) throw new Error(`${config.name}: no features for ${this.name}`)
        }
        const track = new Type(config, this)
        this.#add(track)
        this.render()
        return track
    }

    removeTrack(track) {
        track.dom.remove()
        this.tracks = this.tracks.filter(t => t !== track)
        this.#trackButton()
    }

    /** Hide a track, here and in saved images, or show it again. */
    setHidden(track, hidden = true) {
        track.hidden = hidden
        this.#unpin()
        this.#leave()
        this.#trackButton()
        this.render()
    }

    /** Move a track in front of another, or to the end. Nothing goes above the ruler. */
    moveTrack(track, before) {
        if (track instanceof RulerTrack || track === before) return
        const rest = this.tracks.filter(t => t !== track)
        let i = before ? rest.indexOf(before) : rest.length
        while (rest[i] instanceof RulerTrack) i++
        const next = rest[i]?.dom ?? null, top = track.body.scrollTop       // lost when an element moves in the page
        rest.splice(i, 0, track)
        this.tracks = rest
        this.#unpin()
        this.list.insertBefore(track.dom, next)
        track.body.scrollTop = top
        this.render()
    }
    /** Tracks on screen that can be reordered, from the top. */
    #movable() { return this.tracks.filter(t => !t.hidden && !(t instanceof RulerTrack)) }

    /** Open files chosen or dropped by the user: an alignment replaces the family, BED adds a track. */
    async openFiles(files) {
        for (const file of files) try {
            if (/\.bed(\.gz)?$/i.test(file.name)) await this.addTrack({file})
            else await this.load({...this.config, alignment: {file}, tracks: []})
        } catch (e) { this.message(`${file.name}: ${e.message}`) }
    }

    // ---- View -----------------------------------------------------------------------------------

    #measure() {
        this.width = Math.max(420, this.root.clientWidth)
        this.plotWidth = this.width - GUTTER - RIGHT
    }
    #resized() {
        const w = this.width
        this.#measure()
        if (w === this.width) return
        this.view.width = this.plotWidth
        this.setColumns(this.view.start, this.view.end)
    }

    /** Show a range of consensus positions, 1-based inclusive. */
    setRange(from, to) { this.setColumns(this.axis.x0(from - 1), this.axis.x1(to)) }
    get range() { const [a, b] = this.view.range(); return [a + 1, b] }

    setColumns(start, end) {
        const n = this.axis.columns, span = Math.min(n, Math.max(this.plotWidth / MAX_SCALE, end - start))
        start = Math.max(0, Math.min(n - span, start + (end - start - span) / 2))
        if (this.msg.textContent) this.message('')
        Object.assign(this.view, {start, end: start + span})
        this.render()
    }
    zoom(factor, at = (this.view.start + this.view.end) / 2) {
        const {start, end} = this.view, n = this.axis.columns
        const span = Math.min(n, Math.max(this.plotWidth / MAX_SCALE, (end - start) / factor)), s = at - (at - start) * span / (end - start)
        const from = Math.max(0, Math.min(n - span, s))
        this.setColumns(from, from + span)
    }
    zoomToScale(scale) { this.zoom(scale / this.view.scale) }
    pan(columns) {
        const {start, end} = this.view, d = Math.max(-start, Math.min(this.axis.columns - end, columns))
        this.setColumns(start + d, end + d)
    }

    /** Show columns inserted relative to the consensus when at least this share of sequences has them. */
    setInsertions(min) {
        const [a, b] = this.range
        this.minInsertion = min
        this.axis = new Axis(this.consensus.length, this.msa, min)
        this.view.axis = this.axis
        this.setRange(a, b)
    }

    render() {
        if (this.pending) return
        this.pending = requestAnimationFrame(() => {
            this.pending = undefined
            this.#draw()
        })
    }

    #draw() {
        if (!this.view) return
        const ratio = window.devicePixelRatio || 1
        for (const t of this.tracks) {
            t.dom.style.display = t.hidden ? 'none' : ''
            if (t.hidden) continue
            this.#header(t)
            const full = t.contentHeight(this.view), h = Math.max(1, Math.round(t.shownHeight(full)))
            t.body.style.height = `${h}px`
            t.spacer.style.height = `${Math.max(0, full - h)}px`
            t.body.style.overflowY = full > h + 1 ? 'auto' : 'hidden'
            t.grip.style.display = t.name && (t.scaled || full > 2 * MIN_HEIGHT) ? '' : 'none'
            t.grip.title = t.scaled ? 'Drag to change the height' : 'Drag up to show less, or double-click to switch between everything and a short view'
            const c = t.canvas
            if (c.width !== Math.round(this.width * ratio) || c.height !== Math.round(h * ratio)) {
                c.width = Math.round(this.width * ratio)
                c.height = Math.round(h * ratio)
                c.style.width = `${this.width}px`
                c.style.height = `${h}px`
            }
            const ctx = c.getContext('2d')
            ctx.setTransform(ratio, 0, 0, ratio, 0, 0)
            ctx.fillStyle = '#fff'
            ctx.fillRect(0, 0, this.width, h)
            t.draw(ctx, this.view, {top: Math.min(t.body.scrollTop, Math.max(0, full - h)), height: h})
        }
        const [a, b] = this.range
        if (document.activeElement !== this.locus) this.locus.value = `${a}-${b}`
    }

    // ---- Export ---------------------------------------------------------------------------------

    /** Draw the tracks that are not hidden into one context. `full` includes rows that are scrolled out of view. */
    #compose(make, full) {
        const parts = this.tracks.filter(t => !t.hidden).map(t => {
            const content = t.contentHeight(this.view), height = full ? content : t.shownHeight(content)
            return {t, height, top: full ? 0 : Math.min(t.body.scrollTop, content - height), head: t.name ? 22 : 6}
        })
        const total = Math.ceil(parts.reduce((s, p) => s + p.height + p.head, 34) + 10), ctx = make(this.width, total)
        ctx.fillStyle = '#fff'
        ctx.fillRect(0, 0, this.width, total)
        ctx.textBaseline = 'middle'
        ctx.textAlign = 'left'
        ctx.fillStyle = INK
        ctx.font = `bold 14px ${FONT}`
        const [a, b] = this.range
        ctx.fillText(this.#title(), 10, 17)
        const w = ctx.measureText(this.#title()).width
        ctx.font = `12px ${FONT}`
        ctx.fillStyle = INK2
        ctx.fillText(`Consensus ${a.toLocaleString('en-US')} to ${b.toLocaleString('en-US')} of ${this.consensus.length.toLocaleString('en-US')} bp`, 22 + w, 17)
        let y = 34
        for (const {t, height, top, head} of parts) {
            if (t.name) {
                ctx.textBaseline = 'middle'
                ctx.textAlign = 'left'
                ctx.fillStyle = INK
                ctx.font = `bold 11px ${FONT}`
                ctx.fillText(t.name, 10, y + 11)
                let x = 22 + ctx.measureText(t.name).width
                ctx.font = `11px ${FONT}`
                for (const {label, color, shape} of [{label: t.summary()}, ...t.legend()]) {
                    if (!label) continue
                    if (color) {
                        ctx.fillStyle = color
                        ctx.fillRect(x, y + (shape === 'line' ? 10 : 6), 10, shape === 'line' ? 2 : 10)
                        x += 14
                    }
                    ctx.fillStyle = INK2
                    ctx.fillText(label, x, y + 11)
                    x += ctx.measureText(label).width + 12
                }
            }
            y += head
            ctx.save()
            ctx.translate(0, y)
            ctx.beginPath()
            ctx.rect(0, 0, this.width, height)
            ctx.clip()
            t.draw(ctx, this.view, {top, height})
            ctx.restore()
            y += height
        }
        return ctx
    }

    toSVG({full = false} = {}) { return this.#compose((w, h) => new SvgContext(w, h), full).toString() }

    async toPNG({full = false, scale = 2} = {}) {
        let canvas
        this.#compose((w, h) => {
            // Browsers limit canvas size; reduce the resolution before giving up
            const s = Math.min(scale, 32000 / h, 32000 / w)
            if (s < 1) throw new Error('This image is too tall for PNG. Use SVG, or a smaller row height.')
            canvas = el('canvas', {width: Math.round(w * s), height: Math.round(h * s)})
            const ctx = canvas.getContext('2d')
            ctx.scale(s, s)
            return ctx
        }, full)
        const blob = await new Promise(r => canvas.toBlob(r, 'image/png'))
        if (!blob) throw new Error('The browser could not create this PNG. Use SVG instead.')
        return blob
    }

    async #save(kind) {
        try {
            const full = this.fullBox.checked
            const blob = kind === 'png' ? await this.toPNG({full}) : new Blob([this.toSVG({full})], {type: 'image/svg+xml'})
            const a = el('a', {href: URL.createObjectURL(blob), download: `${(this.name || 'te-browser').replace(/[^\w.-]+/g, '_')}.${kind}`})
            a.click()
            setTimeout(() => URL.revokeObjectURL(a.href), 10000)
        } catch (e) { this.message(e.message) }
    }

    // ---- Page elements --------------------------------------------------------------------------

    message(text) {
        this.msg.textContent = text
        this.msg.style.display = text ? 'block' : 'none'
    }
    #title() { return [this.msa?.id && this.msa.id !== this.name ? this.msa.id : '', this.name].filter(Boolean).join(' · ') || 'Consensus' }

    #buildShell(container) {
        this.bar = el('div', {className: 'teb-bar'})
        this.msg = el('div', {className: 'teb-msg'})
        this.msg.setAttribute('role', 'alert')
        this.list = el('div', {className: 'teb-tracks'})
        this.root = el('div', {className: 'teb', tabIndex: 0}, this.bar, this.msg, this.list)
        this.root.setAttribute('aria-label', 'Transposable element family browser')
        this.vLine = el('div', {className: 'teb-v'})
        this.hLine = el('div', {className: 'teb-h'})
        this.posLabel = el('div', {className: 'teb-pos'})
        this.selection = el('div', {className: 'teb-sel'})
        this.tip = el('div', {className: 'teb-tip'})
        this.dropLine = el('div', {className: 'teb-dropline'})
        this.list.append(this.vLine, this.hLine, this.posLabel, this.selection, this.tip, this.dropLine)
        container.append(this.root)
        this.root.addEventListener('keydown', e => this.#key(e))
        this.root.addEventListener('pointerdown', e => {
            for (const p of this.root.querySelectorAll('.teb-pop.open')) if (!p.contains(e.target)) p.classList.remove('open')
        })
        this.list.addEventListener('pointerleave', () => this.#leave())
        if (this.config.openFiles !== false) this.root.addEventListener('dragover', e => { e.preventDefault(); this.root.classList.add('teb-drop') })
        this.root.addEventListener('dragleave', () => this.root.classList.remove('teb-drop'))
        if (this.config.openFiles !== false) this.root.addEventListener('drop', e => {
            e.preventDefault()
            this.root.classList.remove('teb-drop')
            this.openFiles(e.dataTransfer.files)
        })
        this.locus = el('input', {className: 'teb-locus', title: 'Consensus range, for example 100-250'})
        this.locus.setAttribute('aria-label', 'Consensus range')
        this.locus.addEventListener('change', () => {
            const m = /^\s*([\d,]+)\s*(?:(?:-|\.\.|:|\s)\s*([\d,]+))?\s*$/.exec(this.locus.value)
            if (!m) return this.message('Type a consensus range such as 100-250')
            const [a, b] = [m[1], m[2] || m[1]].map(s => Number(s.replace(/,/g, ''))), [lo, hi] = a < b ? [a, b] : [b, a]
            if (lo < 1 || lo > this.consensus.length) return this.message(`Positions run from 1 to ${this.consensus.length}`)
            this.message('')
            this.locus.blur()
            m[2] ? this.setRange(lo, Math.min(hi, this.consensus.length)) : this.setRange(Math.max(1, lo - 40), Math.min(lo + 40, this.consensus.length))
        })
        this.fullBox = el('input', {type: 'checkbox'})
        this.fileInput = el('input', {type: 'file', multiple: true, style: {display: 'none'}})
        this.fileInput.addEventListener('change', () => { this.openFiles([...this.fileInput.files]); this.fileInput.value = '' })
    }

    #buildBar() {
        const button = (text, title, onclick) => el('button', {type: 'button', textContent: text, title, onclick})
        const cross = button('Crosshair', 'Show lines through the pointer', () => {
            this.crosshair = !this.crosshair
            cross.setAttribute('aria-pressed', this.crosshair)
            this.#leave()
        })
        cross.setAttribute('aria-pressed', this.crosshair)
        const popup = (text, title, panel, opening) => {
            const menu = el('span', {className: 'teb-pop'}), b = button(text, title, () => {
                const open = menu.classList.toggle('open')
                b.setAttribute('aria-expanded', open)
                if (!open) return
                opening?.()
                // Right-aligned to the button, unless that would run off the left edge
                panel.style.right = '0px'
                const over = this.root.getBoundingClientRect().left + 4 - panel.getBoundingClientRect().left
                if (over > 0) panel.style.right = `${-over}px`
            })
            menu.append(b, panel)
            return menu
        }
        const save = kind => { menu.classList.remove('open'); this.#save(kind) }
        const fullLabel = el('label', {}, this.fullBox, ' Include rows scrolled out of view')
        const menu = popup('Save image', 'Save as PNG or SVG', el('div', {},
            fullLabel,
            button('PNG', '', () => save('png')), button('SVG', '', () => save('svg'))), () => {
            const cut = this.tracks.some(t => { const full = t.contentHeight(this.view); return !t.hidden && t.shownHeight(full) < full })
            fullLabel.style.display = cut ? '' : 'none'
            if (!cut) this.fullBox.checked = false
        })
        const list = el('div', {})
        const tracks = popup('Tracks', 'Choose which tracks to show, here and in saved images', list, () => list.replaceChildren(
            ...this.tracks.filter(t => !(t instanceof RulerTrack)).map(t => el('label', {},
                el('input', {type: 'checkbox', checked: !t.hidden, onchange: e => this.setHidden(t, !e.target.checked)}), ` ${t.name || 'Unnamed track'}`))))
        this.tracksButton = tracks.firstChild
        this.#trackButton()
        const items = [el('span', {className: 'teb-title', textContent: this.#title()}),
            el('span', {className: 'teb-sub', textContent: `${this.consensus.length.toLocaleString('en-US')} bp`, title: this.msa?.description || ''})]
        if (this.archive?.families.length > 1) {
            const s = el('select', {title: 'Family'}, ...this.archive.families.map((f, i) => el('option', {value: i, textContent: [f.id, f.ac].filter(Boolean).join(' · ') || `Family ${i + 1}`})))
            s.value = this.familyIndex
            s.onchange = () => this.showFamily(Number(s.value)).catch(e => this.message(e.message))
            items.push(s)
        }
        items.push(el('span', {className: 'teb-space'}), this.locus, button('−', 'Zoom out', () => this.zoom(0.5)), button('+', 'Zoom in', () => this.zoom(2)),
            button('Fit', 'Show the whole consensus', () => this.setColumns(0, this.axis.columns)))
        if (this.msa) {
            const s = el('select', {title: 'Show columns inserted relative to the consensus'}, ...[['', 'Insertions as ticks'], ['0.05', 'Insertion columns in 5% or more'], ['0.01', 'Insertion columns in 1% or more'], ['0', 'All insertion columns']]
                .map(([value, textContent]) => el('option', {value, textContent})))
            s.value = this.minInsertion ?? ''
            s.onchange = () => this.setInsertions(s.value === '' ? undefined : Number(s.value))
            items.push(s)
        }
        const open = this.config.openFiles === false ? [] : [button('Open…', 'Open an alignment (Stockholm, aligned FASTA, CoMSA) or a BED file', () => this.fileInput.click())]
        items.push(cross, ...open, tracks, menu, this.fileInput)
        this.bar.replaceChildren(...items)
    }

    #add(t) {
        t.head = el('div', {className: 'teb-head'})
        t.canvas = el('canvas')
        t.spacer = el('div')
        t.body = el('div', {className: 'teb-body'}, t.canvas, t.spacer)
        t.grip = el('div', {className: 'teb-grip'})
        t.handle = el('button', {type: 'button', className: 'teb-handle', title: 'Drag to reorder (or press the up and down arrow keys)'})
        t.handle.setAttribute('aria-label', `Move ${t.name}`)
        t.handle.dataset.key = 'handle'
        t.handle.addEventListener('pointerdown', e => this.#reorder(e, t))
        t.handle.addEventListener('keydown', e => {
            if (e.key !== 'ArrowUp' && e.key !== 'ArrowDown') return
            e.preventDefault()
            e.stopPropagation()
            const tracks = this.#movable(), i = tracks.indexOf(t)
            if (e.key === 'ArrowUp' ? i === 0 : i === tracks.length - 1) return
            this.moveTrack(t, tracks[e.key === 'ArrowUp' ? i - 1 : i + 2])
            t.handle.focus()
        })
        t.dom = el('section', {}, t.head, t.body, t.grip)
        t.head.style.display = t.name ? '' : 'none'
        this.tracks.push(t)
        this.list.append(t.dom)
        t.body.addEventListener('scroll', () => { this.#unpin(); this.render() })
        t.body.addEventListener('wheel', e => this.#wheel(e), {passive: false})
        t.canvas.addEventListener('pointerdown', e => this.#down(e, t))
        t.canvas.addEventListener('pointermove', e => this.#move(e, t))
        t.canvas.addEventListener('pointerleave', () => this.#leave())
        t.canvas.addEventListener('dblclick', e => {
            if (!(t instanceof RulerTrack)) this.#unpin()
            this.zoom(e.shiftKey ? 0.5 : 2, this.view.col(e.offsetX))
        })
        t.canvas.addEventListener('contextmenu', e => this.#menu(e, t))
        t.grip.addEventListener('pointerdown', e => {
            const y = e.clientY, h = t.body.clientHeight
            t.grip.setPointerCapture(e.pointerId)
            t.grip.onpointermove = m => {
                if (!m.buttons) { t.grip.onpointermove = null; return }
                const to = Math.max(MIN_HEIGHT, h + m.clientY - y)
                if (t.scaled) t.plotHeight = to
                // Dragged to the full height, the track goes back to fitting its content
                else t.maxHeight = to >= t.contentHeight(this.view) ? Infinity : to
                this.render()
            }
            t.grip.onpointerup = () => { t.grip.onpointermove = null }
        })
        t.grip.addEventListener('dblclick', () => this.#toggleHeight(t))
    }

    /** 'fit', 'window', or undefined for a track that has no use for a window. */
    #heightState(t) {
        const full = t.contentHeight(this.view)
        if (t.scaled || !t.name) return
        if (t.shownHeight(full) < full && t.maxHeight !== Infinity) return 'window'
        return full > t.plotHeight ? 'fit' : undefined
    }
    #toggleHeight(t) {
        const state = this.#heightState(t)
        if (!state) return
        t.maxHeight = state === 'fit' ? t.plotHeight : Infinity
        this.#unpin()
        this.#draw()
        // Shrinking a tall track can leave the page scrolled past it
        if (state === 'fit') t.dom.scrollIntoView({block: 'nearest'})
    }

    #trackButton() {
        if (!this.tracksButton) return
        const n = this.tracks.filter(t => t.hidden).length
        this.tracksButton.textContent = n ? `Tracks (${n} hidden)` : 'Tracks'
    }

    /** Drag a track by its handle: a line shows where it will go. */
    #reorder(e, t) {
        if (e.button) return
        e.preventDefault()
        t.handle.focus({preventScroll: true})
        this.#unpin()
        this.#leave()
        const tracks = this.#movable(), from = tracks.indexOf(t), scroller = scrollParent(this.root)
        let y = e.clientY, moved = false, to = from, frame
        t.handle.setPointerCapture(e.pointerId)
        const place = () => {
            // Compare with the middle of each track; `to` is the track it goes in front of
            const boxes = tracks.map(t => t.dom.getBoundingClientRect())
            to = boxes.findIndex(b => y < (b.top + b.bottom) / 2)
            if (to < 0) to = tracks.length
            const edge = to < tracks.length ? boxes[to].top : boxes.at(-1).bottom, same = to === from || to === from + 1
            Object.assign(this.dropLine.style, {display: same ? 'none' : 'block', top: `${edge - this.list.getBoundingClientRect().top - 1}px`})
        }
        const step = () => {        // scroll while the pointer is near the top or bottom edge
            const box = scroller === document.scrollingElement ? {top: 0, bottom: window.innerHeight} : scroller.getBoundingClientRect()
            const d = y < box.top + 40 ? y - box.top - 40 : y > box.bottom - 40 ? y - box.bottom + 40 : 0
            if (d) { scroller.scrollTop += Math.max(-20, Math.min(20, d / 2)); place() }
            frame = requestAnimationFrame(step)
        }
        const move = m => {
            if (m.pointerId !== e.pointerId) return
            if (!m.buttons) return end(true)        // released where this page could not see it
            y = m.clientY
            if (!moved && Math.abs(y - e.clientY) < 4) return
            if (!moved) {
                moved = true
                t.dom.classList.add('teb-moving')
                step()
            }
            place()
        }
        // On the window: the handle stops getting events if its header is redrawn during the drag
        const events = {pointermove: move, pointerup: u => { if (u.pointerId === e.pointerId) end(true) }, pointercancel: () => end(false), keydown: k => { if (k.key === 'Escape') end(false) }}
        const end = drop => {
            for (const [name, f] of Object.entries(events)) window.removeEventListener(name, f, true)
            cancelAnimationFrame(frame)
            this.dropLine.style.display = 'none'
            t.dom.classList.remove('teb-moving')
            if (drop && moved && to !== from && to !== from + 1) {
                this.moveTrack(t, tracks[to])
                t.handle.focus({preventScroll: true})
            }
        }
        for (const [name, f] of Object.entries(events)) window.addEventListener(name, f, true)
    }

    /** Header controls are rebuilt only when what they show has changed. */
    #header(t) {
        const controls = t.controls(), legend = t.legend(), state = this.#heightState(t), key = JSON.stringify([state, t.name, t.summary(), controls, legend, t.optionsOpen])
        if (key === t.headKey) return
        t.headKey = key
        const focus = t.head.contains(document.activeElement) ? document.activeElement.dataset.key : undefined
        const apply = (c, v) => { this.#unpin(); c.set(v); this.render() }
        const node = c => {
            if (c.type === 'segment') {
                return el('span', {className: 'teb-seg'}, ...c.options.map(([v, text]) => {
                    const b = el('button', {type: 'button', textContent: text, onclick: () => apply(c, v)})
                    b.setAttribute('aria-pressed', v === c.value)
                    b.dataset.key = c.label + v
                    return b
                }))
            }
            let input
            if (c.type === 'select') {
                input = el('select', {}, ...c.options.map(([value, textContent]) => el('option', {value, textContent})))
                input.value = c.value
                input.onchange = () => apply(c, input.value)
            } else if (c.type === 'toggle') input = el('input', {type: 'checkbox', checked: c.value, onchange: () => apply(c, input.checked)})
            else input = el('input', {type: 'range', min: c.min, max: c.max, value: c.value, oninput: () => apply(c, Number(input.value))})
            input.dataset.key = c.label
            return el('label', {title: c.title || ''}, ...(c.type === 'toggle' ? [input, c.label] : [c.label, input]))
        }
        const main = controls.filter(c => c.primary), more = controls.filter(c => !c.primary), extra = []
        if (more.length) {
            const text = c => c.options?.find(([v]) => v === c.value)?.[1] ?? (typeof c.value === 'boolean' ? (c.value ? 'on' : 'off') : c.value)
            const b = el('button', {type: 'button', className: 'teb-more', textContent: 'Options', onclick: () => { t.optionsOpen = !t.optionsOpen; this.render() },
                title: more.map(c => `${c.label}: ${text(c)}`).join('\n')})
            b.setAttribute('aria-expanded', !!t.optionsOpen)
            b.dataset.key = 'options'
            extra.push(b)
        }
        const size = []
        if (state) {
            const text = state === 'fit' ? 'Shrink to a scrolling window' : 'Expand to show everything'
            const b = el('button', {type: 'button', className: 'teb-size', title: text, onclick: () => this.#toggleHeight(t)})
            // Two arrows, pointing together to shrink and apart to expand
            b.innerHTML = `<svg width="12" height="14" viewBox="0 0 12 14" fill="none" stroke="currentColor" stroke-width="1.5" aria-hidden="true"><path d="${state === 'fit' ? 'M6 0V5M3 2.5L6 5.5L9 2.5M6 14V9M3 11.5L6 8.5L9 11.5' : 'M6 6V1M3 3.5L6 .8L9 3.5M6 8V13M3 10.5L6 13.2L9 10.5'}"/></svg>`
            b.setAttribute('aria-label', `${text}: ${t.name}`)
            b.dataset.key = 'size'
            size.push(b)
        }
        const hide = el('button', {type: 'button', className: 'teb-hide', textContent: '×', title: 'Hide this track (use Tracks, at the top, to show it again)', onclick: () => this.setHidden(t)})
        hide.setAttribute('aria-label', `Hide ${t.name}`)
        t.head.replaceChildren(t.handle, el('b', {textContent: t.name}), el('span', {className: 'teb-sub', textContent: t.summary()}), ...main.map(node), ...extra, el('span', {className: 'teb-space'}),
            el('span', {className: 'teb-legend'}, ...legend.map(l => el('span', {}, ...(l.color ? [el('i', {className: l.shape || '', style: {background: l.color}})] : []), l.label))), ...size, hide,
            ...(more.length && t.optionsOpen ? [el('div', {className: 'teb-options'}, ...more.map(node))] : []))
        if (focus) t.head.querySelector(`[data-key="${quoted(focus)}"]`)?.focus()
    }

    // ---- Pointer and keyboard -------------------------------------------------------------------

    #key(e) {
        if (/INPUT|SELECT/.test(e.target.tagName) || e.ctrlKey || e.metaKey || e.altKey) {
            if (e.key === 'Escape') e.target.blur()
            return
        }
        const w = this.view ? (this.view.end - this.view.start) / 5 : 0
        const act = {ArrowLeft: () => this.pan(-w), ArrowRight: () => this.pan(w), '+': () => this.zoom(1.5), '=': () => this.zoom(1.5), '-': () => this.zoom(1 / 1.5),
            0: () => this.setColumns(0, this.axis.columns), Escape: () => this.#unpin()}[e.key]
        if (!act || !this.view) return
        e.preventDefault()
        act()
    }

    #wheel(e) {
        if (e.ctrlKey || e.metaKey) {
            e.preventDefault()
            this.zoom(Math.exp(-e.deltaY * 0.004), this.view.col(e.offsetX))
        } else if (e.shiftKey || Math.abs(e.deltaX) > Math.abs(e.deltaY)) {
            e.preventDefault()
            this.pan((e.deltaX || e.deltaY) / this.view.scale)
        }
    }

    #down(e, t) {
        if (e.button) return
        this.root.focus({preventScroll: true})
        const x = e.offsetX, {start, end, scale} = this.view, select = t instanceof RulerTrack
        let moved = false
        t.canvas.setPointerCapture(e.pointerId)
        const move = m => {
            const d = m.clientX - e.clientX
            if (!moved && Math.abs(d) < 4) return
            if (!moved) this.#unpin()
            moved = true
            if (select) {
                const [a, b] = [x, x + d].sort((p, q) => p - q).map(v => Math.max(this.view.left, Math.min(this.view.right, v)))
                Object.assign(this.selection.style, {display: 'block', left: `${a}px`, width: `${b - a}px`})
                this.selected = [this.view.col(a), this.view.col(b)]
            } else {
                const n = this.axis.columns, s = Math.max(0, Math.min(n - (end - start), start - d / scale))
                this.setColumns(s, s + end - start)
            }
        }
        const up = u => {
            t.canvas.removeEventListener('pointermove', move)
            t.canvas.removeEventListener('pointerup', up)
            t.canvas.removeEventListener('pointercancel', up)
            this.selection.style.display = 'none'
            if (select && moved && this.selected && u.type === 'pointerup') this.setColumns(...this.selected)
            this.selected = undefined
            if (!moved && u.type === 'pointerup') this.#pin(u, t)
        }
        t.canvas.addEventListener('pointermove', move)
        t.canvas.addEventListener('pointerup', up)
        t.canvas.addEventListener('pointercancel', up)
    }

    #hit(e, t, kind = 'hit') { return t[kind](e.offsetX, e.offsetY + t.body.scrollTop, this.view, t.canvas.clientHeight) }

    #move(e, t) {
        const box = this.list.getBoundingClientRect(), x = e.clientX - box.left, y = e.clientY - box.top
        const inside = e.offsetX >= this.view.left && e.offsetX <= this.view.right, p = this.axis.position(this.view.col(e.offsetX))
        const show = this.crosshair && inside && p >= 0
        this.vLine.style.display = this.hLine.style.display = this.posLabel.style.display = show ? 'block' : 'none'
        if (show) {
            this.vLine.style.left = `${x}px`
            Object.assign(this.hLine.style, {top: `${y}px`, left: `${this.view.left}px`, width: `${this.view.width}px`})
            const ins = this.axis.insertion(this.view.col(e.offsetX))
            this.posLabel.textContent = ins >= 0 ? `after ${(p + 1).toLocaleString('en-US')}` : `${(p + 1).toLocaleString('en-US')} ${this.consensus[p]}`
            const w = this.posLabel.offsetWidth
            this.posLabel.style.left = `${x + 6 + w > this.view.right ? x - w - 6 : x + 6}px`
            this.posLabel.style.top = `${Math.max(0, y - 21)}px`
        }
        if (this.pinned) return
        const info = e.buttons ? undefined : this.#hit(e, t, 'hover')
        info ? this.#tip(info, x, y) : this.tip.style.display = 'none'
    }

    #leave() {
        this.vLine.style.display = this.hLine.style.display = this.posLabel.style.display = 'none'
        if (!this.pinned) this.tip.style.display = 'none'
    }

    #tip(info, x, y, buttons = []) {
        this.tip.replaceChildren(el('h4', {textContent: info.title}), el('table', {}, el('tbody', {}, ...(info.fields || []).map(([k, v]) =>
            el('tr', {}, el('td', {textContent: k}), el('td', {textContent: v}))))), ...(buttons.length ? [el('div', {}, ...buttons)] : []))
        this.tip.style.display = 'block'
        const w = this.tip.offsetWidth, h = this.tip.offsetHeight
        this.tip.style.left = `${Math.max(4, x + 14 + w > this.width ? x - w - 14 : x + 14)}px`
        this.tip.style.top = `${Math.max(0, y + 14 + h > this.list.clientHeight ? y - h - 14 : y + 14)}px`
    }

    #pin(e, t) {
        this.#unpin()
        const info = this.#hit(e, t)
        if (!info || t instanceof RulerTrack) return
        const box = this.list.getBoundingClientRect()
        const buttons = (info.copy || []).map(([label, get]) => {
            const b = el('button', {type: 'button', textContent: label})
            b.onclick = async () => {
                try { await copyText(get()); b.textContent = 'Copied' } catch { b.textContent = 'Copy failed' }
            }
            return b
        })
        buttons.push(el('button', {type: 'button', textContent: 'Close', onclick: () => this.#unpin()}))
        this.#tip(info, e.clientX - box.left, e.clientY - box.top, buttons)
        this.pinned = true
        this.tip.classList.add('pinned')
    }
    #unpin() {
        this.pinned = false
        this.tip.classList.remove('pinned')
        this.tip.style.display = 'none'
    }

    #menu(e, t) {
        const items = t.menu?.(e.offsetX, e.offsetY + t.body.scrollTop, this.view)
        if (!items?.length) return
        e.preventDefault()
        this.#unpin()
        const box = this.list.getBoundingClientRect()
        this.#tip({title: t.name}, e.clientX - box.left, e.clientY - box.top, items.map(([label, run]) =>
            el('button', {type: 'button', textContent: label, onclick: () => { this.#unpin(); run(); this.render() }})))
        this.pinned = true
        this.tip.classList.add('pinned')
    }
}

/** The element that scrolls when the page around `e` does. */
function scrollParent(e) {
    for (let p = e.parentElement; p && p !== document.body; p = p.parentElement) {
        if (/auto|scroll/.test(getComputedStyle(p).overflowY) && p.scrollHeight > p.clientHeight) return p
    }
    return document.scrollingElement
}

const quoted = s => s.replace(/["\\]/g, '\\$&')

async function copyText(text) {
    if (navigator.clipboard && window.isSecureContext) return navigator.clipboard.writeText(text)
    // Plain http pages have no clipboard API
    const t = el('textarea', {value: text, style: {position: 'fixed', opacity: 0}})
    document.body.append(t)
    t.select()
    const ok = document.execCommand('copy')
    t.remove()
    if (!ok) throw new Error('copy failed')
}
