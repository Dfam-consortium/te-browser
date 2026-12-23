// The subset of CanvasRenderingContext2D that the tracks use, recorded as SVG.
// Runs of same-coloured rectangles become one <path>, which keeps large alignments compact.

const f = v => String(Math.round(v * 100) / 100)
const esc = s => String(s).replace(/[&<>"]/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;'})[c])
const DEFAULTS = {fillStyle: '#000', strokeStyle: '#000', lineWidth: 1, font: '10px sans-serif', textAlign: 'left',
    textBaseline: 'alphabetic', globalAlpha: 1, dash: '', clipId: '', tx: 0, ty: 0}
let measurer

export class SvgContext {

    constructor(width, height) {
        Object.assign(this, DEFAULTS, {width, height, out: [], defs: [], stack: [], d: '', rects: '', rectKey: '', imageSmoothingEnabled: true})
    }

    save() { this.stack.push(Object.fromEntries(Object.keys(DEFAULTS).map(k => [k, this[k]]))) }
    restore() { Object.assign(this, this.stack.pop()) }
    translate(x, y) { this.tx += x; this.ty += y }
    setLineDash(a) { this.dash = a.join(' ') }

    #attrs() {
        return (this.globalAlpha < 1 ? ` opacity="${f(this.globalAlpha)}"` : '') + (this.clipId ? ` clip-path="url(#${this.clipId})"` : '')
    }
    #flush() {
        if (this.rects) this.out.push(`<path${this.rectKey} d="${this.rects}"/>`)
        this.rects = ''
    }
    #push(s) { this.#flush(); this.out.push(s) }

    fillRect(x, y, w, h) {
        if (!(w > 0 && h > 0)) return
        const key = ` fill="${this.fillStyle}"${this.#attrs()}`
        if (key !== this.rectKey) { this.#flush(); this.rectKey = key }
        this.rects += `M${f(x + this.tx)} ${f(y + this.ty)}h${f(w)}v${f(h)}h${f(-w)}z`
    }
    strokeRect(x, y, w, h) { this.beginPath(); this.rect(x, y, w, h); this.stroke() }
    beginPath() { this.d = '' }
    moveTo(x, y) { this.d += `M${f(x + this.tx)} ${f(y + this.ty)}` }
    lineTo(x, y) { this.d += `L${f(x + this.tx)} ${f(y + this.ty)}` }
    quadraticCurveTo(a, b, x, y) { this.d += `Q${f(a + this.tx)} ${f(b + this.ty)} ${f(x + this.tx)} ${f(y + this.ty)}` }
    rect(x, y, w, h) { this.d += `M${f(x + this.tx)} ${f(y + this.ty)}h${f(w)}v${f(h)}h${f(-w)}z` }
    closePath() { this.d += 'z' }
    fill() { if (this.d) this.#push(`<path fill="${this.fillStyle}"${this.#attrs()} d="${this.d}"/>`) }
    stroke() {
        if (this.d) this.#push(`<path fill="none" stroke="${this.strokeStyle}" stroke-width="${f(this.lineWidth)}"` +
            `${this.dash ? ` stroke-dasharray="${this.dash}"` : ''}${this.#attrs()} d="${this.d}"/>`)
    }
    clip() {
        const id = `c${this.defs.length}`
        this.defs.push(`<clipPath id="${id}"${this.clipId ? ` clip-path="url(#${this.clipId})"` : ''}><path d="${this.d}"/></clipPath>`)
        this.clipId = id
    }
    measureText(s) {
        measurer ??= typeof document === 'undefined' ? {measureText: t => ({width: t.length * 6})} : document.createElement('canvas').getContext('2d')
        measurer.font = this.font
        return measurer.measureText(s)
    }
    fillText(s, x, y) {
        const [, weight, size, family] = /^(?:(bold|\d{3}) )?([\d.]+)px (.*)$/.exec(this.font) || [, '', '10', 'sans-serif']
        const dy = {middle: 0.35, top: 0.8, bottom: -0.2}[this.textBaseline] || 0
        const anchor = {center: 'middle', right: 'end', end: 'end'}[this.textAlign]
        this.#push(`<text x="${f(x + this.tx)}" y="${f(y + this.ty + dy * size)}" font-family="${esc(family)}" font-size="${size}"` +
            `${weight ? ` font-weight="${weight}"` : ''}${anchor ? ` text-anchor="${anchor}"` : ''} fill="${this.fillStyle}"${this.#attrs()}>${esc(s)}</text>`)
    }
    drawImage(canvas, x, y, w, h) {
        this.#push(`<image x="${f(x + this.tx)}" y="${f(y + this.ty)}" width="${f(w)}" height="${f(h)}" preserveAspectRatio="none"` +
            ` style="image-rendering:pixelated"${this.#attrs()} href="${canvas.toDataURL('image/png')}"/>`)
    }
    toString() {
        this.#flush()
        return `<svg xmlns="http://www.w3.org/2000/svg" width="${f(this.width)}" height="${f(this.height)}" viewBox="0 0 ${f(this.width)} ${f(this.height)}">` +
            `<defs>${this.defs.join('')}</defs>${this.out.join('\n')}</svg>`
    }
}
