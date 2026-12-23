export const FONT = 'system-ui, -apple-system, "Segoe UI", Helvetica, Arial, sans-serif'
export const MONO = 'ui-monospace, Menlo, Consolas, "DejaVu Sans Mono", monospace'
export const INK = '#1f2933', INK2 = '#5b6773', FAINT = '#c3cad2', GRID = '#e6eaee'
export const BAR = '#dce2e9', DEL = '#7c8894'
// Change types. The first three pass an all-pairs colour-blindness check; CpG is deliberately recessive.
export const TS = '#2a78d6', TV = '#eb6834', INS = '#4a3aa7', CPG_COLOR = '#a3afbc', OTHER = '#8a7f72'
export const BASES = {A: '#1baf7a', C: '#2a78d6', G: '#eda100', T: '#e34948'}
// Repeat classes: fixed assignment, so a class keeps its colour whatever else is shown
const CLASSES = {DNA: '#2a78d6', LTR: '#eb6834', LINE: '#1b9e77', SINE: '#c98a00', RC: '#c2558f', Satellite: '#6a4ce2'}
export const classOf = name => (/#([^/\s]+)/.exec(name || '')?.[1] || '').replace('?', '')
export const classColor = name => CLASSES[classOf(name)] || '#7b8794'

const mix = (a, b, t) => a.map((v, i) => Math.round(v + (b[i] - v) * t))
const STOPS = [[214, 222, 231], [122, 160, 205], [42, 98, 168], [12, 41, 84]]
/** Sequential ramp, one hue, light to dark; t in 0..1 */
export function ramp(t) {
    const x = Math.max(0, Math.min(1, t)) * (STOPS.length - 1), i = Math.min(STOPS.length - 2, Math.floor(x))
    return mix(STOPS[i], STOPS[i + 1], x - i)
}
export const rgb = c => `rgb(${c.join(',')})`

/** Shorten text to a pixel width. */
export function fit(ctx, text, width) {
    if (ctx.measureText(text).width <= width) return text
    let a = 0, b = text.length
    while (a < b) {
        const m = (a + b + 1) >> 1
        if (ctx.measureText(text.slice(0, m) + '…').width <= width) a = m; else b = m - 1
    }
    return a ? text.slice(0, a) + '…' : ''
}
export const pct = (v, d = 1) => `${(100 * v).toFixed(d)}%`
