import {Track} from './track.js'
import {FONT, INK2, GRID, TS, TV, CPG_COLOR, pct} from '../theme.js'

const TOP = 6, COVER = 38, GAP = 14, CHANGE = 46

/** Sequence depth, and the share of sequences that differ from the consensus, at each position. */
export class ConservationTrack extends Track {
    constructor(config, browser) {
        super({name: 'Depth and change', ...config}, browser)
        this.msa = browser.msa
        this.maxDepth = 0
        for (let p = 0; p < this.msa.length; p++) this.maxDepth = Math.max(this.maxDepth, this.msa.depthAt(p))
    }
    contentHeight() { return TOP + COVER + GAP + CHANGE + 4 }
    legend() {
        return [{label: 'Transition', color: TS}, {label: 'Transversion', color: TV}, {label: 'CpG change', color: CPG_COLOR}]
    }
    draw(ctx, view, {height}) {
        const m = this.msa, [a, b] = view.range(), base = TOP + COVER, floor = base + GAP + CHANGE
        ctx.font = `10px ${FONT}`
        ctx.textAlign = 'right'
        ctx.textBaseline = 'middle'
        for (const [text, y] of [[this.maxDepth.toLocaleString('en-US'), TOP], ['0', base], ['100%', base + GAP], ['0', floor]]) {
            ctx.fillStyle = INK2
            ctx.fillText(text, view.left - 8, y)
            ctx.fillStyle = GRID
            ctx.fillRect(view.left, y - 0.5, view.width, 1)
        }
        ctx.fillStyle = INK2
        ctx.textAlign = 'left'
        ctx.fillText('Sequences', 10, TOP + COVER / 2)
        ctx.fillText('Differ from', 10, base + GAP + CHANGE / 2 - 6)
        ctx.fillText('consensus', 10, base + GAP + CHANGE / 2 + 6)
        ctx.save()
        view.clip(ctx, height)
        // With several positions per pixel, show the deepest / most changed one
        const bins = new Map()
        for (let p = a; p < b; p++) {
            const [x, w] = view.bar(p)
            const depth = m.depthAt(p), [ts, tv, cpg] = [6, 7, 8].map(k => depth ? m.counts[k][p] / depth : 0)
            const q = bins.get(x)
            if (!q) bins.set(x, {w, depth, ts, tv, cpg})
            else {
                q.depth = Math.max(q.depth, depth)
                if (ts + tv + cpg > q.ts + q.tv + q.cpg) Object.assign(q, {ts, tv, cpg})
            }
        }
        const gap = view.scale >= 4 ? 1 : 0
        ctx.fillStyle = '#b8c4d1'
        for (const [x, q] of bins) ctx.fillRect(x, base - COVER * q.depth / this.maxDepth, q.w, COVER * q.depth / this.maxDepth)
        for (const [key, below, color] of [['ts', [], TS], ['tv', ['ts'], TV], ['cpg', ['ts', 'tv'], CPG_COLOR]]) {
            ctx.fillStyle = color
            for (const [x, q] of bins) {
                const y = floor - CHANGE * (q[key] + below.reduce((t, k) => t + q[k], 0))
                ctx.fillRect(x, y, q.w - gap, CHANGE * q[key])
            }
        }
        ctx.restore()
    }
    hit(x, y, view) {
        const p = view.axis.position(view.col(x))
        if (x < view.left || p < 0) return
        const m = this.msa, depth = m.depthAt(p), share = k => depth ? `${m.counts[k][p]} (${pct(m.counts[k][p] / depth)})` : '0'
        return {
            title: `Position ${p + 1}: consensus ${m.consensus[p]}`,
            fields: [['Sequences', depth], ...['A', 'C', 'G', 'T'].map((c, k) => [c, share(k)]), ['Deleted', share(4)]]
        }
    }
}
