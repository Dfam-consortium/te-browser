import {Track} from './track.js'
import {FONT, MONO, INK, INK2, FAINT, CPG_COLOR, BASES} from '../theme.js'

const MIN_LETTER = 7

/** Position scale with the consensus sequence below it (or CpG sites, when too small to read). */
export class RulerTrack extends Track {
    contentHeight() { return 42 }
    draw(ctx, view, {height}) {
        const seq = this.browser.consensus, L = seq.length, letters = view.scale >= MIN_LETTER
        ctx.font = `10px ${FONT}`
        ctx.fillStyle = INK2
        ctx.textAlign = 'right'
        ctx.textBaseline = 'middle'
        ctx.fillText('Consensus position', view.left - 8, 9)
        ctx.fillText(letters ? 'Consensus' : 'CpG sites', view.left - 8, 34)
        ctx.save()
        view.clip(ctx, height)
        const [a, b] = view.range()
        const raw = 75 * (b - a) / view.width, mag = 10 ** Math.floor(Math.log10(Math.max(1, raw)))
        const step = Math.max(1, [1, 2, 5, 10].find(m => m * mag >= raw) * mag)
        ctx.fillStyle = FAINT
        ctx.fillRect(view.left, 22, Math.min(view.right, view.px(view.axis.columns)) - view.left, 1)
        const ticks = [1]
        for (let t = step; t <= L; t += step) if (t > 1) ticks.push(t)
        for (const t of ticks) {
            if (t < a || t > b + 1) continue
            const x = (view.x0(t - 1) + view.x1(t)) / 2
            ctx.fillStyle = FAINT
            ctx.fillRect(x - 0.5, 18, 1, 5)
            ctx.fillStyle = INK2
            const label = t.toLocaleString('en-US'), w = ctx.measureText(label).width / 2
            ctx.textAlign = 'center'
            // The label of position 1 gives way when the next one is close
            if (t === 1 && ticks[1] && view.x0(ticks[1] - 1) - x < 45) continue
            ctx.fillText(label, Math.min(view.right - w, Math.max(view.left + w, x)), 9)
        }
        if (letters) {
            ctx.font = `bold 11px ${MONO}`
            ctx.textAlign = 'center'
            for (let p = a; p < b; p++) {
                const x = view.x0(p)
                ctx.globalAlpha = 0.16
                ctx.fillStyle = BASES[seq[p]] || FAINT
                ctx.fillRect(x, 27, view.scale - (view.scale > 9 ? 1 : 0), 14)
                ctx.globalAlpha = 1
                ctx.fillStyle = INK
                ctx.fillText(seq[p], x + view.scale / 2, 34.5)
            }
        } else {
            ctx.fillStyle = CPG_COLOR
            for (let p = a; p < b; p++) if (seq[p] === 'C' && seq[p + 1] === 'G') ctx.fillRect(view.x0(p), 29, Math.max(1, 2 * view.scale), 10)
        }
        ctx.restore()
    }
}
