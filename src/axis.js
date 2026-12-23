/**
 * The shared horizontal axis. Normally one display column per consensus position; when insertion
 * columns are shown, alignment columns between consensus positions get display columns too.
 */
export class Axis {
    constructor(length, msa, minInsertion) {
        this.length = length
        this.expanded = false
        this.columns = length
        if (!msa || minInsertion === undefined) return
        const map = [], start = new Int32Array(length), min = Math.max(1, minInsertion * msa.rows.length)
        for (let p = 0; p < length; p++) {
            start[p] = map.length
            map.push(msa.columns[p])
            if (p + 1 < length) for (let i = msa.columns[p] + 1; i < msa.columns[p + 1]; i++) if (msa.insertionCounts[i] >= min) map.push(-i - 1)
        }
        this.expanded = map.length > length
        this.columns = map.length
        this.start = start
        // Alignment column of each display column; insertion columns are stored as -(column + 1)
        this.map = map
    }
    /** Display column where a position starts / ends */
    x0(p) { return !this.expanded ? p : p >= this.length ? this.columns : this.start[Math.max(0, p)] }
    x1(p) { return !this.expanded ? p : p <= 0 ? 0 : this.start[Math.min(p, this.length) - 1] + 1 }
    /** Consensus position at a display column (the preceding position for insertion columns) */
    position(d) {
        d = Math.floor(d)
        if (d < 0 || d >= this.columns) return -1
        if (!this.expanded) return d
        let a = 0, b = this.length - 1
        while (a < b) { const m = (a + b + 1) >> 1; if (this.start[m] <= d) a = m; else b = m - 1 }
        return a
    }
    /** Alignment column if this display column is an insertion, else -1 */
    insertion(d) { return this.expanded && this.map[Math.floor(d)] < 0 ? -this.map[Math.floor(d)] - 1 : -1 }
}

/** The visible window. px() converts a display column to pixels. */
export class View {
    constructor(axis, start, end, left, width) { Object.assign(this, {axis, start, end, left, width}) }
    get scale() { return this.width / (this.end - this.start) }     // pixels per column
    get right() { return this.left + this.width }
    px(d) { return this.left + (d - this.start) * this.scale }
    col(x) { return this.start + (x - this.left) / this.scale }
    x0(p) { return this.px(this.axis.x0(p)) }
    x1(p) { return this.px(this.axis.x1(p)) }
    /** Whole-pixel left edge and width of a position, so that neighbouring bars meet without seams */
    bar(p) {
        const x = Math.round(this.x0(p))
        return [x, Math.max(1, Math.round(this.x0(p) + this.scale) - x)]
    }
    /** Consensus positions on screen, half-open */
    range() {
        return [Math.max(0, this.axis.position(Math.max(0, this.start))),
            Math.min(this.axis.length, this.axis.position(Math.min(this.axis.columns, Math.ceil(this.end)) - 1) + 1)]
    }
    clip(ctx, height) {
        ctx.beginPath()
        ctx.rect(this.left, 0, this.width, height)
        ctx.clip()
    }
}
