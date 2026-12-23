const MAX_HEIGHT = 8000       // browsers limit the size of a canvas; taller content scrolls

/**
 * Base class for tracks. Drawing uses only the canvas calls that SvgContext also supports, so every
 * track can be exported as PNG or SVG without extra code.
 *
 *   contentHeight(view)              full height in pixels
 *   draw(ctx, view, {top, height})   draw the part from `top`; the gutter is x < view.left
 *   hit(x, y, view)                  {title, fields: [[name, value]], copy: [[label, () => text]]} at content y
 *   hover(x, y, view)                the same for the pointer resting there; by default hit()
 *   controls()                       header controls: {type: 'select'|'segment'|'toggle'|'range', label, value, options, set}
 *                                    `primary: true` keeps a control visible; the rest open with "Options"
 *   legend()                         [{label, color, shape}]
 *   summary()                        short text after the title
 */
export class Track {
    constructor(config, browser) {
        this.config = config
        this.browser = browser
        this.name = config.name || ''
        this.hidden = !!config.hidden
        this.maxHeight = config.height      // of the track's window. undefined: decide from the content; Infinity: fit it
        this.plotHeight = config.height || 300      // used by plots that scale (see `scaled`)
    }
    /** True while the track draws a plot that stretches to `plotHeight`, instead of rows that may scroll. */
    get scaled() { return false }
    /** Content taller than this starts in a window of `plotHeight`. */
    get fitLimit() { return Infinity }
    /** Height on the page, and in images, of content that is `full` pixels tall. */
    shownHeight(full) {
        if (this.scaled) return full
        return Math.min(full, MAX_HEIGHT, this.maxHeight ?? (full > this.fitLimit ? this.plotHeight : full))
    }
    /** Set the height of a scaled plot. */
    resize(height) { this.plotHeight = height }
    contentHeight() { return 40 }
    draw() {}
    hit() {}
    hover(...at) { return this.hit(...at) }
    controls() { return [] }
    legend() { return [] }
    summary() { return '' }
}
