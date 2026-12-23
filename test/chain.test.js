import test from 'node:test'
import assert from 'node:assert/strict'
import {joinFragments, gapBetween} from '../src/chain.js'
import {ChainTrack} from '../src/tracks/features.js'

const hit = (start, end, ostart, oend, more = {}) => ({name: 'X#DNA', strand: '+', osize: 1000, score: 300, start, end, ostart: ostart + 1, oend, components: [{start, end, ostart, oend}], ...more})

const minus = {strand: '-'}

test('Pieces a simple insertion or deletion apart are joined', () => {
    const [f, ...rest] = joinFragments([hit(500, 600, 152, 252), hit(100, 200, 50, 150)])      // 300 bp extra in the consensus
    assert.equal(rest.length, 0)
    assert.deepEqual([f.start, f.end, f.ostart, f.oend, f.score, f.joined], [100, 600, 51, 252, 600, 2])
    assert.deepEqual(gapBetween(...f.components, '+'), {gap: 300, unaligned: 2})
    assert.equal(joinFragments([hit(100, 200, 50, 150), hit(205, 300, 700, 795)]).length, 1)    // 550 bp missing from it
    assert.equal(joinFragments([hit(100, 200, 50, 150), hit(400, 500, 345, 445)]).length, 1)    // same spacing
    assert.equal(joinFragments([hit(100, 200, 50, 150), hit(195, 300, 146, 251)]).length, 1)    // ends run on by 5
    assert.equal(joinFragments([0, 1, 2].map(i => hit(i * 200, i * 200 + 100, i * 100, i * 100 + 100))).length, 1)
})
test('On the reverse strand the other family runs backwards', () => {
    const [f, ...rest] = joinFragments([hit(100, 200, 300, 400, minus), hit(500, 600, 190, 290, minus)])
    assert.equal(rest.length, 0)
    assert.deepEqual(gapBetween(...f.components, '-'), {gap: 300, unaligned: 10})
    assert.deepEqual(ChainTrack.unaligned(f), [600, 190])
    assert.equal(joinFragments([hit(100, 200, 190, 290, minus), hit(500, 600, 300, 400, minus)]).length, 2)
})
test('Anything else stays apart', () => {
    const a = hit(100, 200, 300, 400)
    for (const b of [
        hit(500, 600, 50, 150),                     // other order
        hit(180, 300, 400, 520), hit(210, 310, 370, 470),   // overlaps, on either side
        hit(500, 600, 550, 650),                    // 300 and 150 bp between them
        hit(210, 310, 410, 510, minus), hit(210, 310, 410, 510, {name: 'Y'})
    ]) assert.equal(joinFragments([a, b]).length, 2)
})
test('One family keeps to its own rows, and top families show all their pieces', () => {
    const view = {scale: 1, axis: {columns: 2000, x0: p => p, x1: p => p}}
    const track = new ChainTrack({features: [
        hit(100, 400, 0, 300, {score: 900}), hit(1500, 1800, 0, 300, {...minus, score: 800}), hit(150, 350, 600, 800, {score: 210}),
        hit(800, 1000, 0, 200, {name: 'Y', score: 500}), hit(120, 300, 0, 180, {name: 'Z', score: 250})
    ]}, {consensus: 'A'.repeat(2000)})
    assert.deepEqual(track.visible().map(f => f.name), ['X#DNA', 'X#DNA', 'X#DNA', 'Y'])       // Z is covered by X
    const {items, blocks} = track.layout(view)
    const x = items.filter(i => i.f.name === 'X#DNA'), y = items.find(i => i.f.name === 'Y')
    assert.equal(blocks[0].rows, 2)
    assert.ok(x.every(i => i.row < 2) && y.row === 2)     // Y would fit between the pieces of X
    assert.deepEqual(x.filter(i => i.text.includes('X#DNA')).length, 1)
    track.filter = 'all'
    track.version++
    assert.ok(track.layout(view).items.some(i => i.f.name === 'Z'))
})
test('Chains supplied already joined are left alone', () => {
    const f = {...hit(0, 300, 0, 300), components: [{start: 0, end: 100, ostart: 0, oend: 100}, {start: 200, end: 300, ostart: 200, oend: 300}]}
    assert.deepEqual(joinFragments([f, hit(500, 600, 500, 600)]).length, 2)
})
test('Between fragments: raised line to scale, or numbered when there is no room', () => {
    const view = {scale: 1, x0: p => p, x1: p => p}, part = (start, end, ostart, oend) => ({start, end, ostart, oend})
    const narrower = ChainTrack.between(part(0, 300, 0, 300), part(700, 1000, 500, 800), '+', view)
    assert.deepEqual([narrower.scaled, narrower.b - narrower.a], [true, 200])
    const wider = ChainTrack.between(part(0, 300, 0, 300), part(320, 600, 3000, 3280), '+', view)
    assert.equal(wider.scaled, false)
    assert.ok(wider.b - wider.a > 20 && wider.over > 0)
    assert.ok(ChainTrack.between(part(0, 300, 0, 300), part(700, 1000, 300, 600), '+', view).peak)
})
test('The number between close pieces has a line as wide as itself, and is left out between tiny ones', () => {
    const view = {scale: 3, x0: p => p * 3, x1: p => p * 3}, part = (start, end, ostart, oend) => ({start, end, ostart, oend})
    const tigger = ChainTrack.between(part(0, 73, 0, 75), part(73, 348, 327, 602), '+', view)      // Tigger3a against Tigger3c
    assert.equal(tigger.unaligned, 252)
    assert.ok(tigger.fits && !tigger.scaled && tigger.b - tigger.a >= 30)
    assert.equal(ChainTrack.between(part(0, 5, 0, 5), part(5, 10, 300, 305), '+', view).fits, false)
})
