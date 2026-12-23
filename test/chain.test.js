import test from 'node:test'
import assert from 'node:assert/strict'
import {joinFragments, gapBetween} from '../src/chain.js'
import {ChainTrack} from '../src/tracks/features.js'

const hit = (start, end, ostart, oend, more = {}) => ({name: 'X#DNA', strand: '+', osize: 1000, score: 300, start, end, ostart: ostart + 1, oend, components: [{start, end, ostart, oend}], ...more})

test('Hits in the same order in both sequences are joined', () => {
    const [f, ...rest] = joinFragments([hit(500, 600, 300, 400), hit(100, 200, 50, 150)])
    assert.equal(rest.length, 0)
    assert.deepEqual([f.start, f.end, f.ostart, f.oend, f.score, f.joined], [100, 600, 51, 400, 600, 2])
    assert.deepEqual(gapBetween(...f.components, '+'), {gap: 300, unaligned: 150})
})
test('On the reverse strand the other family runs backwards', () => {
    const minus = {strand: '-'}
    const [f, ...rest] = joinFragments([hit(100, 200, 300, 400, minus), hit(500, 600, 50, 150, minus)])
    assert.equal(rest.length, 0)
    assert.deepEqual(gapBetween(...f.components, '-'), {gap: 300, unaligned: 150})
    assert.deepEqual(ChainTrack.unaligned(f), [600, 50])
    assert.equal(joinFragments([hit(100, 200, 50, 150, minus), hit(500, 600, 300, 400, minus)]).length, 2)
})
test('Not joined: other order, repeats of the same part, another strand or family', () => {
    const a = hit(100, 200, 300, 400)
    for (const b of [hit(500, 600, 50, 150), hit(500, 600, 310, 410), hit(150, 260, 500, 610), hit(500, 600, 500, 600, {strand: '-'}), hit(500, 600, 500, 600, {name: 'Y'})]) {
        assert.equal(joinFragments([a, b]).length, 2)
    }
})
test('A small overlap is allowed, and every hit is kept', () => {
    assert.equal(joinFragments([hit(100, 200, 100, 200), hit(190, 300, 195, 305)]).length, 1)
    const all = joinFragments([hit(0, 100, 0, 100), hit(200, 300, 200, 300), hit(200, 300, 700, 800), hit(400, 500, 400, 500)])
    assert.deepEqual(all.map(f => f.joined || 1), [3, 1])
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
