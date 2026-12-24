import test from 'node:test'
import assert from 'node:assert/strict'
import fs from 'node:fs'
import {findStructures, describeStructure} from '../src/repeats.js'

const d = (a0, a1, b0, b1) => ({a: [a0, a1], b: [b0, b1], inverted: false})
const r = (a0, a1, b0, b1) => ({a: [a0, a1], b: [b0, b1], inverted: true})
const names = (pairs, L = 2000) => findStructures(pairs, L).map(describeStructure)

test('all pairs of a tandem array become one structure', () => {
    const pairs = []
    for (let k = 1; k < 8; k++) pairs.push(d(100, 900 - k * 100, 100 + k * 100, 900))   // 8 units of 100 bp
    assert.deepEqual(names(pairs), ['Tandem, ~100 bp unit × 8'])
})
test('SVA_F, as the Dfam API returns it', () => {
    const track = JSON.parse(fs.readFileSync(new URL('../demo/data/SVA_F-tracks.json', import.meta.url))).find(t => t.type === 'selfpair')
    const s = findStructures(track.features.map(f => ({a: [f.pstart, f.pend], b: [f.sstart, f.send], inverted: f.strand === '-'})), 1375)
    assert.equal(s.filter(x => x.kind === 'tandem').length, 1)
})
test('two touching copies are a tandem duplication', () => assert.deepEqual(names([d(100, 400, 402, 702)]), ['Tandem, ~302 bp unit × 2']))
test('a dimer with one longer half has two copies, not a part of a third', () => {
    const aluY = 'GGCCGGGCGCGGTGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGAGGCGGGCGGATCACGAGGTCAGGAGATCGAGACCATCCTGGCTAACACGGTGAAACCCCGTCTCTACTAAAAATACAAAAAATTAGCCGGGCGTGGTGGCGGGCGCCTGTAGTCCCAGCTACTCGGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCGGAGCTTGCAGTGAGCCGAGATCGCGCCACTGCACTCCAGCCTGGGCGACAGAGCGAGACTCCGTCTCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA'
    const [s, ...more] = findStructures([d(1, 132, 135, 297)], aluY)
    assert.equal(more.length, 0)
    assert.deepEqual([s.start, s.end, s.units], [1, 297, [{start: 1, end: 132}, {start: 135, end: 297}]])
    assert.equal(describeStructure(s), 'Tandem, ~134 bp unit × 2')
})
test('one alignment does not hide a third unit, whole or in part', () => {
    let x = 7; const rnd = n => Array.from({length: n}, () => 'ACGT'[(x = x * 16807 % 2147483647) % 4]).join('')
    const u = rnd(100), found = (pair, s) => findStructures([pair], rnd(50) + s + rnd(50)).map(describeStructure)
    assert.deepEqual(found(d(50, 170, 150, 270), u + u + u.slice(0, 20)), ['Tandem, ~100 bp unit × 2.2'])
    assert.deepEqual(found(d(50, 250, 250, 450), u.repeat(4)), ['Tandem, ~100 bp unit × 4.0'])
})
test('unrelated neighbouring arrays stay apart', () => {
    assert.deepEqual(names([d(0, 90, 10, 100), d(110, 310, 143, 343)]), ['Tandem, ~10 bp unit × 10', 'Tandem, ~33 bp unit × 7'])
})
test('interspersed copies are one family with directions', () => {
    const [s, ...more] = findStructures([d(100, 200, 500, 600), r(100, 200, 900, 1000), r(502, 600, 900, 998)], 2000)
    assert.equal(more.length, 0)
    assert.deepEqual(s.copies.map(c => [c.start, c.reversed]), [[100, false], [500, false], [900, true]])
    assert.equal(describeStructure(s), '3 copies, 100 bp, both directions')
})
test('terminal repeats', () => {
    assert.deepEqual(names([r(0, 30, 1970, 2000)]), ['Terminal inverted repeat, 30 bp'])
    assert.deepEqual(names([d(0, 400, 1600, 2000)]), ['Terminal direct repeat, 400 bp'])
    assert.deepEqual(names([r(300, 330, 700, 730)]), ['Inverted repeat, 30 bp'])
})
test('palindromes, reported once', () => assert.deepEqual(names([r(100, 148, 100, 148), r(101, 149, 101, 149)]), ['Palindrome, 49 bp']))
test('the trivial self match is ignored', () => assert.deepEqual(names([d(0, 2000, 0, 2000)]), []))
test('a collapsed array from the Dfam API is kept, with its last unit and a unit length', () => {
    let x = 7; const rnd = n => Array.from({length: n}, () => 'ACGT'[(x = x * 16807 % 2147483647) % 4]).join('')
    const u = rnd(60), seq = rnd(100) + u.repeat(6) + rnd(200)
    const [s, ...more] = findStructures([d(100, 400, 100, 400)], seq)     // the API's record ends one unit early
    assert.equal(more.length, 0)
    assert.deepEqual([s.kind, s.period, s.start, s.end], ['tandem', 60, 100, 460])
    assert.equal(describeStructure({...s, period: undefined}), 'Tandem, 360 bp, unit unclear')
})
test('arrays that resemble each other are linked once', () => {
    const pairs = [d(0, 300, 50, 350), d(1000, 1300, 1050, 1350)]
    for (let i = 0; i < 6; i++) for (let j = 0; j < 6; j++) pairs.push(r(i * 50, i * 50 + 50, 1000 + j * 50, 1050 + j * 50))
    const s = findStructures(pairs, 2000)
    assert.deepEqual(s.map(q => q.kind).sort(), ['repeat', 'tandem', 'tandem'])
    assert.equal(s.find(q => q.kind === 'repeat').pairs.length, 36)
})
