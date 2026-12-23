import test from 'node:test'
import assert from 'node:assert/strict'
import fs from 'node:fs'
import {dfamTracks} from '../src/core.js'

test('The viewer in the Python package is up to date', async t => {
    let make
    try { make = (await import('../build-viewer.mjs')).reportViewer } catch { return t.skip('needs esbuild: npm install') }
    assert.ok(fs.readFileSync('python/te_report/viewer.js', 'utf8') === await make(), 'run `npm run build` and commit python/te_report/viewer.js')
})
test('Protein records with frameshifts', () => {
    const one = {start: 11, end: 40, name: 'P', oStrand: '-', oChromStart: 1, oChromEnd: 9, oSequence: 'MKV'}
    const [{features: [a, b]}] = dfamTracks({proteins: [one, {...one, exon_starts: [30, 11], exon_ends: [40, 28], shifts: [28]}]})
    assert.deepEqual([a.start, a.end, a.exons.length, a.shifts], [10, 40, 1, undefined])
    assert.deepEqual([b.exons.map(e => [e.start, e.end]), b.shifts], [[[29, 40], [10, 28]], [27]])
})
