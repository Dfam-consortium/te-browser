import test from 'node:test'
import assert from 'node:assert/strict'
import {dfamTracks} from '../src/dfam.js'

test('records from the Dfam API become 0-based tracks', () => {
    const self = {start: 1, end: 1842, pstart: 1, pend: 287, sstart: 1566, send: 1842, strand: '-', score: 2000, identity: 96.3}
    const rel = {start: 11, end: 17, name: 'Other#DNA', strand: '+', ostart: 1, oend: 6, osize: 9, seq: 'ACGTTT', oseq: 'ACGTACG', cigar: '3M2I1M3D'}
    const protein = {start: 407, end: 979, name: 'P', oStrand: '+', oChromStart: 1, oChromEnd: 194, oSequence: 'MV'}
    const t = dfamTracks({tandemRepeats: [{start: 1, end: 49, name: 'CCCTCT', strand: '+'}], selfAlignments: [self], relationships: [rel], proteins: [protein]})
    assert.deepEqual(t.map(x => x.type), ['annotation', 'selfpair', 'chain', 'protein'])
    assert.deepEqual([t[0].features[0].start, t[0].features[0].strand], [0, undefined])
    assert.deepEqual([t[1].features[0].start, t[1].features[0].pstart, t[1].features[0].sstart, t[1].features[0].send], [0, 0, 1565, 1842])
    assert.equal(t[2].features[0].ostart, 1)
    assert.deepEqual([t[2].features[0].components[0].start, t[2].features[0].components[0].ostart, t[2].features[0].components[0].cigar], [10, 0, '3M2I1M3D'])
    assert.deepEqual([t[3].features[0].start, t[3].features[0].strand, t[3].features[0].exons[0].start], [406, '+', 406])
    assert.equal(self.start, 1, 'the input is not changed')
})
test('missing and empty records give no track', () => assert.deepEqual(dfamTracks({tandemRepeats: null, selfAlignments: []}), []))
