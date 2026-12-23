import test from 'node:test'
import assert from 'node:assert/strict'
import {dfamTracks} from '../src/dfam.js'
import {codingPositions, placeResidues} from '../src/translate.js'
import {CodingTrack} from '../src/tracks/features.js'

const CODON = {M: 'ATG', K: 'AAA', V: 'GTC', L: 'CTG', S: 'TCA', T: 'ACC', G: 'GGA', H: 'CAC', R: 'CGT', D: 'GAC', E: 'GAG', P: 'CCA'}
const protein = 'MKVLSTGHRDEPMVKLTSGRHEDPKLMVSTGHRDEPKKVLMSTG', dna = [...protein].map(a => CODON[a]).join('')
const reverse = s => [...s].reverse().map(b => ({A: 'T', C: 'G', G: 'C', T: 'A'}[b])).join('')
const place = (seq, exons, strand = '+', p = protein) => placeResidues(seq, codingPositions(exons, strand), strand, p)
const cds = more => ({product: 'x_pol', translation: protein, start: 1, end: dna.length, exon_starts: [1], exon_ends: [dna.length], reverse: false, ...more})

test('Curated coding sequences become a track, 0-based and low to high', () => {
    const [t] = dfamTracks({codingSequences: [cds({start: 11, end: 40, exon_starts: [11], exon_ends: [40], translation: 'MKV\nLS*'}),
        cds({start: 100, end: 21, exon_starts: [100, 50], exon_ends: [71, 21], reverse: true})]})
    assert.equal(t.type, 'coding')
    const [a, b] = t.features
    assert.deepEqual([a.start, a.end, a.strand, a.oSequence], [10, 40, '+', 'MKVLS'])
    assert.deepEqual([b.start, b.end, b.strand, b.exons], [20, 100, '-', [{start: 70, end: 100}, {start: 20, end: 50}]])
    assert.deepEqual(dfamTracks({codingSequences: []}), [])
    assert.equal(dfamTracks({codingSequences: [cds({exon_starts: null, exon_ends: null})]})[0].features[0].end, dna.length)
})
test('Residues are placed on both strands, across exons, and around the end of the consensus', () => {
    const all = c => { assert.equal(c.length, protein.length); assert.ok(c.every(x => x.same && !x.shift)) }
    all(place('TT' + dna, [{start: 2, end: 2 + dna.length}]))
    all(place(reverse(dna) + 'TT', [{start: 0, end: dna.length}], '-'))
    all(place(dna.slice(0, 40) + 'GTAAGT' + dna.slice(40), [{start: 0, end: 40}, {start: 46, end: 6 + dna.length}]))
    const wrapped = place(dna.slice(60) + 'CCCC' + dna.slice(0, 60), [{start: dna.length - 56, end: dna.length + 4}, {start: 0, end: dna.length - 60}])
    all(wrapped)
    assert.deepEqual(wrapped[0].at, [dna.length - 56, dna.length - 55, dna.length - 54])
})
test('A frameshift is found, and the residues after it still match', () => {
    const seq = dna.slice(0, 45) + 'G' + dna.slice(45), c = place(seq, [{start: 0, end: seq.length}])
    assert.ok(c.filter(x => x.same).length >= protein.length - 1)
    assert.deepEqual(c.filter(x => x.shift).map(x => x.shift), [1])
    assert.ok(Math.abs(c.find(x => x.shift).i - 15) <= 1)
    assert.deepEqual(c.at(-1).at, [seq.length - 3, seq.length - 2, seq.length - 1])
})
test('A residue without a codon is left out, not counted as a frameshift', () => {
    const c = place(dna.slice(0, 45) + dna.slice(48), [{start: 0, end: dna.length - 3}])
    assert.equal(c.length, protein.length - 1)
    assert.ok(c.every(x => x.same && !x.shift))
    assert.equal(c.at(-1).i, protein.length - 1)
})
test('An unrelated protein is shown as stored', () => {
    const c = place('T'.repeat(dna.length), [{start: 0, end: dna.length}])
    assert.equal(c.length, protein.length)
    assert.ok(c.every(x => !x.same))
})
test('The track lists what the record says', () => {
    const [t] = dfamTracks({codingSequences: [cds({protein_type: 'pol', frameshifts: 2, stop_codons: 0, description: null})]})
    const track = new CodingTrack(t, {consensus: dna, view: {scale: 5}}), d = track.describe(track.features[0], 4), f = Object.fromEntries(d.fields)
    assert.equal(d.title, 'x_pol')
    assert.equal(f['Residue 2'], 'K')
    assert.equal(f.Length, `${dna.length} bp, ${protein.length} aa`)
    assert.deepEqual([f.Type, f.Frameshifts, 'Stop codons' in f, 'Description' in f], ['pol', 2, false, false])
})
