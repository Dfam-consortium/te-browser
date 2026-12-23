import test from 'node:test'
import assert from 'node:assert/strict'
import fs from 'node:fs'
import {parseStockholm, parseAlignedFasta, parseBed} from '../src/formats/text.js'
import {openAlignment} from '../src/formats/load.js'
import '../src/formats/comsa.js'
import {readFooter} from '../comsa/comsa.js'
import {Msa, ABSENT, DELETION, MATCH, TRANSITION, TRANSVERSION, CPG} from '../src/msa.js'
import {clusterRows} from '../src/cluster.js'
import {MsaTrack} from '../src/tracks/msa.js'
import {SvgContext} from '../src/svg-context.js'

const file = n => fs.readFileSync(new URL(n, import.meta.url))
const msa = (rf, ...seqs) => new Msa({id: 'x', rf, rows: seqs.map((seq, i) => ({name: `s${i}`, seq}))})

test('Stockholm: several families, RF, metadata', () => {
    const [a, b] = parseStockholm(file('two.sto').toString())
    assert.equal(a.id, 'one'); assert.equal(a.ac, 'X1.1'); assert.equal(a.rf, 'AC.GT')
    assert.deepEqual(b.rows, [{name: 'c', seq: 'AAA'}, {name: 'd', seq: 'AAT'}])
})
test('Stockholm: interleaved blocks and CRLF', () => {
    const [a] = parseStockholm('# STOCKHOLM 1.0\r\na AC\r\nb A-\r\n#=GC RF AC\r\n\r\na GT\r\nb GT\r\n#=GC RF GT\r\n//\r\n')
    assert.deepEqual(a.rows, [{name: 'a', seq: 'ACGT'}, {name: 'b', seq: 'A-GT'}])
    assert.equal(a.rf, 'ACGT')
})
test('unequal lengths are rejected', () => {
    assert.throws(() => parseStockholm('# STOCKHOLM 1.0\na ACG\nb AC\n//\n'), /columns/)
    assert.throws(() => parseAlignedFasta('>a\nACG\n>b\nAC\n'), /not an alignment/)
})
test('CoMSA archives decode to the same families as the text', async () => {
    const o = await openAlignment({bytes: file('two.smsac'), name: 'two.smsac'})
    assert.deepEqual(o.families.map(f => f.ac), ['X1.1', 'X2.1'])
    const text = parseStockholm(file('two.sto').toString())
    assert.deepEqual(await o.load(0), text[0]); assert.deepEqual(await o.load(1), text[1])
    const f = await openAlignment({bytes: file('small.msac'), name: 'small.msac'})
    assert.deepEqual(f.load(0).rows.map(r => r.seq), ['AC-GT', 'ACCGT', 'AT-G-'])
})
test('damaged CoMSA archives give an error', async () => {
    const b = file('two.smsac')
    assert.throws(() => readFooter(b.subarray(0, b.length - 3)))
    const c = Buffer.from(b); c.fill(0x55, 8, 60)
    await assert.rejects(async () => (await openAlignment({bytes: c, name: 'x.smsac'})).load(0), /CoMSA/)
})
test('classes, insertions, extents and divergence', () => {
    //              consensus  A C G - T A
    const m = msa('ACG.TA', 'ACG.TA', 'ATGCCA', '--T.-A', '.CA.T.')
    assert.equal(m.consensus, 'ACGTA')
    const classes = i => Array.from({length: 5}, (_, p) => m.classAt(m.rows[i], p))
    assert.deepEqual(classes(0), Array(5).fill(MATCH))
    assert.deepEqual(classes(1), [MATCH, CPG, MATCH, TRANSITION, MATCH])      // C>T in CpG
    assert.deepEqual(classes(2), [ABSENT, ABSENT, TRANSVERSION, DELETION, MATCH])
    assert.deepEqual(classes(3), [ABSENT, MATCH, CPG, MATCH, ABSENT])         // G>A in CpG
    assert.deepEqual(m.rows[1].insertions, [{pos: 3, len: 1}])
    assert.equal(m.rows[1].divergence, 1 / 5)
    assert.equal(m.depthAt(3), 4)
    assert.equal(m.sequenceOf(m.rows[2]), 'TA')
})
test('consensus without a usable RF line', () => {
    assert.equal(msa('', 'AC-G', 'ACTG', 'AC-G').consensus, 'ACG')
    assert.equal(msa('xx.x', 'AC-G', 'ACTG', 'AC-G').consensus, 'ACG')
})
test('strand comes from the Dfam range suffix', () => {
    const m = new Msa({rf: 'A', rows: [{name: 'hg38:chr1:20-10', seq: 'A'}, {name: 'chr_-:1-9', seq: 'A'}]})
    assert.deepEqual(m.rows.map(r => r.strand), ['-', '+'])
})
test('clustering recovers planted subfamilies, including fragments', () => {
    let x = 7
    const rnd = () => (x = (x * 48271) % 2147483647) / 2147483647
    const cons = Array.from({length: 300}, () => 'ACGT'[Math.floor(rnd() * 4)]).join('')
    const sites = [[20, 90, 150, 210, 260], [40, 110, 170, 230, 280]], seqs = [], truth = []
    for (let i = 0; i < 300; i++) {
        const g = i % 3, s = [...cons], from = i % 5 ? 0 : 100
        for (let p = 0; p < 300; p++) if (rnd() < 0.06) s[p] = 'ACGT'[Math.floor(rnd() * 4)]
        if (g < 2) for (const p of sites[g]) s[p] = {A: 'C', C: 'A', G: 'T', T: 'G'}[cons[p]]
        for (let p = 0; p < from; p++) s[p] = '-'
        seqs.push(s.join('')); truth.push(g)
    }
    const groups = clusterRows(msa(cons, ...seqs))
    assert.equal(groups.length, 3)
    let right = 0
    for (const g of groups) { const n = [0, 0, 0]; g.rows.forEach(r => n[truth[r]]++); right += Math.max(...n) }
    assert.ok(right >= 290, `${right}/300 placed correctly`)
})
test('unstructured alignments are not split', () => {
    let x = 11
    const rnd = () => (x = (x * 48271) % 2147483647) / 2147483647
    const seqs = Array.from({length: 200}, () => Array.from({length: 200}, () => rnd() < 0.15 ? 'ACGT'[Math.floor(rnd() * 4)] : 'A').join(''))
    assert.equal(clusterRows(msa('A'.repeat(200), ...seqs)).length, 1)
})
test('BED', () => {
    const [a, b] = parseBed('track x\nchr\t1\t5\tn\t3\t-\nchr\t0\t100\tm\t0\t+\t0\t100\t255,0,0\t2\t10,20\t0,80\n')
    assert.deepEqual(a, {chr: 'chr', start: 1, end: 5, name: 'n', score: 3, strand: '-'})
    assert.deepEqual(b.exons, [{start: 0, end: 10}, {start: 80, end: 100}]); assert.equal(b.color, 'rgb(255,0,0)')
})
test('SVG context escapes text, nests clips and restores state', () => {
    const c = new SvgContext(10, 10)
    c.save(); c.beginPath(); c.rect(0, 0, 5, 5); c.clip(); c.translate(1, 1); c.fillRect(0, 0, 2, 2); c.restore()
    c.fillText('<a&b>', 1, 1)
    const s = c.toString()
    assert.match(s, /clip-path="url\(#c0\)" d="M1 1h2v2h-2z"/); assert.match(s, /&lt;a&amp;b&gt;/)
    assert.equal(c.clipId, ''); assert.equal(c.tx, 0)
})

test('Groups view: one group is a sentence, not a copy of the depth track', () => {
    const track = (groupBy, m) => new MsaTrack({mode: 'groups', groupBy}, {msa: m})
    const same = msa('ACGTACGTAC', 'ACGTACGTAC', 'ACGTACGTAC')
    for (const [by, text] of [[undefined, /No linked variants found: all 2 seq/], ['variants', /No linked variants/], ['divergence', /same divergence/], ['start', /same part/]]) {
        const t = track(by, same)
        assert.match(t.ungrouped(), text)
        assert.deepEqual(t.legend(), [])
        assert.ok(t.contentHeight() < 40)
    }
    assert.match(track('start', msa('ACGT', 'ACGT')).ungrouped(), /only one sequence/)
    const starts = track('start', msa('ACGTACGTAC', 'ACGTACGTAC', '......GTAC'))
    assert.equal(starts.ungrouped(), '')
    assert.equal(starts.contentHeight(), 2 * 58 + 4)
    assert.equal(starts.legend().length, 3)
})

test('Only the Groups view groups; the other views sort', () => {
    const labels = mode => new MsaTrack({mode}, {msa: msa('ACGTACGTAC', 'ACGTACGTAC', 'ACGTACGTAC')}).controls().map(c => c.label)
    assert.deepEqual(labels('groups'), ['View', 'Group'])
    for (const mode of ['overview', 'differences', 'residues']) {
        assert.ok(!labels(mode).includes('Group') && labels(mode).includes('Sort'), mode)
    }
    const t = new MsaTrack({mode: 'overview', sortBy: 'start', groupBy: 'divergence'}, {msa: msa('ACGTACGTAC', 'ACGTACGTAC', 'ACCTACGTAC')})
    assert.equal(t.groups().length, 1)
    t.mode = 'groups'
    assert.equal(t.groups().length, 2)
})
