/**
 * Tracks from the Dfam API's records: the `coding_seqs` of GET /families/{id}, and the results of
 * POST /families/{id}/tandem_repeats, /self_alignments, /dfam_relationships and /protein_alignments.
 * Any of them may be missing or empty.
 * The API's positions are 1-based and closed; tracks use 0-based, half-open ones.
 */
export function dfamTracks({codingSequences, tandemRepeats, selfAlignments, relationships, proteins} = {}) {
    const zero = (f, ...keys) => ({...f, ...Object.fromEntries(['start', ...keys].map(k => [k, f[k] - 1]))})
    return [
        {type: 'coding', name: 'Coding Sequences (curated)', features: codingSequences?.map(codingFeature).filter(Boolean)},
        // ULTRA calls every repeat '+', which says nothing, so the strand is left out
        {type: 'annotation', name: 'Tandem Repeats (ULTRA)', features: tandemRepeats?.map(({strand, ...f}) => zero(f))},
        {type: 'selfpair', name: 'Self Alignments', features: selfAlignments?.map(f => zero(f, 'pstart', 'sstart'))},
        {
            type: 'chain', name: 'Dfam Relationships',
            // A chain's own ostart is 1-based; its components' are 0-based
            features: relationships?.map(({seq, oseq, cigar, ...f}) => ({
                ...zero(f), components: [{start: f.start - 1, end: f.end, ostart: f.ostart - 1, oend: f.oend, seq, oseq, cigar}]
            }))
        },
        {
            type: 'protein', name: 'TE Protein Homology',
            features: proteins?.map(proteinFeature)
        }
    ].filter(t => t.features?.length)
}

/** An alignment that crosses frameshifts has `exon_starts` and `exon_ends`, its parts in one frame, and `shifts` where they meet. */
function proteinFeature({exon_starts: starts, exon_ends: ends, shifts, ...f}) {
    const parts = starts?.length ? starts.map((s, i) => [s, ends[i]]) : [[f.start, f.end]]
    return {
        ...f, start: f.start - 1, oChromStart: f.oChromStart - 1, strand: f.oStrand, ...(shifts?.length ? {shifts: shifts.map(p => p - 1)} : {}),
        exons: parts.map(([a, b]) => ({start: a - 1, end: b, cdStart: a - 1, cdEnd: b}))
    }
}

/** On the reverse strand the API gives start > end. Its exons are in the order they are translated. */
function codingFeature(c) {
    const paired = c.exon_starts?.length && c.exon_starts.length === c.exon_ends?.length
    const spans = paired ? c.exon_starts.map((s, i) => [s, c.exon_ends[i]]) : [[c.start, c.end]]
    if (!spans.flat().every(Number.isInteger)) return
    const exons = spans.map(([a, b]) => ({start: Math.min(a, b) - 1, end: Math.max(a, b)}))
    return {
        name: c.product, strand: c.reverse ? '-' : '+', exons,
        start: Math.min(...exons.map(e => e.start)), end: Math.max(...exons.map(e => e.end)),
        oSequence: (c.translation || '').replace(/\s+/g, '').replace(/\*$/, ''),
        info: {
            Type: c.protein_type, Description: c.description, Identity: c.percent_identity != null ? `${c.percent_identity}%` : null,
            Frameshifts: c.frameshifts || null, 'Stop codons': c.stop_codons || null, Reference: c.external_reference
        }
    }
}
