/**
 * Tracks from the Dfam API's records (POST /families/{id}/tandem_repeats, /self_alignments,
 * /dfam_relationships, /protein_alignments). Any of them may be missing or empty.
 * The API's positions are 1-based and closed; tracks use 0-based, half-open ones.
 */
export function dfamTracks({tandemRepeats, selfAlignments, relationships, proteins} = {}) {
    const zero = (f, ...keys) => ({...f, ...Object.fromEntries(['start', ...keys].map(k => [k, f[k] - 1]))})
    return [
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
            features: proteins?.map(f => ({...zero(f, 'oChromStart'), strand: f.oStrand, exons: [{start: f.start - 1, end: f.end, cdStart: f.start - 1, cdEnd: f.end}]}))
        }
    ].filter(t => t.features?.length)
}
