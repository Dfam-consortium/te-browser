# TE browser

A browser for transposable element families. The horizontal axis is the family consensus; the seed alignment and annotation tracks are drawn against it. Plain JavaScript modules, no runtime dependencies. Successor to `dfam_igv.js`.

**Status: prototype.** The options below may change.

## Try it

    npm start            # then open http://localhost:8080

or build a single file that opens without a server: `npm install && npm run build`, then open `dist/demo.html`.

## Use it

```js
import {createBrowser} from './src/index.js'

const browser = await createBrowser(document.getElementById('view'), {
    alignment: {url: 'AluY.smsac'},                 // or {file}, {text}, {bytes, name}
    tracks: [
        {type: 'annotation', name: 'Repeats', url: 'repeats.bed'},
        {type: 'chain', name: 'TE DNA Homology', features: [...]},
        {type: 'selfpair', name: 'Self Alignments', features: [...]},
        {type: 'annotation', name: 'TE Protein Homology', features: [...]}
    ]
})
```

Track objects written for `dfam_igv.js` (`annotation`, `chain`, `selfpair` with inline `features`) work unchanged.

| Option | Meaning |
|---|---|
| `alignment` | Stockholm, aligned FASTA or CoMSA, optionally gzipped. `family` picks one by ID or accession; `format` overrides detection |
| `consensus` | A sequence, when there is no alignment |
| `msa` | Initial alignment settings: `mode`, `groupBy`, `sortBy`, `colorBy`, `rowHeight`, `smooth`, `pack`, `inView`, `height` |
| `insertions` | Show insertion columns present in at least this share of sequences (0 to 1) |
| `crosshair` | `true` to start with the crosshair on; the Crosshair button switches it |
| `openFiles` | `false` hides "Open…" and turns off drag and drop |

`dfamTracks({codingSequences, tandemRepeats, selfAlignments, relationships, proteins})` turns records from the Dfam API into tracks.

To use it from another project:

    npm install github:Dfam-consortium/te-browser#v0.1.3

(npm 12 and later fetch packages from git only if you allow it: add `--allow-git=root`, or `allow-git=root` in the project's `.npmrc`)

then import from `te-browser/core`, or from `te-browser` to include the CoMSA format. Without a package manager, copy `dist/te-browser-core.js` from a build: it is the core in one file.

Methods: `setRange(from, to)`, `range`, `zoom(factor)`, `addTrack(config)`, `removeTrack(track)`, `moveTrack(track, before)`, `setHidden(track, hidden)`, `toSVG({full})`, `toPNG({full, scale})`, `openFiles(files)`, `destroy()`.

## Alignment views

| View | Shows |
|---|---|
| Overview | Every sequence at once, shaded by difference from the consensus |
| Groups | One profile per group of sequences: linked variants, divergence, or 5′ start. When every sequence falls in one group, a sentence says so. The other views have rows to sort instead, by linked variants among others |
| Differences | One row per sequence with only the changes marked |
| Residues | Bases |
| Fragments | Each copy placed by its start and end on the consensus |

Divergence is mismatches over aligned bases, leaving out C to T and G to A at consensus CpG sites. "Linked variants" is a display ordering, not a subfamily call.

## Self alignments

The `selfpair` track takes pairwise alignments of the consensus to itself: `{pstart, pend, sstart, send, strand, identity?}`, 0-based half-open. The cartoon view works out the structure behind them (`src/repeats.js`): tandem arrays, repeats with two or more copies and their directions, terminal repeats, and palindromes. Unit lengths are estimates, measured from the consensus. A forward record whose two halves are the same interval is read as a whole tandem array, which is how the Dfam API's `self_alignments` endpoint reports three or more units by default. Ask it for `?collapse=false` to get every pair; that gives better structures. The API's positions are 1-based, so subtract 1 from `start`, `pstart` and `sstart`. The dot plot view draws the alignments themselves.

## Alignments to other families

The `chain` track shows which parts of the consensus align to related families. All the pieces of one family are in the same block of rows, with a band behind them if there are several. "Top hits" picks the families with a hit that no better one mostly covers, and shows all the pieces of those families.

The drawing follows the RepeatMasker track of the UCSC Genome Browser. The numbers above a box are the positions of its edges in the other family. Raised dashed lines are bases of the other family that are not aligned. A plain line is to scale and an outer one ends in a bar. A line with a number is not to scale: an outer one ends in an arrow, and between two pieces the number is above the line.

Pieces are joined only if they are a simple insertion or deletion apart, or about the same distance apart in both sequences (`src/chain.js`). A peak between them means that the consensus has extra sequence there. Pieces that overlap by more than 10 bp, or are in another order, are left separate. "Join fragments" in the options, or `join: false`, turns joining off. Features with several `components` are drawn as supplied.

## Coding sequences

The `coding` track shows curated coding sequences, given the `coding_seqs` of a family from the Dfam API. It looks like the protein homology track, in a colour of its own. Stored proteins may have been read through frameshifts, so when a protein does not fit its bases three at a time it is aligned to them (`src/translate.js`). Frameshifts found that way are marked.

## Arranging tracks

Drag a track by the dots at the left of its title to reorder it, or focus the dots and press the up and down arrow keys. The ruler stays at the top. The × hides a track; the Tracks menu brings it back. Saved images have the same order and leave out hidden tracks. Any track config takes `hidden: true`.

## Track height

A track is as tall as its content. Drag the handle at its bottom edge up to make it a scrolling window, and back down to fit again; The arrows button beside the × (or a double-click on the handle) switches between the two. Saved images show what is on the page, or everything if you tick "Include rows scrolled out of view". A seed alignment taller than 1,200 pixels starts as a window, and no track grows beyond 8,000. Overview, Fragments and the dot plot are plots that always show everything, so there the handle changes the size of the plot. `height` in a track config sets the starting height.

## Mouse and keys

Drag to pan, drag on the ruler to zoom to a range, double-click to zoom in (Shift: out), Ctrl+wheel to zoom, Shift+wheel to pan. Point at a sequence or feature for details, or click it to keep them open and copy (in the overview, click only). Right-click the alignment to sort by the base there. Arrow keys, `+`, `-` and `0` also work. Drop a file on the browser to open it.

## Extend it

`registerTrack(type, class)` adds a track. Subclass `Track` (see `src/tracks/track.js`) and draw with ordinary canvas calls; PNG and SVG export then work without extra code. `registerAlignmentFormat({name, test, open})` adds a file format (see `src/formats/load.js`).

## Licence

CC0, except `comsa/comsa.wasm`, the optional CoMSA decoder, which is GPL-3.0. `comsa/README.md` explains how to leave it out. `dist/comsa.wasm` and `dist/demo.html` contain that decoder.

Demo alignments are from [Dfam](https://dfam.org).
