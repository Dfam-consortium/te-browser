# te-report

Makes a web page about a transposable element family from the command line: its consensus, its alignment, and what searches of the consensus find, in the TE browser. The page is one file. It opens in any browser, needs no server or network, and can be sent by email.

    pip install "git+https://github.com/Dfam-consortium/te-browser.git#subdirectory=python"

    te-report family.stk
    te-report consensus.fa -o report.html --families dfam.fa --proteins RepeatPeps.lib

It needs Python 3.8 or higher and nothing else to show an alignment. Without installing, run `python3 -m te_report` in this folder.

## Input

An alignment in Stockholm or aligned FASTA format, or a FASTA file with one consensus sequence. Any of them may be gzipped. Choose from a Stockholm file with several families with `--family NAME`. The consensus of an alignment is found as in the viewer: from the RF line, or else by majority.

## Searches

| Track | Option | Program |
|---|---|---|
| Tandem repeats | always | [`ultra`](https://github.com/TravisWheelerLab/ultra-rs), 0.5.0 or higher |
| Self alignments | always | `rmblastn`, 3.2.0 or higher |
| Related families | `--families FASTA` | `rmblastn`, 3.2.0 or higher |
| Protein homology | `--proteins FILE` | NCBI `blastx`, or [`bathsearch`](https://github.com/TravisWheelerLab/BATH), 2.0 or higher |

Programs are looked for on the `PATH`, or give their places with `--rmblastn`, `--ultra`, `--blastx` and `--bathsearch`. When one is missing or too old, its track is left out and the page says why. When one fails, no page is written. `--no-search` skips them all. The settings are those of the Dfam website.

**blastx or BATH?** Both translate the consensus themselves. BATH can follow a protein through frameshifts, which the page marks, where blastx gives separate pieces. But it needs a model of every protein, and both making and loading them take long for thousands of proteins. Without `--protein-search`, blastx is used if it is installed.

For a large library, let blastx pick the proteins and BATH align only those:

    te-report consensus.fa --proteins proteins.fa --protein-search both

A protein that only BATH would find is then missed. To search with BATH alone, you can make the models once and give that file:

    bathbuild --fs proteins.bhmm proteins.fa
    te-report consensus.fa --proteins proteins.bhmm

This saves making them each time, but not loading them: we estimate 17 minutes for each search of a library of 18,000 proteins, against 2 to 7 seconds with `both` and 8 threads. More threads do not help there, as they do when `te-report` makes the models itself. The file takes about 400 times the space of the proteins.

`--bed FILE` adds your own features of the consensus.

## Development

    python3 -m unittest discover -s tests

`te_report/viewer.js` is built from `../src` by `npm run build`. Commit it after changing the viewer; `npm test` checks that it is up to date. `te_report/comparison.matrix` is the scoring matrix of the same name in RepeatModeler.
