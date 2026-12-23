import argparse
import os
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import __version__, search
from .alignment import InputError, read_family
from .page import write_page
from .search import Tool, ToolFailed, ToolMissing

DESCRIPTION = """Make a web page about a transposable element family: its consensus, its alignment, and what
searches of the consensus find. The page is one file that opens in any browser, without a network."""


def parser():
    p = argparse.ArgumentParser(prog="te-report", description=DESCRIPTION)
    p.add_argument("input", help="alignment (Stockholm or aligned FASTA) or one consensus sequence (FASTA), optionally gzipped; - for standard input")
    p.add_argument("-o", "--output", metavar="HTML", help="page to write; - for standard output [the family's name, .html]")
    p.add_argument("--family", metavar="NAME", help="which family of a Stockholm file with several")
    p.add_argument("--threads", type=int, default=min(4, os.cpu_count() or 1), metavar="N", help="threads for each search [%(default)s]")
    p.add_argument("--version", action="version", version=f"te-report {__version__}")
    g = p.add_argument_group("searches", "Tandem repeats and self alignments are always looked for, unless the program is missing.")
    g.add_argument("--families", metavar="FASTA", help="library of TE consensus sequences to compare with, by rmblastn")
    g.add_argument("--proteins", metavar="FILE", help="TE proteins to compare with: FASTA, or BATH models (.bhmm)")
    g.add_argument("--protein-search", choices=["blastx", "bath", "both"], help="program for --proteins [bath for a .bhmm file, else blastx if installed]. "
                   "BATH follows proteins through frameshifts, but is slow with large FASTA files; "
                   "with both, blastx picks the proteins and BATH aligns only those")
    g.add_argument("--no-search", action="store_true", help="only show the consensus and alignment")
    g = p.add_argument_group("annotations")
    g.add_argument("--bed", metavar="FILE", action="append", default=[], help="show features of the consensus from a BED file; may be repeated")
    g = p.add_argument_group("programs", "Looked for on the PATH unless given here.")
    g.add_argument("--rmblastn", metavar="PATH", help="rmblastn, 3.2.0 or higher")
    g.add_argument("--ultra", metavar="PATH", help="ultra (from ultra-rs), 0.5.0 or higher")
    g.add_argument("--blastx", metavar="PATH", help="NCBI blastx")
    g.add_argument("--bathsearch", metavar="PATH", help="bathsearch, 2.0 or higher")
    return p


def protein_tool(args):
    models = Path(args.proteins).suffix == ".bhmm"
    choice = args.protein_search or ("bath" if models or (args.bathsearch and not args.blastx) else None)
    if models and choice in ("blastx", "both"):
        raise InputError("blastx needs protein sequences, not BATH models")
    if choice == "both":
        return search.blastx_then_bath, (Tool("blastx", args.blastx, ("-version",)), Tool("bathsearch", args.bathsearch, ("-h",), search.BATH))
    if choice != "bath":
        try:
            return search.blastx, Tool("blastx", args.blastx, ("-version",))
        except ToolMissing:
            if choice:
                raise
    try:
        return search.bathsearch, Tool("bathsearch", args.bathsearch, ("-h",), search.BATH)
    except ToolMissing as e:
        raise e if choice else ToolMissing("neither blastx nor bathsearch 2.0 is on the PATH") from None


def analyse(args, family, tmp):
    """Run the searches side by side. A missing program is noted on the page; one that fails is an error."""
    query = Path(tmp) / "consensus.fa"
    query.write_text(f">consensus\n{family.consensus}\n")
    n = args.threads

    def rmblastn():
        return Tool("rmblastn", args.rmblastn, minimum=search.RMBLASTN)

    def repeats():
        tool = Tool("ultra", args.ultra, minimum=search.ULTRA)
        return tool, search.tandem_repeats(tool, query, n)

    def selves():
        tool = rmblastn()
        return tool, search.self_alignments(tool, query, n)

    def relatives():
        tool = rmblastn()
        return tool, search.related_families(tool, query, args.families, family.names, n, len(family.consensus))

    def proteins():
        find, tool = protein_tool(args)
        folder = Path(tmp) / "proteins"
        folder.mkdir()
        return tool, find(tool, query, args.proteins, folder, n)

    jobs = [("Tandem Repeats (ULTRA)", "tandemRepeats", "annotation", "repeat", None, repeats),
            ("Self Alignments", "selfAlignments", "selfpair", "alignment", "itself", selves)]
    if args.families:
        jobs.append(("Related Families", "relationships", "chain", "alignment", Path(args.families).name, relatives))
    if args.proteins:
        jobs.append(("TE Protein Homology", "proteins", "protein", "alignment", Path(args.proteins).name, proteins))

    def work(job):
        title, key, track, unit, against, find = job
        result = {"title": title, "key": key, "track": track, "unit": unit, "against": against, "tool": None, "records": [], "note": None}
        try:
            tool, result["records"] = find()
            result["tool"] = " and ".join(map(str, tool)) if isinstance(tool, tuple) else str(tool)
        except ToolMissing as e:
            result["note"] = f"Not done: {e}"
        return result

    with ThreadPoolExecutor(len(jobs)) as pool:
        return list(pool.map(work, jobs))


def read_bed(path):
    text = Path(path).read_text()
    if not any(len(line.split()) >= 3 and line.split()[1].isdigit() for line in text.split("\n")):
        raise InputError(f"{path} has no BED features")
    return {"name": Path(path).stem, "text": text}


def main(argv=None):
    args = parser().parse_args(argv)
    say = lambda text: print(text, file=sys.stderr)
    try:
        if args.threads < 1:
            raise InputError("--threads must be at least 1")
        for path in filter(None, (args.families, args.proteins)):
            if not Path(path).is_file():
                raise InputError(f"There is no file {path}")
            if path.endswith(".gz"):
                raise InputError(f"{path} is compressed; the search programs need it unpacked")
        family = read_family(args.input, args.family)
        beds = [read_bed(b) for b in args.bed]
        analyses = []
        if not args.no_search:
            with tempfile.TemporaryDirectory(prefix="te-report-") as tmp:
                analyses = analyse(args, family, tmp)
        for a in analyses:
            found = f"{len(a['records']):,} found by {a['tool']}"
            say(f"{a['title']}: {a['note'] or found}")
        page = write_page(family, analyses, beds, __version__)
        if args.output == "-":
            sys.stdout.write(page)
            return 0
        output = args.output or "".join(c if c.isalnum() or c in "-_." else "_" for c in family.name) + ".html"
        Path(output).write_text(page, encoding="utf-8")
        say(f"Wrote {output}")
        return 0
    except (InputError, ToolFailed, OSError) as e:
        say(f"te-report: {e}")
        return 1
