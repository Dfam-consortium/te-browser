"""
The analyses. Each returns records like those of the Dfam API (positions 1-based and closed), and uses the
settings of the API, so that a report shows what the Dfam website would.
"""
import os
import re
import shutil
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

MATRIX = Path(__file__).with_name("comparison.matrix")
# Lowest versions that will do
RMBLASTN, ULTRA, BATH = (3, 2, 0), (0, 5, 0), (2, 0, 0)
RMBLAST_ARGS = ("--gapopen 20 --gapextend 5 --complexity-adjust --mask-level 101 --xdrop-ungap 400 "
                "--xdrop-gap-final 200 --xdrop-gap 100 --min-raw-gapped-score 200 --dust no").split()
RMBLAST_FIELDS = "6 score qstart qend sstrand sseqid sstart send slen qseq sseq"
MAX_FAMILIES = 300


class ToolMissing(Exception):
    """A program is not installed, or too old. The analysis is skipped."""


class ToolFailed(Exception):
    """A program did not work."""


def run(args):
    args = [str(a) for a in args]
    try:
        p = subprocess.run(args, capture_output=True, text=True)
    except OSError as e:
        raise ToolFailed(f"{args[0]}: {e.strerror}") from None
    if p.returncode:
        lines = (p.stderr.strip() or p.stdout.strip() or "no message").split("\n")
        raise ToolFailed(f"{Path(args[0]).name} stopped with status {p.returncode}: " + "\n".join(lines[-8:]))
    return p.stdout


class Tool:
    """A program, found on the PATH or at the place given, with its version checked."""

    def __init__(self, name, path=None, version_args=("--version",), minimum=None):
        self.name = name
        found = shutil.which(str(path) if path else name)
        if path and not found:
            raise ToolFailed(f"{path} is not a program")
        if not found:
            raise ToolMissing(f"{name} is not on the PATH")
        self.path = found
        p = subprocess.run([found, *version_args], capture_output=True, text=True)
        m = re.search(r"\b(\d+)\.(\d+)(?:\.(\d+))?", p.stdout)
        self.version = m[0] if m else ""
        need = minimum and ".".join(map(str, minimum))
        # The first ULTRA (1.x, in C++) and early versions of ultra-rs do not know --version
        if minimum and (not m or tuple(int(x or 0) for x in m.groups()) < minimum):
            error = ToolFailed if path else ToolMissing
            raise error(f"{name} {need} or higher is needed, but {found} is {self.version or 'older, or a different program'}")

    def __str__(self):
        return f"{self.name} {self.version}".strip()


def limit_depth(records, most=10):
    """Leave out records that would cover any position more than `most` times. The first ones win."""
    depth, kept = defaultdict(int), []
    for r in records:
        span = range(r["start"], r["end"] + 1)
        if all(depth[p] < most for p in span):
            for p in span:
                depth[p] += 1
            kept.append(r)
    return kept


# ---- Tandem repeats -----------------------------------------------------------------------------

def tandem_repeats(ultra, query, threads=1):
    out = run([ultra.path, "--tsv", "--hs", "-t", threads, query])
    return limit_depth(parse_ultra(out))


def parse_ultra(text):
    records = []
    for line in text.split("\n"):
        f = line.split("\t")
        if len(f) >= 6 and f[1].isdigit():
            records.append({"start": int(f[1]) + 1, "end": int(f[2]), "name": f[5], "score": round(float(f[4]), 1), "strand": "+"})
    return records


# ---- DNA alignments -----------------------------------------------------------------------------

def rmblastn(tool, query, db, threads=1, word=7):
    out = run([tool.path, "--db", db, "--query", query, *RMBLAST_ARGS, "--word-size", word, "--matrix", MATRIX, "--num-threads", threads, "--outfmt", RMBLAST_FIELDS])
    return parse_rmblast(out)


def parse_rmblast(text):
    hits = []
    for line in filter(None, text.split("\n")):
        score, qstart, qend, strand, name, sstart, send, size, qseq, sseq = line.split("\t")
        q, s = sorted((int(qstart), int(qend))), sorted((int(sstart), int(send)))
        hits.append({"score": float(score), "start": q[0], "end": q[1], "strand": "-" if strand == "minus" else "+",
                     "name": name, "ostart": s[0], "oend": s[1], "osize": int(size), "qseq": qseq, "sseq": sseq})
    return hits


def self_alignments(tool, query, threads=1):
    """Every alignment of the consensus to another part of itself, once"""
    records = {}
    for h in rmblastn(tool, query, query, threads):
        a, b = (h["start"], h["end"]), (h["ostart"], h["oend"])
        if a == b and h["strand"] == "+":
            continue
        a, b = sorted((a, b))
        records.setdefault((a, b, h["strand"]), {
            "start": a[0], "end": max(a[1], b[1]), "pstart": a[0], "pend": a[1], "sstart": b[0], "send": b[1],
            "strand": h["strand"], "score": h["score"], "identity": identity(h["qseq"], h["sseq"])})
    return sorted(records.values(), key=lambda r: -r["score"])


def word_size(length):
    """For a consensus of this length. Longer words save time, and cost long families few hits."""
    return 7 if length < 5000 else 8 if length < 10000 else 9 if length < 25000 else 11


def related_families(tool, query, library, own_names=(), threads=1, length=0):
    hits = [h for h in rmblastn(tool, query, library, threads, word_size(length)) if h["name"].split("#")[0] not in own_names]
    hits.sort(key=lambda h: -h["score"])
    best = set(list(dict.fromkeys(h["name"] for h in hits))[:MAX_FAMILIES])
    return [{**{k: h[k] for k in ("start", "end", "name", "score", "strand", "ostart", "oend", "osize")},
             "seq": h["sseq"].replace("-", ""), "oseq": h["qseq"].replace("-", ""), "cigar": cigar(h["qseq"], h["sseq"])}
            for h in limit_depth([h for h in hits if h["name"] in best], 100)]


def identity(a, b):
    pairs = [(x, y) for x, y in zip(a.upper(), b.upper()) if x != "-" and y != "-"]
    return round(100 * sum(x == y for x, y in pairs) / len(pairs), 1) if pairs else 0


def cigar(ref, other):
    """I: bases only in `other`. D: bases only in `ref`."""
    ops = "".join("I" if r == "-" else "D" if o == "-" else "M" for r, o in zip(ref, other))
    return "".join(f"{len(m[0])}{m[1]}" for m in re.finditer(r"(.)\1*", ops))


# ---- Proteins -----------------------------------------------------------------------------------

def blastx(tool, query, proteins, tmp, threads=1):
    return limit_depth(blastx_hits(tool, query, proteins, tmp, threads))


def blastx_hits(tool, query, proteins, tmp, threads, *, evalue="0.001", most=500):
    db = Path(proteins)
    if not any(Path(f"{db}{x}").exists() for x in (".pin", ".pal", ".00.pin")):
        beside = Path(tool.path).with_name("makeblastdb")
        maker = str(beside) if beside.exists() else shutil.which("makeblastdb")
        if not maker:
            raise ToolMissing(f"makeblastdb is needed, because {db.name} is not formatted for BLAST")
        source, db = db, Path(tmp) / "proteins"
        with open(source) as f:
            p = subprocess.run([maker, "-dbtype", "prot", "-title", "proteins", "-out", str(db)], stdin=f, capture_output=True, text=True)
        if p.returncode:
            raise ToolFailed(f"makeblastdb could not read {source.name}: {p.stderr.strip()}")
    out = run([tool.path, "-db", f'"{db}"', "-query", query, "-word_size", 2, "-evalue", evalue, "-max_target_seqs", most, "-num_threads", threads,
               "-outfmt", "6 evalue qstart qend sseqid sstart send slen sseq qseq"])
    return parse_blastx(out)


def parse_blastx(text):
    records = []
    for line in filter(None, text.split("\n")):
        evalue, qstart, qend, name, sstart, send, size, sseq, qseq = line.split("\t")
        a, b = int(qstart), int(qend)       # a > b on the reverse strand
        records.append({
            "start": min(a, b), "end": max(a, b), "name": name, "score": float(evalue), "oStrand": "+" if a <= b else "-",
            "oChromStart": int(sstart), "oChromEnd": int(send), "oChromSize": int(size),
            # One letter for each codon: residues without one are left out
            "oSequence": "".join(s for s, q in zip(sseq, qseq) if q != "-")})
    return records


def bathsearch(tool, query, proteins, tmp, threads=1):
    """BATH translates the DNA itself, and can follow a protein through frameshifts."""
    if Path(proteins).suffix == ".bhmm":
        try:
            table = bath_table(tool, query, proteins, Path(tmp) / "bath.tbl", threads)
        except ToolFailed as e:
            name = Path(proteins).name
            raise ToolFailed(f"{e}\nIf {name} was built without frameshift statistics, add them with: bathconvert --fs new.bhmm {name}") from None
        return limit_depth(parse_bath(table, model_residues(proteins, bath_names(table))))

    builder = Path(tool.path).with_name("bathbuild")
    if not builder.exists():
        raise ToolMissing(f"bathbuild is needed, because {Path(proteins).name} is not a BATH model file")

    # The threads of BATH share out DNA sequences, and here is only one. So share out the proteins instead
    def part(i, group):
        fasta, models = Path(tmp) / f"part{i}.fa", Path(tmp) / f"part{i}.bhmm"
        fasta.write_text("".join(f">{name}\n{residues}\n" for name, residues in group))
        run([builder, "--fs", "--cpu", 1, models, fasta])
        return bath_table(tool, query, models, Path(tmp) / f"part{i}.tbl")

    # BATH leaves out stop codons (*), which would move the residues after them
    residues = {name: re.sub("[^A-Za-z]", "X", s.rstrip("*")) for name, s in read_proteins(proteins).items()}
    residues = {name: s for name, s in residues.items() if s}
    groups = share_out(residues, threads)
    if not groups:
        raise ToolFailed(f"There are no proteins in {Path(proteins).name}")
    with ThreadPoolExecutor(len(groups)) as pool:
        table = "".join(pool.map(part, range(len(groups)), groups))
    return limit_depth(parse_bath(table, residues))


def bath_table(tool, query, models, table, threads=1):
    run([tool.path, "--fs", "--cpu", threads, "-E", "0.001", "--cigar", "--noali", "--tblout", table, "-o", os.devnull, models, query])
    return Path(table).read_text()


def read_proteins(path, names=None):
    """{name: residues} of a FASTA file, or only of the proteins with these names. The first of a name wins."""
    found, letters = {}, None
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                name = (line[1:].split() or [""])[0]
                letters = found.setdefault(name, []) if name not in found and (names is None or name in names) else None
            elif letters is not None:
                letters.append("".join(line.split()))
    return {name: "".join(letters) for name, letters in found.items()}


def share_out(proteins, most):
    """At most this many groups of (name, residues), of about the same total length"""
    groups = [[0, []] for _ in range(min(most, len(proteins)))]
    for item in sorted(proteins.items(), key=lambda p: -len(p[1])):
        least = min(groups, key=lambda g: g[0])
        least[0] += len(item[1])
        least[1].append(item)
    return [g[1] for g in groups]


def model_residues(path, names):
    """{name: residues} of these models in a BATH model file: the consensus letter on the line of each position"""
    found, letters = {}, None
    with open(path) as f:
        for line in f:
            if line.startswith("NAME "):
                name = line.split()[1]
                letters = found.setdefault(name, []) if name in names else None
            elif letters is not None:
                c = line.split()
                if len(c) == 26 and c[0].isdigit():     # position, 20 scores, MAP, CONS, RF, MM, CS
                    letters.append(c[22])
    return {name: "".join(letters) for name, letters in found.items()}


def blastx_then_bath(tools, query, proteins, tmp, threads=1):
    """
    blastx picks the proteins, and BATH aligns only those, so that it need not build a model of every one.
    The pick is wide: weak hits count too, and a well covered part of the consensus cannot crowd out another.
    """
    first, second = tools
    hits = sorted(blastx_hits(first, query, proteins, tmp, threads, evalue="10", most=5000), key=lambda r: r["score"])
    names = {h["name"] for h in limit_depth(hits, 30)}
    if not names:
        return []
    proteins_found = read_proteins(proteins, names)
    if len(proteins_found) < len(names):
        raise ToolFailed(f"{Path(proteins).name} does not have all the proteins that blastx found. Is its BLAST database out of date?")
    picked = Path(tmp) / "picked.fa"
    picked.write_text("".join(f">{name}\n{residues}\n" for name, residues in proteins_found.items()))
    return bathsearch(second, query, picked, tmp, threads)


def _bath_rows(table):
    return [line.split() for line in table.split("\n") if line.strip() and not line.startswith("#")]


def bath_names(table):
    return {f[3] for f in _bath_rows(table)}


def parse_bath(table, proteins):
    """`proteins` is {name: residues}. A model made from one protein has one position for each residue."""
    records = []
    for f in sorted(_bath_rows(table), key=lambda f: (float(f[11]), -float(f[12]))):     # E-value, then score
        name, size, hfrom, hto, afrom, ato = f[3], int(f[5]), int(f[6]), int(f[7]), int(f[9]), int(f[10])
        if len(proteins.get(name, "")) != size:
            raise ToolFailed(f"The BATH model of {name} does not have the length of the protein")
        parts, sequence = place_codons(f[17], proteins[name][hfrom - 1:hto].upper(), afrom, ato)
        if not parts:
            continue
        r = {"start": min(afrom, ato), "end": max(afrom, ato), "name": name, "score": float(f[11]), "oStrand": "+" if afrom <= ato else "-",
             "oChromStart": hfrom, "oChromEnd": hto, "oChromSize": size, "oSequence": sequence}
        if len(parts) > 1:
            r["exon_starts"], r["exon_ends"] = [min(p) for p in parts], [max(p) for p in parts]
            r["shifts"] = [p[0] for p in parts[1:]]
            r["start"], r["end"] = min(r["exon_starts"]), max(r["exon_ends"])
        records.append(r)
    return records


def place_codons(cigar_text, residues, first, last):
    """
    Follow an alignment of a protein to DNA. All lengths are in bases: M is aligned, D or B only in the
    protein, I or F only in the DNA. Returns the stretches in one reading frame as (first base, last base),
    and one letter for each of their codons. A codon with too many or too few bases belongs to no stretch.
    """
    step, at, i = 1 if last >= first else -1, first, 0
    codons = [[] for _ in residues]
    for n, op in re.findall(r"(\d+)([A-Z])", cigar_text):
        n = int(n)
        if op == "M":
            for k in range(n):
                codons[(i + k) // 3].append(at + k * step)
            i, at = i + n, at + n * step
        elif op in "DB":
            i += n
        elif op in "IF":
            at += n * step
        else:
            raise ToolFailed(f"Unknown operation {op} in a BATH alignment")
    if at != last + step or i != 3 * len(residues):
        raise ToolFailed("A BATH alignment does not add up")
    whole = [(c, aa) for c, aa in zip(codons, residues) if len(c) == 3 and c[2] - c[0] == 2 * step]
    parts, sequence = [], []
    for codon, aa in whole:
        if parts:
            gap = (codon[0] - parts[-1][1]) * step - 1
            if gap % 3 == 0:
                sequence.append("-" * (gap // 3))
            else:
                parts.append([codon[0], codon[0]])
        else:
            parts.append([codon[0], codon[0]])
        parts[-1][1] = codon[2]
        sequence.append(aa)
    return [tuple(p) for p in parts], "".join(sequence)
