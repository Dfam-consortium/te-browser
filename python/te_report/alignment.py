"""Input: an alignment (Stockholm or aligned FASTA) or a single consensus sequence."""
import gzip
import re
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

GAPS = "-._~"


class InputError(Exception):
    pass


@dataclass
class Family:
    name: str
    consensus: str
    consensus_source: str
    accession: str = ""
    description: str = ""
    sequences: int = 0
    text: str = ""          # the alignment, as the viewer will read it; empty for a consensus alone

    @property
    def names(self):
        """Names this family may have in a library"""
        return {n for n in (self.name.split("#")[0], self.accession, self.accession.split(".")[0]) if n}


def read_family(path, family=None):
    data = sys.stdin.buffer.read() if path == "-" else Path(path).read_bytes()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    try:
        text = data.decode("utf-8-sig").replace("\r\n", "\n").lstrip()
    except UnicodeDecodeError:
        raise InputError(f"{path} is not a text file. Stockholm and FASTA can be read, but not CoMSA.") from None
    stem = "consensus" if path == "-" else re.sub(r"\.[^.]*$", "", re.sub(r"\.gz$", "", Path(path).name)) or "consensus"
    if text.startswith("# STOCKHOLM"):
        return _stockholm(text, stem, family)
    if text.startswith(">"):
        if family:
            raise InputError("--family is for Stockholm files with several families")
        return _fasta(text, stem)
    raise InputError(f"{path} is neither Stockholm nor FASTA")


def _stockholm(text, stem, wanted):
    blocks = [b.strip("\n") for b in re.split(r"^//.*$", text, flags=re.M)]
    entries = [e for e in map(_stockholm_entry, blocks) if e["rows"]]
    if not entries:
        raise InputError("There is no alignment in this Stockholm file")
    if wanted:
        entries = [e for e in entries if wanted in (e["ID"], e["AC"], e["AC"].split(".")[0])]
        if not entries:
            raise InputError(f"There is no family {wanted} in this file")
    elif len(entries) > 1:
        names = [e["ID"] or e["AC"] or "(no name)" for e in entries]
        more = f" and {len(names) - 5} more" if len(names) > 5 else ""
        raise InputError(f"This file has {len(entries)} families. Choose one with --family: {', '.join(names[:5])}{more}")
    e = entries[0]
    rows = ["".join(parts) for parts in e["rows"].values()]
    consensus, source = call_consensus(rows, e["RF"])
    body = e["block"] if e["block"].startswith("# STOCKHOLM") else "# STOCKHOLM 1.0\n" + e["block"]
    return Family(e["ID"] or e["AC"] or stem, consensus, source, e["AC"], e["DE"], len(rows), body + "\n//\n")


def _stockholm_entry(block):
    e = {"ID": "", "AC": "", "DE": "", "RF": "", "rows": {}, "block": block.lstrip("\n")}
    for line in block.split("\n"):
        if line.startswith("#"):
            m = re.match(r"#=(GF|GC)\s+(\S+)\s+(.*)$", line)
            if m and m[1] == "GF" and m[2] in ("ID", "AC", "DE"):
                e[m[2]] = m[3].strip()
            elif m and m[1] == "GC" and m[2] == "RF":
                e["RF"] += m[3].strip()
        else:
            m = re.match(r"(\S+)\s+(\S+)\s*$", line)
            if m:
                e["rows"].setdefault(m[1], []).append(m[2])
    return e


def _fasta(text, stem):
    records = []
    for line in text.split("\n"):
        if line.startswith(">"):
            name, _, description = line[1:].strip().partition(" ")
            records.append([name, description.strip(), []])
        else:
            records[-1][2].append("".join(line.split()))
    records = [(n, d, "".join(s)) for n, d, s in records]
    if len(records) == 1:
        name, description, seq = records[0]
        consensus = _clean("".join(c for c in seq if c not in GAPS))
        if not consensus:
            raise InputError("The sequence is empty")
        return Family(name or stem, consensus, "as given", description=description)
    if len({len(s) for _, _, s in records}) > 1:
        raise InputError("The sequences in this FASTA file have different lengths, so they are not an alignment. "
                         "Give an alignment, or one consensus sequence.")
    # The viewer takes a record with one of these names as the consensus, not as a member
    i = next((i for i, r in enumerate(records) if re.fullmatch("consensus|rf|ref", r[0], re.I)), None)
    rf = records.pop(i)[2] if i is not None else ""
    consensus, source = call_consensus([s for _, _, s in records], rf)
    return Family(stem, consensus, source, sequences=len(records), text=text)


def _clean(seq):
    seq = seq.upper().replace("U", "T")
    bad = sorted(set(seq) - set("ACGTRYSWKMBDHVNX"))
    if bad:
        raise InputError(f"The consensus has characters that are not DNA: {' '.join(bad)}")
    return seq


def call_consensus(rows, rf=""):
    """
    The consensus of an alignment, by the same rules as the viewer (src/msa.js): spelled by the RF line, or
    the majority base of the columns it marks, or without one, of those filled in half the sequences spanning them.
    """
    n = len(rows[0])
    if any(len(r) != n for r in rows) or (rf and len(rf) != n):
        raise InputError("The lines of the alignment have different lengths")
    if rf and not re.fullmatch(r"[xX.\-~_]*", rf):
        return _clean("".join(c for c in rf if c not in GAPS)), "RF line"
    spans = [0] * (n + 1)
    for r in rows:
        filled = r.strip(GAPS)
        if filled:
            a = len(r) - len(r.lstrip(GAPS))
            spans[a] += 1
            spans[a + len(filled)] -= 1
    bases, span = [], 0
    for i, column in enumerate(zip(*(r.upper().replace("U", "T") for r in rows))):
        span += spans[i]
        if rf and rf[i] in GAPS:
            continue
        counts = Counter(column)
        total = sum(counts[b] for b in "ACGT")
        if not total or (not rf and total * 2 < span):
            continue
        bases.append(max("ACGT", key=lambda b: counts[b]))      # the first of equals
    if not bases:
        raise InputError("The alignment has no consensus columns")
    return "".join(bases), "majority base at RF columns" if rf else "majority base"
