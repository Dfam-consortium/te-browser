"""Run with: python3 -m unittest discover -s tests   (from the python folder)"""
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from te_report import alignment, cli, search  # noqa: E402
from te_report.alignment import InputError, read_family  # noqa: E402

TWO = HERE.parent.parent / "test" / "two.sto"


class Folder(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.dir = Path(t.name)

    def file(self, name, text):
        p = self.dir / name
        p.write_bytes(text if isinstance(text, bytes) else text.encode())
        return str(p)


class Input(Folder):
    def test_consensus(self):
        f = read_family(self.file("x.fa.gz", gzip.compress(b">Fam#DNA/hAT  a family\nacgu\nNN\n")))
        self.assertEqual((f.name, f.consensus, f.description, f.sequences, f.text), ("Fam#DNA/hAT", "ACGTNN", "a family", 0, ""))
        self.assertEqual(f.names, {"Fam"})

    def test_aligned_fasta(self):
        f = read_family(self.file("fam.fa", ">a\nAC-GT\n>b\nACTGT\n>c\nAC-G-\n"))
        self.assertEqual((f.name, f.consensus, f.sequences), ("fam", "ACGT", 3))
        f = read_family(self.file("fam.fa", ">a\nAC-GT\n>Consensus\nGC-GT\n"))
        self.assertEqual((f.consensus, f.sequences), ("GCGT", 1))

    def test_stockholm(self):
        one = "#=GF ID {0}\n#=GF AC {1}.2\n#=GF DE d\n#=GC RF xx.xx\ns1 ACTGA\ns2 AC.GA\n//\n"
        path = self.file("f.stk", "# STOCKHOLM 1.0\n" + one.format("A", "DF1") + "# STOCKHOLM 1.0\n" + one.format("B", "DF2"))
        with self.assertRaisesRegex(InputError, "2 families.*A, B"):
            read_family(path)
        for name in ("B", "DF2", "DF2.2"):
            f = read_family(path, name)
            self.assertEqual((f.name, f.accession, f.description, f.consensus, f.sequences), ("B", "DF2.2", "d", "ACGA", 2))
            self.assertTrue(f.text.startswith("# STOCKHOLM") and f.text.count("//") == 1 and "DF1" not in f.text)
        with self.assertRaisesRegex(InputError, "no family C"):
            read_family(path, "C")

    def test_bad_input(self):
        for text, message in ((">a\nACGT\n>b\nAC\n", "different lengths"), ("hello", "neither"), (">a\nMKLV\n", "not DNA"), (b"\xff\xfe\x00", "not a text file")):
            with self.assertRaisesRegex(InputError, message):
                read_family(self.file("x", text))

    @unittest.skipUnless(shutil.which("node"), "needs node")
    def test_same_consensus_as_the_viewer(self):
        rows = ["--ACGTTAC-", "GGAC-TTACA", "GGTC-TAA--", "...CNTRACA", "gguc-uaaca"]
        stockholm = lambda rf: "# STOCKHOLM 1.0\n#=GF ID x\n" + (f"#=GC RF {rf}\n" if rf else "") + "".join(f"s{i} {r}\n" for i, r in enumerate(rows)) + "//\n"
        texts = [stockholm(rf) for rf in ("", "xx.xxxxx.x", "GGACN-TACR")] + ["".join(f">s{i}\n{r}\n" for i, r in enumerate(rows)), TWO.read_text().split("//")[0] + "//\n"]
        code = """import {parseStockholm, parseAlignedFasta, Msa} from './src/core.js'
            console.log(JSON.stringify(JSON.parse(process.argv[1]).map(t => new Msa((t[0] === '>' ? parseAlignedFasta : parseStockholm)(t)[0]).consensus)))"""
        out = subprocess.run(["node", "--input-type=module", "-e", code, json.dumps(texts)], cwd=HERE.parent.parent, capture_output=True, text=True, check=True).stdout
        self.assertEqual(json.loads(out), [read_family(self.file("x", t)).consensus for t in texts])


class Results(unittest.TestCase):
    def test_ultra(self):
        out = "SeqID\tStart\tEnd\tPeriod\tScore\tConsensus\nx\t1838\t1887\t2\t62.08\tAT\t1\t0\tAT\n"
        self.assertEqual(search.parse_ultra(out), [{"start": 1839, "end": 1887, "name": "AT", "score": 62.1, "strand": "+"}])

    def test_self_alignments(self):
        lines = ["900\t1\t100\tplus\tq\t1\t100\t100\tA\tA", "50\t1\t10\tminus\tq\t90\t81\t100\tAC-T\tACGA", "50\t81\t90\tminus\tq\t10\t1\t100\tAC-T\tACGA",
                 "40\t5\t20\tminus\tq\t20\t5\t100\tAC\tAC"]
        with mock.patch.object(search, "run", return_value="\n".join(lines)):
            found = search.self_alignments(mock.Mock(path="rmblastn"), "q")
        self.assertEqual([(r["pstart"], r["pend"], r["sstart"], r["send"], r["strand"], r["identity"]) for r in found],
                         [(1, 10, 81, 90, "-", 66.7), (5, 20, 5, 20, "-", 100.0)])      # a palindrome stays

    def test_related_families(self):
        lines = ["50\t1\t4\tplus\tFam#LTR\t1\t4\t9\tACGT\tACGT", "50\t1\t4\tminus\tOther#LTR\t9\t5\t9\tAC-GT\tACTG-"]
        with mock.patch.object(search, "run", return_value="\n".join(lines)):
            r, = search.related_families(mock.Mock(path="rmblastn"), "q", "lib", {"Fam"})
        self.assertEqual((r["name"], r["strand"], r["ostart"], r["oend"], r["cigar"], r["seq"], r["oseq"]), ("Other#LTR", "-", 5, 9, "2M1I1M1D", "ACTG", "ACGT"))

    def test_word_size(self):
        self.assertEqual([search.word_size(n) for n in (4999, 5000, 10000, 25000)], [7, 8, 9, 11])
        with mock.patch.object(search, "run", return_value="") as run:
            search.related_families(mock.Mock(path="rmblastn"), "q", "lib", length=6000)
            search.self_alignments(mock.Mock(path="rmblastn"), "q")
        self.assertEqual([c[0][0][c[0][0].index("--word-size") + 1] for c in run.call_args_list], [8, 7])

    def test_blastx(self):
        r, = search.parse_blastx("1e-9\t30\t19\tP#LINE\t5\t9\t100\tMK-VL\tMKSV-\n")
        self.assertEqual((r["start"], r["end"], r["oStrand"], r["oSequence"]), (19, 30, "-", "MK-V"))

    def test_blastx_then_bath(self):
        with tempfile.TemporaryDirectory() as tmp:
            lib = Path(tmp) / "p.fa"
            lib.write_text(">A#LINE one\nMK\nVL\n>B\nMM\n>C\nKK\n>A#LINE again\nVV\n")
            hit = lambda name: {"start": 1, "end": 9, "name": name, "score": 1}
            with mock.patch.object(search, "blastx_hits") as first, mock.patch.object(search, "bathsearch", return_value=["r"]) as second:
                first.return_value = [hit("A#LINE"), hit("C"), hit("C")]
                self.assertEqual(search.blastx_then_bath(("x", "y"), "q", lib, tmp), ["r"])
                self.assertEqual(second.call_args[0][2].read_text(), ">A#LINE\nMKVL\n>C\nKK\n")
                first.return_value = [hit("D")]
                with self.assertRaisesRegex(search.ToolFailed, "out of date"):
                    search.blastx_then_bath(("x", "y"), "q", lib, tmp)
                first.return_value = []
                self.assertEqual(search.blastx_then_bath(("x", "y"), "q", lib, tmp), [])
                self.assertEqual(second.call_count, 1)

    def test_depth(self):
        r = [{"start": 1, "end": 5, "n": i} for i in range(3)] + [{"start": 6, "end": 9, "n": 3}]
        self.assertEqual([x["n"] for x in search.limit_depth(r, 2)], [0, 1, 3])

    def test_codons(self):
        place = search.place_codons
        self.assertEqual(place("9M", "MKV", 11, 19), ([(11, 19)], "MKV"))
        self.assertEqual(place("9M", "MKV", 19, 11), ([(19, 11)], "MKV"))
        self.assertEqual(place("3M3D3M", "MKV", 1, 6), ([(1, 6)], "MV"))                # a residue without a codon
        self.assertEqual(place("3M3I6M", "MKV", 1, 12), ([(1, 12)], "M-KV"))            # a codon without a residue
        self.assertEqual(place("4M1B4M", "MKV", 1, 8), ([(1, 3), (6, 8)], "MV"))        # a base missing
        self.assertEqual(place("4M1I5M", "MKV", 10, 1), ([(10, 8), (3, 1)], "MV"))      # one too many, reverse strand
        with self.assertRaises(search.ToolFailed):
            place("6M", "MKV", 1, 6)

    def test_bath(self):
        name = "A_very_long_protein_name#DNA/TcMar"
        table = f"# hit\n 1 consensus - {name} - 30 5 7 500 101 108 2e-11 31.0 0.0 28.08 1 0 4M1B4M\n"
        r, = search.parse_bath(table, {name: "AAAAmkvAAA" + "A" * 20})
        self.assertEqual((r["name"], r["score"], r["exon_starts"], r["exon_ends"], r["shifts"], r["oSequence"]), (name, 2e-11, [101, 106], [103, 108], [106], "MV"))
        ties = "".join(f"1 consensus - {n} - 3 1 3 500 {a} {a + 8} 0 {bits} 0.0 28.08 0 0 9M\n" for n, a, bits in (("A", 1, 90), ("B", 20, 1200)))
        self.assertEqual([r["name"] for r in search.parse_bath(ties, {"A": "MKV", "B": "MKV"})], ["B", "A"])       # the better score first
        with self.assertRaisesRegex(search.ToolFailed, "length"):
            search.parse_bath(table, {name: "MKV"})

    def test_share_out(self):
        groups = search.share_out({"a": "M" * 9, "b": "M" * 5, "c": "M" * 4, "d": "M"}, 2)
        self.assertEqual([[n for n, _ in g] for g in groups], [["a", "d"], ["b", "c"]])
        self.assertEqual((len(search.share_out({"a": "M"}, 8)), search.share_out({}, 8)), (1, []))

    def test_stops_in_proteins(self):
        with tempfile.TemporaryDirectory() as tmp:
            lib = Path(tmp) / "p.fa"
            lib.write_text(">A\nMK*V-L*\n>B\n*\n")
            (Path(tmp) / "bathbuild").touch()
            with mock.patch.object(search, "run"), mock.patch.object(search, "bath_table", return_value=""), \
                    mock.patch.object(search, "parse_bath", return_value=[]) as parse:
                search.bathsearch(mock.Mock(path=f"{tmp}/bathsearch"), "q", lib, tmp, 4)
            self.assertEqual(parse.call_args[0][1], {"A": "MKXVXL"})

    def test_model_residues(self):
        scores = " 1.0" * 20
        model = "NAME  {0}\nHMM  A C\n    1 " + scores + " - m - - -\n   " + scores + "\n   0.1 * 0.2\n    2 " + scores + " - K - - -\n//\n"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.bhmm"
            path.write_text(model.format("A") + model.format("B"))
            self.assertEqual(search.model_residues(path, {"B"}), {"B": "mK"})


class Programs(Folder):
    def program(self, name, version, code=0):
        p = self.file(name, f"#!/bin/sh\necho '{version}'\nexit {code}\n")
        os.chmod(p, 0o755)
        return p

    def test_versions(self):
        self.assertEqual(search.Tool("ultra", self.program("a", "0.5.0"), minimum=search.ULTRA).version, "0.5.0")
        self.assertEqual(search.Tool("rmblastn", self.program("b", "rmblastn 3.10.1 (x)"), minimum=search.RMBLASTN).version, "3.10.1")
        self.assertEqual(search.Tool("bathsearch", self.program("c", "# BATH 2.0 (May 2026)"), minimum=search.BATH).version, "2.0")
        for name, version, need in (("rmblastn", "rmblastn: 2.17.1+", search.RMBLASTN), ("ultra", "Unrecognized flag", search.ULTRA)):
            with self.assertRaisesRegex(search.ToolFailed, "or higher is needed"):
                search.Tool(name, self.program("d", version), minimum=need)

    def test_missing_and_failing(self):
        query = self.file("q.fa", ">q <b>\nACGTACGT\n")
        out = self.dir / "q.html"
        with mock.patch.dict(os.environ, PATH=str(self.dir)), mock.patch("sys.stderr"):
            self.assertEqual(cli.main([query, "-o", str(out)]), 0)
            self.assertEqual(out.read_text().count("Not done:"), 2)
            out.unlink()
            bad = self.file("ultra", "#!/bin/sh\n[ $1 = --version ] && echo 0.5.0 && exit 0\necho broken >&2\nexit 3\n")
            os.chmod(bad, 0o755)
            self.assertEqual(cli.main([query, "-o", str(out)]), 1)
        self.assertFalse(out.exists())


class Page(Folder):
    def test_page(self):
        path = self.file("x.stk", "# STOCKHOLM 1.0\n#=GF ID </script><b>\n#=GF DE <i>&\ns1 ACGT\ns2 ACGA\n//\n")
        bed = self.file("my.bed", "x\t0\t2\t</script>\n")
        out = self.dir / "o.html"
        with mock.patch("sys.stderr"):
            self.assertEqual(cli.main([path, "--no-search", "--bed", bed, "-o", str(out)]), 0)
        page = out.read_text()
        self.assertEqual(page.count("</script>"), 3)
        self.assertIn("&lt;i&gt;&amp;", page)
        self.assertEqual(re.findall(r'<(?:script|link|img)[^>]*(?:src|href)="(?!data:)', page), [])      # nothing to fetch
        data = json.loads(re.search(r'id="report">(.*?)</script>', page)[1])
        self.assertEqual((data["consensus"], data["beds"][0]["name"]), ("ACGA" if data["consensus"][3] == "A" else "ACGT", "my"))
        self.assertIn("</script>", data["beds"][0]["text"])


if __name__ == "__main__":
    unittest.main()
