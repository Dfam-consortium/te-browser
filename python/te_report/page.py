"""The report: one HTML file with everything in it."""
import base64
import gzip
import html
import json
from datetime import date
from pathlib import Path

STYLE = """
body{font:15px/1.5 system-ui,sans-serif;margin:0 auto;padding:24px;max-width:1500px;color:#1f2933;background:#f6f7f9}
h1{font-size:24px;margin:0;overflow-wrap:anywhere}
h2{font-size:17px;margin:28px 0 8px}
p{margin:4px 0;max-width:75ch}
.facts{color:#52606d;margin-bottom:16px}
.scroll{overflow-x:auto}
table{border-collapse:collapse;background:#fff}
th,td{text-align:left;vertical-align:top;padding:6px 14px;border:1px solid #dde2e8}
th{font-weight:600}
details{margin:10px 0}
summary{cursor:pointer}
pre{font-size:13px;white-space:pre-wrap;overflow-wrap:anywhere;background:#fff;border:1px solid #dde2e8;padding:10px;max-height:300px;overflow-y:auto}
footer{margin-top:28px;color:#52606d;font-size:13px}
"""

SCRIPT = """
const {createBrowser, dfamTracks} = teBrowser
const report = JSON.parse(document.getElementById('report').textContent)
const tracks = dfamTracks(report.records).map(t => ({...t, name: report.titles[t.type] || t.name}))
tracks.push(...report.beds.map(b => ({type: 'annotation', ...b})))
const source = report.alignment
    ? {alignment: {bytes: Uint8Array.from(atob(report.alignment), c => c.charCodeAt(0)), name: report.name}}
    : {consensus: report.consensus, name: report.name}
createBrowser(document.getElementById('view'), {...source, tracks, openFiles: false}).then(b => { window.browser = b })
"""


def count(n, one, many=None):
    return f"{n:,} {one if n == 1 else many or one + 's'}"


def write_page(family, analyses, beds=(), version=""):
    """`analyses`: [{title, records, key, tool, against, note, track}], see cli.py"""
    data = {
        "name": family.name,
        "consensus": family.consensus,
        "alignment": base64.b64encode(gzip.compress(family.text.encode(), mtime=0)).decode() if family.text else None,
        "records": {a["key"]: a["records"] for a in analyses if a["records"]},
        "titles": {a["track"]: a["title"] for a in analyses if a.get("track")},
        "beds": list(beds),
    }
    e = html.escape
    facts = [count(len(family.consensus), "bp consensus", "bp consensus")]
    if family.sequences:
        facts += [count(family.sequences, "sequence"), f"consensus from the {family.consensus_source}" if "RF" in family.consensus_source
                  else f"consensus by {family.consensus_source}"]
    if family.accession and family.accession != family.name:
        facts.insert(0, family.accession)
    rows = "".join(
        f"<tr><td>{e(a['title'])}</td><td>{e(a['tool'] or '')}</td><td>{e(a['against'] or '')}</td><td>{e(a['note'] or count(len(a['records']), a['unit']))}</td></tr>"
        for a in analyses)
    table = f"""<h2>Analyses</h2>
<div class="scroll"><table><thead><tr><th>Track</th><th>Program</th><th>Compared with</th><th>Result</th></tr></thead><tbody>{rows}</tbody></table></div>""" if analyses else ""
    sequence = "\n".join(family.consensus[i:i + 60] for i in range(0, len(family.consensus), 60))
    # "<" only occurs inside JSON strings, where its escape means the same
    blob = json.dumps(data, separators=(",", ":")).replace("<", "\\u003c")
    viewer = Path(__file__).with_name("viewer.js").read_text(encoding="utf-8")
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width">
<title>{e(family.name)}</title>
<link rel="icon" href="data:,">
<style>{STYLE}</style>
</head>
<body>
<h1>{e(family.name)}</h1>
{f"<p>{e(family.description)}</p>" if family.description else ""}
<p class="facts">{e(" · ".join(facts))}</p>
<main id="view"></main>
{table}
<details><summary>Consensus sequence</summary><pre>&gt;{e(family.name)}
{sequence}</pre></details>
<footer>Made by te-report {e(version)} on {date.today().isoformat()}</footer>
<script type="application/json" id="report">{blob}</script>
<script>{viewer}</script>
<script>{SCRIPT}</script>
</body>
</html>
"""
