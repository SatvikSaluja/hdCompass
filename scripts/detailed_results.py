# ruff: noqa: E501
"""Build a portable results reader from the saved reports and tables."""

import base64
import csv
import json
import re
from pathlib import Path

from markdown_it import MarkdownIt

root = Path(__file__).resolve().parents[1]
exp = root / "experiments"


def rows(name):
    with (exp / name).open() as f:
        return list(csv.DictReader(f))


gain = {(r["session"], r["state"]): r for r in rows("phase3/gain.csv") if r["profile"] == "adapt"}
records = [
    r
    for r in rows("phase3/estimates.csv")
    if r["group"] in ["Mouse32", "PoSub"] and r["space"] == "shape"
]
for r in records:
    v = gain.get((r["session"], r["state"]))
    r["adapt"] = v["win"] if v and r["ms"] == "100" else None
style = (root / "results-reference.html").read_text().split("<style>")[1].split("</style>")[0]
page = (
    """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HDCompass | Detailed results</title><style>"""
    + style
    + """
img{max-width:100%;height:auto}pre{overflow:auto}select{padding:8px;font:inherit;margin:4px;border:1px solid #849e99;border-radius:5px}h1{font-size:1.85rem}td,th{white-space:normal}#sessions td{white-space:nowrap}#sessions{max-height:440px}#sessions th{position:sticky;top:0;background:#e3eeeb;color:#143c35}.note{background:#e3eeeb;padding:14px 20px;border-left:4px solid #175b49}code{overflow-wrap:anywhere}section h2{margin-top:25px}
</style><main><header id="top"><small>HDCompass &nbsp; / &nbsp; Detailed results</small>
<h1>Does the brain’s compass repair itself?</h1>
<p class="note">The recordings show predictable recovery. Two outside signals produced the same apparent recovery in <strong>40 out of 40</strong> fresh simulations without any repair mechanism in the simulated cells.</p>
<nav><a href="#explore">Explore 23 recordings</a><a href="#checks">Independent validation</a><a href="#three">Refinements</a><a href="#two">Stability</a><a href="#one">Original study</a></nav></header>
<section id="explore"><h2>Compare recording sessions</h2>
<p>Choose a brain state and a counting window. The first forecast adjusts the strength of directional activity. The second also accounts for total firing and relearns which cells prefer each direction. It was tested at 100 ms only.</p>
<label>State <select id="state"><option value="sws">Slow-wave sleep</option><option value="wake">Wake</option><option value="rem">REM sleep</option></select></label>
<label>Window <select id="width"><option>20</option><option>50</option><option selected>100</option><option>200</option></select> ms</label>
<p id="summary" aria-live="polite"></p>
<div class="scroll" id="sessions"><table><thead><tr><th>Session</th><th>Test blocks</th><th>First forecast</th><th>Second forecast</th><th>Early slope</th><th>Late slope</th></tr></thead><tbody id="body"></tbody></table></div>
<p class="meta">A pass means the forecast beat all three controls under the Phase III rule. Fewer than five test blocks gives insufficient evidence. A dash means unavailable. Slopes measure growth of squared angular displacement in rad²/s through 200 ms and from 200 to 1,000 ms. A 200 ms window leaves too few early points for a slope. Mouse32 is separate from the 22 post-subiculum recordings.</p></section>
<script>
const data="""
    + json.dumps(records)
    + """;
const el=id=>document.getElementById(id);
function show(){
const a=data.filter(r=>r.state===el('state').value&&r.ms===el('width').value);
const eligible=a.filter(r=>r.group==='PoSub'&&+r.blocks>=5);
const count=k=>eligible.filter(r=>r[k]==='True').length;
el('summary').textContent='Post-subiculum · '+count('win')+' of '+eligible.length+' eligible sessions passed the first forecast.'+(el('width').value==='100'?' '+count('adapt')+' of '+eligible.filter(r=>r.adapt).length+' passed the second.':'');
const fmt=x=>x?Number(x).toFixed(3):'—';
el('body').innerHTML=a.map(r=>{
const verdict=v=>!v?'—':+r.blocks<5?'Insufficient':v==='True'?'Pass':'Fail';
return '<tr>'+[r.session,r.blocks,verdict(r.win),verdict(r.adapt),fmt(r.early),fmt(r.late)].map(x=>'<td>'+x+'</td>').join('')+'</tr>'}).join('');
}
el('state').onchange=el('width').onchange=show;show()
</script>"""
)
md = MarkdownIt().enable("table")
for anchor, path in [
    ("checks", exp / "independent/REPORT.md"),
    ("three", exp / "phase3/REPORT.md"),
    ("two", exp / "stability/REPORT.md"),
    ("one", root / "RESULTS.md"),
]:
    html = md.render(path.read_text())

    def embed(m, path=path):
        file = path.parent / m[1]
        return 'src="data:image/png;base64,' + base64.b64encode(file.read_bytes()).decode() + '"'

    html = re.sub('src="([^"]+)"', embed, html)
    html = re.sub('<a href="(?!https?://)[^"]*">(.*?)</a>', r"\1", html, flags=re.S)
    if anchor == "checks":
        html += "<h2>All independent tests</h2><table><tr><th>Generator</th><th>Condition</th><th>Passes</th><th>95% Wilson interval</th></tr>"
        for r in rows("independent/summary.csv"):
            html += f"""<tr><td>{r["family"]}</td><td>{r["case"]}</td><td>{r["wins"]}/20</td><td>{float(r["low"]):.1%} – {float(r["high"]):.1%}</td></tr>"""
        html += "</table>"
    page += (
        f'<section id="{anchor}"><a href="#top">↑ Contents</a>'
        + html.replace("<table>", '<div class="scroll"><table>').replace(
            "</table>", "</table></div>"
        )
        + "</section>"
    )
page += "</main></html>"
for folder in [root, root / "docs"]:
    (folder / "detailed-results.html").write_text(page)
