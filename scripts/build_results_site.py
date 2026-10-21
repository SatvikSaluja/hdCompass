"""Build the GitHub Pages snapshot. Run with .venv/bin/python (markdown-it-py required)."""

import json
import re
import shutil
import zipfile
from html import escape
from pathlib import Path

from markdown_it import MarkdownIt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs"
OUT.mkdir(exist_ok=True)
source = (ROOT / "results-reference.html").read_text()
style = re.search(r"<style>(.*?)</style>", source, re.S).group(1)
style += (
    "\nimg{max-width:100%;height:auto}pre{overflow:auto;"
    "padding:16px;background:#edf0ed}td{white-space:normal;"
    "min-width:80px}.scroll td{white-space:nowrap}code{overflow-wrap:anywhere}h2{margin-top:28px}"
)


def page(title, body):
    return (
        f'<!doctype html><html lang="en"><head><meta charset="utf-8">'
        f'<meta name="viewport" content="width=device-width,initial-scale=1">'
        f"<title>{escape(title)} — hdcompass</title><style>"
        f"{style}</style></head><body><main><header><div "
        f'class="meta">HDCOMPASS · RESULTS</div><h1>{escape(title)}</h1>'
        f'<nav aria-label="Page sections"><a href="index.html">'
        f'Overview</a><a href="report.html">Full report</a>'
        f'<a href="archive.html">All reports and figures</a>'
        f'<a href="results.zip">Download Phase I results</a>'
        f"</nav></header>{body}<footer>Research results snapshot</footer>"
        f"</main></body>"
        f"</html>"
    )


md = MarkdownIt("commonmark", {"html": False}).enable("table")
for filename, output, title in [
    ("RESULTS.md", "report.html", "Full results and validation"),
    ("README.md", "guide.html", "Project and run guide"),
]:
    text = (ROOT / filename).read_text()
    html = md.render(text).replace('href="RESULTS.md"', 'href="report.html"')
    html = html.replace("<table>", '<div class="scroll"><table>').replace(
        "</table>", "</table></div>"
    )
    (OUT / output).write_text(page(title, html))
    shutil.copy2(ROOT / filename, OUT / filename)

files = []
for folder in ["results", "figures"]:
    for path in sorted((ROOT / folder).rglob("*")):
        if not path.is_file() or path.suffix not in {".json", ".png", ".log"}:
            continue
        if path.suffix == ".json":
            json.loads(path.read_text())
        relative = path.relative_to(ROOT)
        dest = OUT / relative
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, dest)
        files.append(relative)
for filename in ["validate.py", "run_dandi000939.py"]:
    (OUT / "scripts").mkdir(exist_ok=True)
    shutil.copy2(ROOT / "scripts" / filename, OUT / "scripts" / filename)

sections = []
for folder in sorted({p.parent for p in files}):
    links = "".join(
        (
            f'<li><a href="{p.as_posix()}">{escape(p.name)}</a>'
            f" <small>({(OUT / p).stat().st_size:,} bytes)</small>"
            f"</li>"
        )
        for p in files
        if p.parent == folder
    )
    sections.append(f"<section><h2>{escape(folder.as_posix())}</h2><ul>{links}</ul></section>")
intro = (
    f"<p>All {len(files)} recorded JSON reports, PNG "
    f"figures and run logs available in this checkout. "
    f"Original and frozen runs are listed separately. "
    f"Files under figures/quick are smoke-test outputs, "
    f'not full-run evidence.</p><p><a href="RESULTS.md">'
    f"Download the written report (Markdown)</a> · <a "
    f'href="manifest.json">File manifest</a></p>'
)
(OUT / "archive.html").write_text(page("All reports and figures", intro + "".join(sections)))
(OUT / "manifest.json").write_text(
    json.dumps([{"path": p.as_posix(), "bytes": (OUT / p).stat().st_size} for p in files], indent=2)
    + "\n"
)
with zipfile.ZipFile(OUT / "results.zip", "w", zipfile.ZIP_DEFLATED) as archive:
    for p in files + [Path("RESULTS.md"), Path("README.md"), Path("manifest.json")]:
        archive.write(OUT / p, p.as_posix())
for phase in ("stability", "phase3", "independent"):
    dest = OUT / "experiments" / phase
    dest.mkdir(parents=True, exist_ok=True)
    for artifact in (ROOT / "experiments" / phase).iterdir():
        if artifact.suffix in {".csv", ".md", ".png"}:
            shutil.copy2(artifact, dest / artifact.name)

source = source.replace('href="RESULTS.md"', 'href="report.html"').replace(
    'href="README.md"', 'href="guide.html"'
)
source = source.replace(
    '<a href="#sources">Source records</a>',
    (
        '<a href="#sources">Source records</a><a href="report.html">'
        'Phase I report</a><a href="archive.html">Phase I reports '
        "and figures</a>"
    ),
)
source = source.replace(
    '<ul><li><a href="report.html">',
    (
        '<ul><li><a href="archive.html">Browse each Phase I report, '
        'figure and run log</a></li><li><a href="results.zip">'
        'Download Phase I results (ZIP)</a></li><li><a href="report.html">'
    ),
)
(OUT / "results-reference.html").write_text(source)
import build_story  # noqa: E402

build_story.build()


(OUT / ".nojekyll").touch()
import runpy  # noqa: E402

runpy.run_path(str(ROOT / "scripts/detailed_results.py"))
print(f"Built site with {len(files)} result artifacts in {OUT}")
