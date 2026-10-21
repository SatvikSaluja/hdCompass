"""Build the four-question landing page from the visual data snapshot."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


def build():
    root = Path(__file__).resolve().parents[1]
    docs = root / "docs"
    source = (
        (root / "results.html")
        .read_text()
        .replace('href="docs/', 'href="')
        .replace('src="docs/', 'src="')
    )
    for file in ["index.html", "results.html"]:
        (docs / file).write_text(source)
    with ZipFile(docs / "methods.zip", "w", ZIP_DEFLATED) as archive:
        for pattern in [
            "src/**/*.py",
            "scripts/*.py",
            "tests/*.py",
            "pyproject.toml",
            "constraints.txt",
            "experiments/*/*.md",
            "experiments/*/*.csv",
            "experiments/independent/frozen.sha256",
            "results.html",
            "results-reference.html",
            "docs/story.*",
        ]:
            for path in sorted(root.glob(pattern)):
                archive.write(path, path.relative_to(root))


if __name__ == "__main__":
    build()
