"""
Build a LaTeX document to PDF with tectonic, for local preview.

Usage: pixi run build-pdf [path/to/doc.tex]

The path is relative to the repository root and defaults to the mf6io
guide. The USGS class, style, bibliography and font files come from the
usgslatex checkout in .usgslatex, found through tectonic's search path
instead of a TeX Live install. Tectonic's PDF backend rejects the upstream
font maps, so patched copies are written next to the checkout: the Univers
map with Unix line endings and double quotes, and a Times New Roman map
pointing to TeX Gyre Termes. Glyphs differ slightly from Times New Roman,
layout does not, since the metrics are Times New Roman's.
"""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
USGSLATEX = ROOT / ".usgslatex"
MAPS = USGSLATEX / "tectonic"
TIMES_MAP = """\
timesnewb8t T1-WGL4 qtmb.pfb
timesnewbo8t T1-WGL4 qtmbi.pfb
timesnewr8t T1-WGL4 qtmr.pfb
timesnewro8t T1-WGL4 qtmri.pfb
"""


def write_maps() -> None:
    MAPS.mkdir(exist_ok=True)
    univers = (USGSLATEX / "usgsLaTeX" / "dvips" / "funivers.map").read_bytes()
    univers = univers.replace(b"\r\n", b"\n").replace(b"'", b'"')
    (MAPS / "usgs-funivers.map").write_bytes(univers)
    (MAPS / "usgs-timesnew.map").write_text(TIMES_MAP)


def search_paths() -> list[str]:
    dirs = [MAPS]
    for sub in ("tex", "fonts", "bibtex"):
        top = USGSLATEX / "usgsLaTeX" / sub
        dirs += [top, *(p for p in sorted(top.rglob("*")) if p.is_dir())]
    return [arg for d in dirs for arg in ("-Z", f"search-path={d}")]


def build(tex: Path) -> Path:
    wrapper = tex.with_name(f"{tex.stem}-tectonic.tex")
    wrapper.write_text(
        "\\special{pdf:mapfile usgs-funivers.map}\n"
        "\\special{pdf:mapfile usgs-timesnew.map}\n"
        f"\\input{{{tex.name}}}\n"
    )
    try:
        subprocess.run(
            ["tectonic", "-X", "compile", *search_paths(), wrapper.name],
            cwd=tex.parent,
            check=True,
        )
    finally:
        wrapper.unlink()
    pdf = tex.with_suffix(".pdf")
    wrapper.with_suffix(".pdf").replace(pdf)
    return pdf


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else "doc/mf6io/mf6io.tex"
    write_maps()
    print(build((ROOT / arg).resolve()))
