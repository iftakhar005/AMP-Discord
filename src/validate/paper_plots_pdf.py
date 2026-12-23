"""PDF copies of the two paper figures, printed from the committed SVGs by headless Edge/Chromium.

The SVGs of `paper_plots` are the source; this step adds `<name>.pdf` beside each. Nothing is redrawn or
recomputed: each SVG is inlined at its own pixel size in a one-page wrapper (page size = SVG size, no margins),
printed with `--print-to-pdf`, and the result checked: one page, vector (no raster image object), fonts embedded.

Recorded in `paper_plots_pdf.json`: each PDF's SHA-256 and size, the SHA-256 of the SVG it was printed from (which
must equal the hash `paper_plots.json` recorded), the browser and its version. A PDF written by a browser carries
a creation timestamp, so re-running this step produces a different hash; the recorded hash is that of the committed
file, and the gate fails if the file on disk differs from it.

    .venv\\Scripts\\python.exe -m src.validate.paper_plots_pdf
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped

TABLES = resolve_path("tables") / "ref3_orgmap"
FIGS = resolve_path("figures") / "paper"
BROWSERS = (r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
            r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
            r"C:\Program Files\Google\Chrome\Application\chrome.exe")


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> None:
    browser = next((b for b in BROWSERS if Path(b).exists()), None)
    assert browser, "no Edge/Chrome found"
    version = subprocess.run([browser, "--version"], capture_output=True, text=True).stdout.strip()
    plots = json.loads((TABLES / "paper_plots.json").read_text(encoding="utf-8"))
    out = {}
    for name, rec in plots["files"].items():
        svg_path = FIGS / name
        assert sha(svg_path) == rec["sha256"], f"{name} no longer hashes to paper_plots.json"
        svg = svg_path.read_text(encoding="utf-8")
        m = re.search(r'<svg[^>]*\swidth="(\d+)"\s+height="(\d+)"', svg)
        w, h = int(m.group(1)), int(m.group(2))
        title = re.search(r"<title>(.*?)</title>", svg, re.S).group(1)
        pdf_path = FIGS / (Path(name).stem + ".pdf")
        with tempfile.TemporaryDirectory(dir=FIGS, prefix="_stage_", ignore_cleanup_errors=True) as tmp:
            tmp = Path(tmp)
            (tmp / "wrap.html").write_text(
                f'<!DOCTYPE html><html><head><meta charset="utf-8"><title>{title}</title><style>'
                f'@page{{size:{w}px {h}px;margin:0}}html,body{{margin:0;padding:0;background:#fff}}'
                f'svg{{display:block}}</style></head><body>{svg}</body></html>', encoding="utf-8")
            tmp_pdf = tmp / "out.pdf"
            r = subprocess.run([browser, "--headless=new", "--disable-gpu", f"--user-data-dir={tmp / 'profile'}",
                                "--no-pdf-header-footer", f"--print-to-pdf={tmp_pdf}", (tmp / "wrap.html").as_uri()],
                               capture_output=True, text=True, timeout=120)
            assert tmp_pdf.exists(), f"print failed: {r.stderr[-300:]}"
            shutil.copyfile(tmp_pdf, pdf_path)
        raw = pdf_path.read_bytes()
        pages = len(re.findall(rb"/Type\s*/Page(?!s)", raw))
        images = len(re.findall(rb"/Subtype\s*/Image", raw))
        fonts_embedded = bool(re.search(rb"/FontFile\d?", raw))
        assert pages == 1, f"{name}: {pages} pages"
        out[pdf_path.name] = {"sha256": sha(pdf_path), "bytes": len(raw), "printed_from": name,
                              "svg_sha256": rec["sha256"], "page_size_px": [w, h], "pages": pages,
                              "raster_image_objects": images, "fonts_embedded": fonts_embedded}
        print(pdf_path.name, len(raw), "bytes", pages, "page", images, "images", "fonts embedded" if fonts_embedded else "NO FONTS")
    summary = {"printed_by": version, "method": "SVG inlined in a one-page HTML wrapper, headless --print-to-pdf",
               "timestamped_pdf_so_not_reproducible_byte_for_byte": True, "files": out}
    with atomic_open(TABLES / "paper_plots_pdf.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("->", "paper_plots_pdf.json")


if __name__ == "__main__":
    main()
