#!/usr/bin/env python3
"""
make_composite_figure.py
------------------------
Composite Figure X
  (a) circular genome map            <- visualize_genome_hgt_v3.py output
  (b) three linear BGC plots (set)   <- visualize_linear_bcgs_*.py output, stacked

The panels are combined as VECTOR graphics. Nothing is re-plotted: each source
SVG is used exactly as it was rendered, scaled, and placed on one shared canvas,
so the three linear plots are guaranteed to be the ones you picked
(rank11 / rank13 / rank16), whichever linear script produced them.

Inputs
  - circular map as SVG (preferred, fully vector). If only the 600-dpi PNG
    exists, it is embedded as a raster image instead.
  - the three linear-plot SVGs in LINEAR_DIR

Outputs
  figure_X_composite.svg   (editable in Inkscape / Illustrator)
  figure_X_composite.pdf   (vector, if cairosvg or inkscape is available)
  figure_X_composite.png   (raster preview/submission copy, same condition)
"""

import base64
import os
import re
import shutil
import statistics
import struct
import subprocess
import sys

# ─────────────────────────── CONFIGURATION ───────────────────────────────────
CIRCULAR_SVG     = "genome_map_GCF_023243045.1_reconciled.svg"
CIRCULAR_PNG     = "genome_map_GCF_023243045.1_reconciled.png"   # fallback only
CIRCULAR_PNG_DPI = 600                                           # dpi it was saved at

LINEAR_DIR   = "linear_bgc_plots"
LINEAR_FILES = [                                                 # order = top → bottom
    "linear_BGC_rank11_NZ_CAAAFT010000247.1.region001.svg",
    "linear_BGC_rank13_NZ_MRUJ01000171.1.region001.svg",
    "linear_BGC_rank16_NZ_MRUJ01000242.1.region001.svg",
]

OUT_BASE = "figure_X_composite"
PNG_DPI  = 300

# Layout (all values in pt; 72 pt = 1 inch)
CIRCLE_WIDTH_FRAC = 0.80   # circular map width as a fraction of the linear-plot width
MARGIN            = 30     # outer margin
PANEL_GAP         = 12     # gap between stacked linear plots
BLOCK_GAP         = 18     # extra gap between block (a) and block (b)
LABEL_ROW         = 30     # height reserved above each block for its panel letter
LABEL_SIZE        = 24     # panel-letter font size
LABEL_A, LABEL_B  = "a", "b"
LABEL_FONT        = "DejaVu Sans, Arial, Helvetica, sans-serif"

# ─────────────────────────── SVG HELPERS ─────────────────────────────────────
_UNIT_TO_PT = {"pt": 1.0, "px": 0.75, "": 0.75, "in": 72.0, "mm": 72 / 25.4, "cm": 72 / 2.54}


def _len_to_pt(s):
    m = re.fullmatch(r"\s*([0-9.]+)\s*([a-z]*)\s*", s)
    if not m or m.group(2) not in _UNIT_TO_PT:
        sys.exit(f"❌ Unsupported SVG length: {s!r}")
    return float(m.group(1)) * _UNIT_TO_PT[m.group(2)]


def load_svg(path):
    """Return the inner markup of an SVG plus its geometry."""
    if not os.path.exists(path):
        sys.exit(f"❌ File not found: {path}")
    with open(path, encoding="utf-8") as fh:
        txt = fh.read()
    root = re.search(r"<svg\b([^>]*)>", txt, re.S)
    end = txt.rfind("</svg>")
    if not root or end < 0:
        sys.exit(f"❌ Not a valid SVG: {path}")
    attrs = root.group(1)

    def attr(name):
        a = re.search(rf'(?<![\w:-]){name}="([^"]+)"', attrs)
        return a.group(1) if a else None

    if attr("width") is None or attr("height") is None:
        sys.exit(f"❌ SVG has no width/height: {path}")
    w_pt, h_pt = _len_to_pt(attr("width")), _len_to_pt(attr("height"))
    vb = attr("viewBox")
    if vb:
        minx, miny, vw, vh = (float(v) for v in vb.replace(",", " ").split())
    else:                                   # no viewBox → user units are px
        minx, miny, vw, vh = 0.0, 0.0, w_pt / 0.75, h_pt / 0.75

    inner = txt[root.end():end]
    # <metadata> uses rdf/dc/cc prefixes that would be undeclared on our root
    inner = re.sub(r"<metadata>.*?</metadata>", "", inner, flags=re.S)
    return {"inner": inner, "w_pt": w_pt, "h_pt": h_pt,
            "minx": minx, "miny": miny, "vw": vw, "vh": vh}


def uniquify_ids(markup, prefix):
    """Prefix every id and its references so panels cannot clash (clip paths, markers…)."""
    ids = set(re.findall(r'\bid="([^"]+)"', markup))
    if not ids:
        return markup
    markup = re.sub(r'\bid="([^"]+)"', lambda m: f'id="{prefix}{m.group(1)}"', markup)
    markup = re.sub(r"url\(#([^)]+)\)",
                    lambda m: f"url(#{prefix}{m.group(1)})" if m.group(1) in ids else m.group(0),
                    markup)
    markup = re.sub(r'href="#([^"]+)"',
                    lambda m: f'href="#{prefix}{m.group(1)}"' if m.group(1) in ids else m.group(0),
                    markup)
    return markup


def place_svg(panel, x, y, target_w_pt, prefix):
    """Group that draws `panel` with its top-left at (x, y), `target_w_pt` wide. Returns (markup, height)."""
    f = target_w_pt / panel["vw"]
    body = uniquify_ids(panel["inner"], prefix)
    g = (f'<g transform="translate({x:.3f},{y:.3f}) scale({f:.6f}) '
         f'translate({-panel["minx"]:.3f},{-panel["miny"]:.3f})">\n{body}\n</g>')
    return g, panel["vh"] * f


def png_size(path):
    with open(path, "rb") as fh:
        head = fh.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        sys.exit(f"❌ Not a PNG: {path}")
    return struct.unpack(">II", head[16:24])


def place_png(path, x, y, target_w_pt):
    w_px, h_px = png_size(path)
    with open(path, "rb") as fh:
        b64 = base64.b64encode(fh.read()).decode("ascii")
    h = target_w_pt * h_px / w_px
    img = (f'<image x="{x:.3f}" y="{y:.3f}" width="{target_w_pt:.3f}" height="{h:.3f}" '
           f'preserveAspectRatio="xMidYMid meet" xlink:href="data:image/png;base64,{b64}"/>')
    return img, h


def label(txt, x, y):
    return (f'<text x="{x:.2f}" y="{y:.2f}" font-family="{LABEL_FONT}" '
            f'font-size="{LABEL_SIZE}" font-weight="bold" fill="#111111">{txt}</text>')


# ─────────────────────────── COMPOSE ─────────────────────────────────────────
print("[1/3] Loading panels …")
linear = [load_svg(os.path.join(LINEAR_DIR, f)) for f in LINEAR_FILES]
lin_w = statistics.median(p["w_pt"] for p in linear)       # ≈ native size → type sizes stay as designed
for f, p in zip(LINEAR_FILES, linear):
    print(f"  {f}: {p['w_pt']:.0f} × {p['h_pt']:.0f} pt")

use_svg = os.path.exists(CIRCULAR_SVG)
if use_svg:
    circ = load_svg(CIRCULAR_SVG)
    print(f"  circular map (vector): {circ['w_pt']:.0f} × {circ['h_pt']:.0f} pt")
elif os.path.exists(CIRCULAR_PNG):
    print(f"  ⚠ {CIRCULAR_SVG} not found – embedding {CIRCULAR_PNG} as a raster image instead.")
    print("    (add the extra savefig line to the circular script for a fully vector figure)")
else:
    sys.exit(f"❌ Neither {CIRCULAR_SVG} nor {CIRCULAR_PNG} found.")

print("[2/3] Composing …")
W = lin_w + 2 * MARGIN
circ_w = CIRCLE_WIDTH_FRAC * lin_w
parts = []

y = MARGIN
parts.append(label(LABEL_A, MARGIN, y + LABEL_SIZE * 0.85))
y += LABEL_ROW
cx = (W - circ_w) / 2
if use_svg:
    g, ch = place_svg(circ, cx, y, circ_w, "a_")
else:
    g, ch = place_png(CIRCULAR_PNG, cx, y, circ_w)
parts.append(g)
y += ch + PANEL_GAP + BLOCK_GAP

parts.append(label(LABEL_B, MARGIN, y + LABEL_SIZE * 0.85))
y += LABEL_ROW
for i, p in enumerate(linear):
    g, h = place_svg(p, MARGIN, y, lin_w, f"b{i + 1}_")
    parts.append(g)
    y += h + PANEL_GAP
H = y - PANEL_GAP + MARGIN

svg = (
    '<?xml version="1.0" encoding="utf-8"?>\n'
    '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
    f'width="{W:.2f}pt" height="{H:.2f}pt" viewBox="0 0 {W:.2f} {H:.2f}" version="1.1">\n'
    f'<rect x="0" y="0" width="{W:.2f}" height="{H:.2f}" fill="white"/>\n'
    + "\n".join(parts) + "\n</svg>\n"
)
out_svg = f"{OUT_BASE}.svg"
with open(out_svg, "w", encoding="utf-8") as fh:
    fh.write(svg)
print(f"  canvas {W / 72:.1f} × {H / 72:.1f} in → {out_svg}")

# ─────────────────────────── EXPORT ──────────────────────────────────────────
print("[3/3] Exporting PDF / PNG …")
out_pdf, out_png = f"{OUT_BASE}.pdf", f"{OUT_BASE}.png"
try:
    import cairosvg
    cairosvg.svg2pdf(url=out_svg, write_to=out_pdf)
    cairosvg.svg2png(url=out_svg, write_to=out_png, dpi=PNG_DPI)
    print(f"  via cairosvg → {out_pdf}, {out_png} ({PNG_DPI} dpi)")
except ImportError:
    if shutil.which("inkscape"):
        subprocess.run(["inkscape", out_svg, f"--export-filename={out_pdf}"], check=True)
        subprocess.run(["inkscape", out_svg, f"--export-filename={out_png}",
                        f"--export-dpi={PNG_DPI}"], check=True)
        print(f"  via inkscape → {out_pdf}, {out_png} ({PNG_DPI} dpi)")
    else:
        print("  neither cairosvg nor inkscape found – only the SVG was written.")
        print("  Install one:  pip install cairosvg   (then re-run)")

print(f"\n✅ Done → {out_svg}")
