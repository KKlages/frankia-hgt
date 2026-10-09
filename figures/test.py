#!/usr/bin/env python3
"""
plot_dynamic_decision_tree.py

Dynamically calculates counts and percentages from category_tables/*.csv
and generates the HGT decision-tree publication figure (PNG, SVG, PDF).

Layout note: all font sizes are 2x the previous version, so the canvas, the
boxes and the line widths were enlarged to fit the text.
"""

import sys
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
plt.rcParams["svg.fonttype"] = "none"  # keep text editable in vector editors

# ── 0. FONT SIZES (2x the previous version) ───────────────────────────────────
FS_TITLE   = 16.6   # node titles           (was 8.3)
FS_COUNT   = 15.2   # "n = ... (...%)"      (was 7.6)
FS_EDGE    = 14.6   # edge labels           (was 7.3)
FS_LEGEND  = 16.0   # legend text           (was 8)
FS_SUPTITLE = 24.0  # figure title          (was 12)

# ── 1. PATHS & DYNAMIC LOADING ────────────────────────────────────────────────
DEFAULT_TABLES_DIR = Path("/data/kilian/stockholm_internship/paper_run/phylogeny_part/category_tables")
DEFAULT_OUT_DIR    = Path("/data/kilian/stockholm_internship/paper_run/visualization")

tables_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_TABLES_DIR
out_dir    = Path(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_OUT_DIR
out_dir.mkdir(parents=True, exist_ok=True)

print(f"📂 Loading category tables from: {tables_dir}")

def get_csv_count(prefix):
    matches = list(tables_dir.glob(f"{prefix}_*.csv"))
    if not matches:
        # Fallback to exact number prefix
        matches = [f for f in tables_dir.glob("*.csv") if f.name.startswith(f"{prefix}_")]
    if not matches:
        sys.exit(f"❌ Error: Could not find table matching prefix '{prefix}_*.csv' in {tables_dir}")
    fpath = matches[0]
    # Fast, quote-safe row count
    return len(pd.read_csv(fpath, usecols=[0], low_memory=False))

# Dynamic Counts from CSV files
n_root           = get_csv_count(1)   # 1_positive_norm_alien_index...
n_for            = get_csv_count(2)   # 2_positive_norm_alien_index_family...
n_for_test       = get_csv_count(3)   # 3_confirmed_foreign_hgt...
n_for_conf       = get_csv_count(5)   # 5_foreign_loci_with_resolved_donor...
n_for_frankia    = get_csv_count(6)   # 6_intra_genus_mobilome_ghost...
n_for_nonfrankia = get_csv_count(7)   # 7_tier_1a_direct_foreign_xenology...
n_nat_frankia    = get_csv_count(8)   # 8_native_frankia_recombination...
n_nat_nonfrankia = get_csv_count(9)   # 9_alignment_lba_edge_cases...
n_for_diff       = get_csv_count(10)  # 10_diffuse_foreign_transfers...
n_for_untest     = get_csv_count(11)  # 11_untestable_low_support_foreign...
n_nat_diff       = get_csv_count(12)  # 12_diffuse_native_recombination...

# Mathematically derived tree nodes
n_nat        = n_root - n_for
n_nat_conf   = n_nat_frankia + n_nat_nonfrankia
n_nat_test   = n_nat_conf + n_nat_diff
n_nat_untest = n_nat - n_nat_test

print("\n" + "=" * 65)
print("DYNAMIC COUNTS LOADED FROM CSVs:")
print("=" * 65)
print(f"Root (Total Candidates)        : {n_root:>6,}")
print(f"Foreign (Family AI > 0)        : {n_for:>6,}")
print(f"Native  (Family AI <= 0)       : {n_nat:>6,}")
print(f"Confirmed Foreign HGT          : {n_for_test:>6,}")
print(f"  • Resolved Foreign (Tier 1A) : {n_for_nonfrankia:>6,}")
print(f"  • Resolved Frankia (Tier 1B) : {n_for_frankia:>6,}")
print(f"  • Diffuse Foreign (Tier 2)   : {n_for_diff:>6,}")
print(f"Untestable / Low-Support Foreign: {n_for_untest:>6,}")
print(f"Native Frankia Recombination   : {n_nat_frankia:>6,}")
print(f"Diffuse Native Recombination   : {n_nat_diff:>6,}")
print("=" * 65)

# ── 2. VISUAL PALETTE & CONFIGURATION ─────────────────────────────────────────
FOREIGN        = "#2C6FA6"       # Blue
FOREIGN_LT     = "#DCE9F5"
NATIVE         = "#C1652A"        # Orange
NATIVE_LT      = "#F8E4D4"
GRAY           = "#8A8A8A"
GRAY_LT        = "#EBEBEB"
FRANKIA_ACCENT = "#2E8B57"        # Sea green
FINAL_ACCENT   = "#C0392B"        # Crimson red
INK            = "#222222"

def pct(n):
    return (n / n_root * 100) if n_root > 0 else 0.0

# ── 3. NODE LAYOUT & GEOMETRY (1 data unit = 1 inch on the canvas) ────────────
LX  = [0.5 + 3.1 * k for k in range(8)]          # 8 leaf columns
ROW = [0.0, 2.6, 5.2, 7.8, 10.4]                    # 5 tree levels

nodes = {}

def add(nid, x, y, w, h, title, n, fill, edge, ls="-", lw=2.4,
        text_color=INK, bold_title=True, accent=None, final_accent=None):
    nodes[nid] = dict(
        x=x, y=y, w=w, h=h, title=title, n=n, pct=pct(n),
        fill=fill, edge=edge, ls=ls, lw=lw, text_color=text_color,
        bold_title=bold_title, accent=accent, final_accent=final_accent
    )

# Internal X coordinates
x_for_conf = (LX[0] + LX[1]) / 2
x_for_test = (x_for_conf + LX[2]) / 2
x_for      = (x_for_test + LX[3]) / 2

x_nat_conf = (LX[4] + LX[5]) / 2
x_nat_test = (x_nat_conf + LX[6]) / 2
x_nat      = (x_nat_test + LX[7]) / 2
root_x     = (x_for + x_nat) / 2

W,  H  = 2.95, 1.45     # internal nodes
Wl, Hl = 2.8, 1.75     # leaf / side nodes (up to 3 title lines)

# Root
add("root", root_x, ROW[0], 3.5, 1.4, "Alien-index-\npositive proteins", n_root, "white", INK, lw=3.0)

# Level 1: Family AI
add("foreign", x_for, ROW[1], W, H, "Foreign\n(Family AI > 0)", n_for, FOREIGN_LT, FOREIGN, lw=2.8)
add("native",  x_nat, ROW[1], W, H, "Native\n(Family AI \u2264 0)", n_nat, NATIVE_LT, NATIVE, lw=2.8)

# Level 2: Total Transfer Probability
add("for_test",   x_for_test, ROW[2], W, H, "Transfer-supported\n(P_total \u2265 0.3)", n_for_test, FOREIGN_LT, FOREIGN, lw=2.2)
add("for_untest", LX[3],      ROW[2], Wl, Hl, "Untestable /\nlow-support\nForeign", n_for_untest, GRAY_LT, GRAY, ls="--", lw=2.2)

add("nat_test",   x_nat_test, ROW[2], W, H, "Transfer-supported\n(P_total \u2265 0.3)", n_nat_test, NATIVE_LT, NATIVE, lw=2.2)
add("nat_untest", LX[7],      ROW[2], Wl, Hl, "Untestable /\nunclassified\nNative", n_nat_untest, GRAY_LT, GRAY, ls="--", lw=2.2)

# Level 3: Donor Transfer Probability
add("for_conf", x_for_conf, ROW[3], W, H, "Confident donor\n(P_donor \u2265 0.3)", n_for_conf, FOREIGN_LT, FOREIGN, lw=2.2)
add("for_diff", LX[2],      ROW[3], Wl, Hl, "Donor-unresolved\nForeign\nTransfer", n_for_diff, "#AFC9E3", FOREIGN, final_accent=FINAL_ACCENT, lw=2.2)

add("nat_conf", x_nat_conf, ROW[3], W, H, "Confident donor\n(P_donor \u2265 0.3)", n_nat_conf, NATIVE_LT, NATIVE, lw=2.2)
add("nat_diff", LX[6],      ROW[3], Wl, Hl, "Donor-unresolved\nIntra-genus\nRecombination", n_nat_diff, "#EFC29C", NATIVE, lw=2.2)

# Level 4: Donor Lineage Resolution
add("for_frankia",    LX[0], ROW[4], Wl, Hl, "Frankia-derived\nForeign HGT", n_for_frankia, "#8FB4D8", FOREIGN, lw=3.4, accent=FRANKIA_ACCENT)
add("for_nonfrankia", LX[1], ROW[4], Wl, Hl, "Non-Frankia\nForeign HGT", n_for_nonfrankia, "#8FB4D8", FOREIGN, lw=2.4, final_accent=FINAL_ACCENT)

add("nat_frankia",    LX[4], ROW[4], Wl, Hl, "Frankia-linked,\nIntra-genus HGT", n_nat_frankia, "#E8B583", NATIVE, lw=3.4, accent=FRANKIA_ACCENT)
add("nat_nonfrankia", LX[5], ROW[4], Wl, Hl, "Non-Frankia-\nlinked, weak-\nsignal HGT", n_nat_nonfrankia, "#E8B583", NATIVE, lw=2.4)

edges = [
    ("root", "foreign", "AI_fam > 0", "left"),
    ("root", "native", "AI_fam \u2264 0", "right"),
    ("foreign", "for_test", "P_total \u2265 0.3", "left"),
    ("foreign", "for_untest", "P_total < 0.3\n(incl. NaN)", "right"),
    ("native", "nat_test", "P_total \u2265 0.3", "left"),
    ("native", "nat_untest", "P_total < 0.3\n(incl. NaN)", "right"),
    ("for_test", "for_conf", "P_donor \u2265 0.3", "left"),
    ("for_test", "for_diff", "P_donor < 0.3", "right"),
    ("nat_test", "nat_conf", "P_donor \u2265 0.3", "left"),
    ("nat_test", "nat_diff", "P_donor < 0.3", "right"),
    ("for_conf", "for_frankia", "Frankia", "left"),
    ("for_conf", "for_nonfrankia", "Non-Frankia", "right"),
    ("nat_conf", "nat_frankia", "Frankia", "left"),
    ("nat_conf", "nat_nonfrankia", "Non-Frankia", "right"),
]

# ── 4. RENDER FIGURE ──────────────────────────────────────────────────────────
X_MIN, X_MAX = -1.2, LX[7] + 1.9
Y_TOP, Y_BOT = ROW[0] - 1.0, ROW[4] + 2.55     # y axis is inverted (root at the top)

fig, ax = plt.subplots(figsize=(X_MAX - X_MIN, (Y_BOT - Y_TOP) + 1.0))
ax.set_xlim(X_MIN, X_MAX)
ax.set_ylim(Y_BOT, Y_TOP)
ax.axis("off")

# Draw edges
# One shared horizontal-bar height per parent, so sibling branches are always level.
# Siblings can differ in height (1.45 vs 1.75), so the bar must not depend on each
# child's own top edge. Based on the tallest sibling, so the bar never touches a box.
child_top = {}
for pid, cid, _, _ in edges:
    c = nodes[cid]
    child_top[pid] = min(child_top.get(pid, float("inf")), c["y"] - c["h"] / 2)

# Draw edges
for pid, cid, label, side in edges:
    p, c = nodes[pid], nodes[cid]
    px, py = p["x"], p["y"] + p["h"] / 2
    cx, cy = c["x"], c["y"] - c["h"] / 2
    mid_y = (py + child_top[pid]) / 2

    ax.plot([px, px, cx, cx], [py, mid_y, mid_y, cy], color="#555555", lw=2.0, zorder=1, solid_joinstyle="round")

    lx = (px + cx) / 2
    ha = "right" if side == "left" else "left"
    # keep the label clear of the parent box
    if side == "left":
        lx_off = min(lx - 0.15, px - p["w"] / 2 - 0.12)
    else:
        lx_off = max(lx + 0.15, px + p["w"] / 2 + 0.12)
    ax.text(lx_off, mid_y - 0.07, label, fontsize=FS_EDGE, color="#3a3a3a", ha=ha, va="bottom",
            style="italic", linespacing=1.1,
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85), zorder=2)

# Draw node boxes and text
for nid, nd in nodes.items():
    box = FancyBboxPatch((nd["x"] - nd["w"] / 2, nd["y"] - nd["h"] / 2), nd["w"], nd["h"],
                          boxstyle="round,pad=0.02,rounding_size=0.12",
                          linewidth=nd["lw"], edgecolor=nd["edge"], facecolor=nd["fill"],
                          linestyle=nd["ls"], zorder=3)
    ax.add_patch(box)

    top, bottom = nd["y"] - nd["h"] / 2, nd["y"] + nd["h"] / 2   # y axis is inverted

    # Accent bars: green = top bar (Frankia donor), red = bottom bar (final foreign set)
    if nd.get("accent"):
        ax.plot([nd["x"] - nd["w"] / 2 + 0.15, nd["x"] + nd["w"] / 2 - 0.15],
                [top + 0.12] * 2, color=nd["accent"], lw=5.5, zorder=4, solid_capstyle="round")
    if nd.get("final_accent"):
        ax.plot([nd["x"] - nd["w"] / 2 + 0.15, nd["x"] + nd["w"] / 2 - 0.15],
                [bottom - 0.12] * 2, color=nd["final_accent"], lw=5.5, zorder=4, solid_capstyle="round")

    # Count line at the bottom of the content area, title centred above it
    count_y = bottom - 0.42
    title_y = (top + 0.25 + (count_y - 0.16)) / 2
    ax.text(nd["x"], title_y, nd["title"], fontsize=FS_TITLE, ha="center", va="center",
            color=nd["text_color"], fontweight="bold" if nd["bold_title"] else "normal",
            linespacing=1.15, zorder=5)

    label_text = f"n = {nd['n']:,}  ({nd['pct']:.1f}%)"
    ax.text(nd["x"], count_y, label_text, fontsize=FS_COUNT, ha="center", va="center",
            color=nd["text_color"], zorder=5)

# ── 5. LEGEND ─────────────────────────────────────────────────────────────────
legend_y1 = ROW[4] + 1.45
legend_y2 = ROW[4] + 2.10

legend_items = [
    (FOREIGN, "Foreign (Family AI > 0)"),
    (NATIVE, "Native (Family AI \u2264 0)"),
    (GRAY, "Excluded from further testing"),
]
lx0 = 1.0
for color, label in legend_items:
    ax.add_patch(plt.Rectangle((lx0, legend_y1 - 0.14), 0.42, 0.28, color=color))
    ax.text(lx0 + 0.55, legend_y1, label, fontsize=FS_LEGEND, va="center", ha="left", color=INK)
    lx0 += 6.4

lx1 = 1.0
ax.plot([lx1, lx1 + 0.42], [legend_y2] * 2, color=FRANKIA_ACCENT, lw=5.5, solid_capstyle="round")
ax.text(lx1 + 0.55, legend_y2, "Top bar = Confidently assigned Frankia donor", fontsize=FS_LEGEND, va="center", ha="left", color=INK)

lx1 += 9.6
ax.plot([lx1, lx1 + 0.42], [legend_y2] * 2, color=FINAL_ACCENT, lw=5.5, solid_capstyle="round")
ax.text(lx1 + 0.55, legend_y2, "Bottom bar = Final set of Foreign, non-Frankia HGTs", fontsize=FS_LEGEND, va="center", ha="left", color=INK)

fig.suptitle("Classification of candidate horizontally-transferred genes", fontsize=FS_SUPTITLE, fontweight="bold", y=0.99)
plt.tight_layout(rect=[0, 0, 1, 0.96])

# Save figure files
out_png = out_dir / "Figure_HGT_decision_tree.png"
out_svg = out_dir / "Figure_HGT_decision_tree.svg"
out_pdf = out_dir / "Figure_HGT_decision_tree.pdf"

fig.savefig(out_png, dpi=300)
fig.savefig(out_svg)
fig.savefig(out_pdf)
plt.close(fig)

print("\n" + "=" * 65)
print("✅ Successfully generated dynamic decision tree figures:")
print(f"  • PNG: {out_png}")
print(f"  • SVG: {out_svg}")
print(f"  • PDF: {out_pdf}")
print("=" * 65)
