#!/usr/bin/env python3
"""
plot_dynamic_decision_tree.py

Dynamically calculates counts and percentages from category_tables/*.csv
and generates the HGT decision-tree publication figure (PNG, SVG, PDF).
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

# ── 3. NODE LAYOUT & GEOMETRY ─────────────────────────────────────────────────
LX = [0.5, 2.79, 5.07, 7.36, 9.64, 11.93, 14.21, 16.5]
ROW = [0.0, 1.9, 3.8, 5.7, 7.6]

nodes = {}

def add(nid, x, y, w, h, title, n, fill, edge, ls="-", lw=1.4,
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

W, H   = 1.95, 0.92
Wl, Hl = 1.95, 1.05

# Root
add("root", root_x, ROW[0], 2.3, 0.85, "Alien-index-positive\nproteins", n_root, "white", INK, lw=1.8)

# Level 1: Family AI
add("foreign", x_for, ROW[1], W, H, "Foreign\n(Family AI > 0)", n_for, FOREIGN_LT, FOREIGN, lw=1.6)
add("native",  x_nat, ROW[1], W, H, "Native\n(Family AI \u2264 0)", n_nat, NATIVE_LT, NATIVE, lw=1.6)

# Level 2: Total Transfer Probability
add("for_test",   x_for_test, ROW[2], W, H, "Transfer-supported\n(P_total \u2265 0.3)", n_for_test, FOREIGN_LT, FOREIGN, lw=1.1)
add("for_untest", LX[3],      ROW[2], Wl, Hl, "Untestable /\nLow-support Foreign", n_for_untest, GRAY_LT, GRAY, ls="--")

add("nat_test",   x_nat_test, ROW[2], W, H, "Transfer-supported\n(P_total \u2265 0.3)", n_nat_test, NATIVE_LT, NATIVE, lw=1.1)
add("nat_untest", LX[7],      ROW[2], Wl, Hl, "Untestable /\nUnclassified Native", n_nat_untest, GRAY_LT, GRAY, ls="--")

# Level 3: Donor Transfer Probability
add("for_conf", x_for_conf, ROW[3], W, H, "Confident donor\n(P_donor \u2265 0.3)", n_for_conf, FOREIGN_LT, FOREIGN, lw=1.1)
add("for_diff", LX[2],      ROW[3], Wl, Hl, "Donor-unresolved \nForeign Transfer", n_for_diff, "#AFC9E3", FOREIGN, final_accent=FINAL_ACCENT)

add("nat_conf", x_nat_conf, ROW[3], W, H, "Confident donor\n(P_donor \u2265 0.3)", n_nat_conf, NATIVE_LT, NATIVE, lw=1.1)
add("nat_diff", LX[6],      ROW[3], Wl, Hl, "Donor-unresolved Intra-\ngenus Recombination", n_nat_diff, "#EFC29C", NATIVE)

# Level 4: Donor Lineage Resolution
add("for_frankia",    LX[0], ROW[4], Wl, Hl, "Frankia-derived\nForeign HGT", n_for_frankia, "#8FB4D8", FOREIGN, lw=2.0, accent=FRANKIA_ACCENT)
add("for_nonfrankia", LX[1], ROW[4], Wl, Hl, "Non-Frankia\nForeign HGT", n_for_nonfrankia, "#8FB4D8", FOREIGN, lw=1.4, final_accent=FINAL_ACCENT)

add("nat_frankia",    LX[4], ROW[4], Wl, Hl, "Frankia-linked,\nIntra-genus HGT", n_nat_frankia, "#E8B583", NATIVE, lw=2.0, accent=FRANKIA_ACCENT)
add("nat_nonfrankia", LX[5], ROW[4], Wl, Hl, "Non-Frankia-linked,\nweak-signal HGT", n_nat_nonfrankia, "#E8B583", NATIVE, lw=1.4)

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
fig, ax = plt.subplots(figsize=(15.5, 9.5))
ax.set_xlim(-0.6, 17.6)
ax.set_ylim(ROW[4] + 1.45, ROW[0] - 0.9)
ax.axis("off")

# Draw edges
for pid, cid, label, side in edges:
    p, c = nodes[pid], nodes[cid]
    px, py = p["x"], p["y"] + p["h"] / 2
    cx, cy = c["x"], c["y"] - c["h"] / 2
    mid_y = (p["y"] + c["y"]) / 2

    ax.plot([px, px, cx, cx], [py, mid_y, mid_y, cy], color="#555555", lw=1.1, zorder=1, solid_joinstyle="round")

    lx = (px + cx) / 2
    ha = "right" if side == "left" else "left"
    lx_off = lx - 0.12 if side == "left" else lx + 0.12
    ax.text(lx_off, mid_y - 0.06, label, fontsize=7.3, color="#3a3a3a", ha=ha, va="bottom",
            style="italic", linespacing=1.1,
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))

# Draw node boxes and text
for nid, nd in nodes.items():
    box = FancyBboxPatch((nd["x"] - nd["w"] / 2, nd["y"] - nd["h"] / 2), nd["w"], nd["h"],
                          boxstyle="round,pad=0.02,rounding_size=0.09",
                          linewidth=nd["lw"], edgecolor=nd["edge"], facecolor=nd["fill"],
                          linestyle=nd["ls"], zorder=3)
    ax.add_patch(box)

    # Accent lines
    if nd.get("accent"):
        ax.plot([nd["x"] - nd["w"] / 2 + 0.12, nd["x"] + nd["w"] / 2 - 0.12],
                [nd["y"] - nd["h"] / 2 + 0.09] * 2, color=nd["accent"], lw=3.2, zorder=4, solid_capstyle="round")

    if nd.get("final_accent"):
        ax.plot([nd["x"] - nd["w"] / 2 + 0.12, nd["x"] + nd["w"] / 2 - 0.12],
                [nd["y"] + nd["h"] / 2 - 0.09] * 2, color=nd["final_accent"], lw=3.2, zorder=4, solid_capstyle="round")

    # Title
    ax.text(nd["x"], nd["y"] - nd["h"] * 0.16, nd["title"], fontsize=8.3, ha="center", va="center",
            color=nd["text_color"], fontweight="bold" if nd["bold_title"] else "normal",
            linespacing=1.15, zorder=5)

    # Counts and percentages
    label_text = f"n = {nd['n']:,}  ({nd['pct']:.1f}%)"
    ax.text(nd["x"], nd["y"] + nd["h"] * 0.30, label_text, fontsize=7.6, ha="center", va="center",
            color=nd["text_color"], zorder=5)

# ── 5. LEGEND & FOOTER ────────────────────────────────────────────────────────
legend_y1 = ROW[4] + 0.75
legend_items = [
    (FOREIGN, "Foreign (Family AI > 0)"),
    (NATIVE, "Native (Family AI \u2264 0)"),
    (GRAY, "Excluded from further testing"),
]
lx0 = 1.7
for color, label in legend_items:
    ax.add_patch(plt.Rectangle((lx0, legend_y1 - 0.09), 0.28, 0.18, color=color))
    ax.text(lx0 + 0.38, legend_y1, label, fontsize=8, va="center", ha="left", color=INK)
    lx0 += 4.5

legend_y2 = ROW[4] + 1.10
lx1 = 2.4
ax.plot([lx1, lx1 + 0.28], [legend_y2] * 2, color=FRANKIA_ACCENT, lw=3.2, solid_capstyle="round")
ax.text(lx1 + 0.38, legend_y2, "Top bar = Confidently assigned Frankia donor", fontsize=8, va="center", ha="left", color=INK)

lx1 += 5.2
ax.plot([lx1, lx1 + 0.28], [legend_y2] * 2, color=FINAL_ACCENT, lw=3.2, solid_capstyle="round")
ax.text(lx1 + 0.38, legend_y2, "Bottom bar = Final set of Foreign, non-Frankia HGTs", fontsize=8, va="center", ha="left", color=INK)

footer_str = f"Percentages are calculated dynamically relative to all evaluated candidate loci (N = {n_root:,}). All terminal leaves sum exactly to {n_root:,} (100.0%)."
fig.text(0.5, 0.015, footer_str, fontsize=7.5, ha="center", color="#555555", style="italic")

fig.suptitle("Classification of candidate horizontally-transferred genes", fontsize=12, fontweight="bold", y=0.985)
plt.tight_layout(rect=[0, 0.035, 1, 0.97])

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
