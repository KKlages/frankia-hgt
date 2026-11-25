#!/usr/bin/env python3
"""
visualize_genome_hgt_v3.py
--------------------------
Circular genome map for Fig. 5a: BGCs and foreign HGT genes of one genome.

Version 3.4 (review round):
  * Font sizes scaled for the PRINTED size. The map is drawn on a 14-inch canvas and shrunk to
    a panel a few inches wide in the composite figure, so 10-pt text ends up at about 2 pt.
    --font-scale multiplies every font size, and after saving the script reports how large
    each text element will be when the panel is printed --panel-width inches wide.
  * Only BGCs that contain acquired genes are labelled (--label-all labels every BGC). This
    leaves room for the larger labels and keeps the panel on its message.
  * Real strand from the Bakta annotation (--bakta-tsv). Earlier versions drew an alternating
    placeholder pattern; without a Bakta table the strand ring is now left out, never faked.
  * Colour-blind-safe BGC colours (Paul Tol's "muted" scheme), "HGT gene" instead of
    "Confirmed HGT" in the legend, and no title or subtitle (the composite figure has a caption;
    --title brings them back).

Tracks (outer -> inner):
  1  BGC arcs, coloured by category
  2  foreign HGT genes: dark teal inside BGCs, amber outside; bar height = normalized family-level
     Alien Index on a fixed 0-1 scale
  3  CDS strand (+ / -), only with --bakta-tsv
The two rings are explained in the legend and the note below the map (no track labels, which
overlapped at the larger font size); the 10% scale arc is optional (--scale-bar).

Usage
  python3 visualize_genome_hgt_v3.py --strain GCF_023243045.1 \
      --bakta-tsv /data/kilian/stockholm_internship/paper_run/database/bakta_output/GCF_023243045.1/GCF_023243045.1.tsv \
      --font-scale 2.5 --panel-width 3.4
Output: genome_map_<strain>_reconciled.png (600 dpi) and .svg
"""

import argparse
import math
import os
import re
import sys
import warnings

import numpy as np
import pandas as pd
from Bio import SeqIO

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Arc
from matplotlib.transforms import offset_copy

warnings.filterwarnings("ignore", message="Mean of empty slice")

P = "/data/kilian/stockholm_internship/paper_run"
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--strain", default="GCF_023243045.1")
ap.add_argument("--faa", help="default: database/frankia_faas/<strain>.faa")
ap.add_argument("--bgc-tsv", default=f"{P}/bigscape_output/bigscape_summary/all_bgcs_mapped.tsv")
ap.add_argument("--master", default=f"{P}/phylogeny_part/category_tables/hgt_classified.csv")
ap.add_argument("--names", default=f"{P}/bigscape_output/bigscape_summary/genome_name_list_updated.txt")
ap.add_argument("--bakta-tsv", help="Bakta .tsv of the strain, for the real strand ring (omitted without it)")
ap.add_argument("--name", help="override the genome name shown in the centre")
ap.add_argument("--font-scale", type=float, default=2.5, help="multiplier for all font sizes (default 2.5)")
ap.add_argument("--panel-width", type=float, default=3.4,
                help="printed width of panel a in inches, used to report the final font sizes (default 3.4)")
ap.add_argument("--label-all", action="store_true", help="label every BGC, not only those with acquired genes")
ap.add_argument("--title", action="store_true", help="draw the title and subtitle")
ap.add_argument("--scale-bar", action="store_true",
                help="draw the 10%% scale arc at the bottom (off by default: it collides with labels near "
                     "6 o'clock, and the CDS count in the centre gives the scale)")
a = ap.parse_args()

TARGET_STRAIN = a.strain
FAA_PATH = a.faa or f"{P}/database/frankia_faas/{TARGET_STRAIN}.faa"
BGC_TSV, MASTER_HGT_CSV, NAMES_FILE = a.bgc_tsv, a.master, a.names
OUT_BASE = f"genome_map_{TARGET_STRAIN.replace(' ', '_')}_reconciled"
OUT_PNG, OUT_SVG = f"{OUT_BASE}.png", f"{OUT_BASE}.svg"
DPI = 600
FIG_IN = 14

# ── FONT SIZES (pt on the 14-inch canvas, before --font-scale) ───────────────
S = a.font_scale
TITLE_FS, SUBTITLE_FS = 18 * S, 12 * S
LABEL_FS = 10 * S          # BGC labels around the circle
CENTER_FS = 14 * S         # genome name in the centre
CENTER_SUB_FS = 11 * S     # "n CDS"
SCALE_FS = 10.5 * S        # scale-bar label
TRACK_FS = 9 * S           # track labels (BGC / HGT)
LEGEND_FS, LEGEND_TTL_FS = 11 * S, 12 * S
NOTE_FS = 10 * S           # star / bar-height note

# ── radii ────────────────────────────────────────────────────────────────────
R0, R_STRAND = 3.0, 3.2
R_HGT_BOT, R_HGT_TOP = 3.5, 5.8
R_BGC_BOT, R_BGC_TOP = 6.0, 6.6
R_LABEL_START, R_LABEL_END = 6.9, 8.2
R_MAX = 9.5

# ── colours: Paul Tol "muted" for BGC categories (colour-blind safe) ─────────
BGC_COLORS = {"PKS": "#332288", "NRPS": "#117733", "RiPP": "#88CCEE", "terpene": "#44AA99", "other": "#AA4499"}
HGT_IN_COLOR, HGT_OUT_COLOR = "#0E6655", "#D4AC0D"
AI_SCALE_MAX = 1.0
STRAND_FWD, STRAND_REV, BACKBONE_COL = "#2C3E50", "#AEB6BF", "#BFC9CA"
DONOR_PROB_CUTOFF = 0.30


def angle_of(idx, total):
    return math.pi / 2 - (idx / total) * 2 * math.pi


def polar_to_xy(r, theta):
    return r * math.cos(theta), r * math.sin(theta)


def _resolve_bgc_category(cat_str):
    for key in BGC_COLORS:
        if key.lower() in str(cat_str).lower():
            return key
    return "other"


def _base(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


def _updated_name(accession, fallback):
    if a.name:
        return a.name
    if os.path.exists(NAMES_FILE):
        for line in open(NAMES_FILE):
            parts = re.split(r"\t|,", line.strip(), maxsplit=1)
            if len(parts) == 2 and _base(parts[0]) == _base(accession):
                return parts[1].strip()
    else:
        print(f"  ! {NAMES_FILE} not found - using genome_name from {BGC_TSV}")
    return fallback


# ── 1. genome baseline ───────────────────────────────────────────────────────
print("[1/6] Loading genomic baseline from FAA ...")
if not os.path.exists(FAA_PATH):
    sys.exit(f"FAA not found: {FAA_PATH}")
locus_to_idx = {}
for idx, rec in enumerate(SeqIO.parse(FAA_PATH, "fasta")):
    locus_to_idx[rec.id.split("|")[-1]] = idx
total_genes = len(locus_to_idx)
if total_genes == 0:
    sys.exit("No genes found in the FAA file.")
print(f"  {total_genes:,} genes indexed.")

# ── 2. BGCs ──────────────────────────────────────────────────────────────────
print("[2/6] Loading BGC data ...")
bgc_df = pd.read_csv(BGC_TSV, sep="\t")
mask = bgc_df["genome_name"].astype(str).str.contains(TARGET_STRAIN, case=False, na=False, regex=False)
if not mask.any():
    mask = bgc_df["genome_id"].astype(str).str.contains(TARGET_STRAIN, case=False, na=False, regex=False)
if not mask.any():
    sys.exit(f"'{TARGET_STRAIN}' not found in {BGC_TSV}")
genome_id = bgc_df[mask].iloc[0]["genome_id"]
genome_name = _updated_name(genome_id, bgc_df[mask].iloc[0]["genome_name"])
genome_bgcs = bgc_df[mask].copy()
print(f"  {genome_name} ({genome_id}) - {len(genome_bgcs)} BGC rows")

# ── 3. map BGCs ──────────────────────────────────────────────────────────────
print("[3/6] Mapping BGCs via GBK files ...")
bgc_regions = []
for _, row in genome_bgcs.iterrows():
    if not os.path.exists(row["gbk_path"]):
        continue
    rec = SeqIO.read(row["gbk_path"], "genbank")
    indices = [locus_to_idx[f.qualifiers["locus_tag"][0]] for f in rec.features
               if f.type == "CDS" and "locus_tag" in f.qualifiers and f.qualifiers["locus_tag"][0] in locus_to_idx]
    if indices:
        bgc_regions.append({"start_idx": min(indices), "end_idx": max(indices),
                            "category": _resolve_bgc_category(row["category"]),
                            "product": str(row["product"]), "id": row["bgc_id"]})
print(f"  {len(bgc_regions)}/{len(genome_bgcs)} BGCs mapped.")
bgc_gene_set = set()
for b in bgc_regions:
    bgc_gene_set.update(range(b["start_idx"], b["end_idx"] + 1))

# ── 4. HGT genes ─────────────────────────────────────────────────────────────
print("[4/6] Loading foreign HGT genes ...")
if not os.path.exists(MASTER_HGT_CSV):
    sys.exit(f"Master HGT table not found: {MASTER_HGT_CSV}")
hgt_master_df = pd.read_csv(MASTER_HGT_CSV, low_memory=False)
hgt_master_df["HGT_gene"] = pd.to_numeric(hgt_master_df["HGT_gene"], errors="coerce")
g_hgt = hgt_master_df[hgt_master_df["Genome"] == genome_id].copy()

hgt_in_bgc, hgt_out_bgc = [], []
for _, row in g_hgt.iterrows():
    lt = str(row["Protein"]).strip()
    if lt not in locus_to_idx or row["HGT_gene"] != 1:
        continue
    donor_prob = float(row["Donor_Transfer_Probability"]) if pd.notna(row["Donor_Transfer_Probability"]) else 0.0
    resolved = donor_prob >= DONOR_PROB_CUTOFF
    ai_value = float(row["Norm_Alien_Index_Family"]) if pd.notna(row["Norm_Alien_Index_Family"]) else 0.0
    gi = locus_to_idx[lt]
    entry = {"index": gi, "Norm_Alien_Index_Family": ai_value, "resolved": resolved}
    (hgt_in_bgc if gi in bgc_gene_set else hgt_out_bgc).append(entry)

cols = ["index", "Norm_Alien_Index_Family", "resolved"]
hgt_in_df, hgt_out_df = pd.DataFrame(hgt_in_bgc, columns=cols), pd.DataFrame(hgt_out_bgc, columns=cols)
for b in bgc_regions:
    sub = hgt_in_df[(hgt_in_df["index"] >= b["start_idx"]) & (hgt_in_df["index"] <= b["end_idx"])]
    b["hgt_count"] = len(sub)
n_res = int(pd.concat([hgt_in_df, hgt_out_df])["resolved"].sum()) if len(hgt_in_df) + len(hgt_out_df) else 0
print(f"  {len(hgt_in_df)} HGT genes inside BGCs, {len(hgt_out_df)} outside ({n_res} with a resolved donor).")

# ── 5. strand ────────────────────────────────────────────────────────────────
print("[5/6] Strand data ...")
strand_arr = None
if a.bakta_tsv and os.path.exists(a.bakta_tsv):
    strand_of = {}
    for line in open(a.bakta_tsv):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) > 5 and f[1].lower() == "cds":
            strand_of[f[5]] = 1 if f[4] == "+" else -1
    order = sorted(locus_to_idx, key=locus_to_idx.get)
    strand_arr = np.array([strand_of.get(lt, 0) for lt in order])
    print(f"  strand known for {int((strand_arr != 0).sum()):,} of {total_genes:,} genes")
else:
    print("  no --bakta-tsv: strand ring omitted")

# ── 6. draw ──────────────────────────────────────────────────────────────────
print("[6/6] Rendering figure ...")
fig = plt.figure(figsize=(FIG_IN, FIG_IN), facecolor="white")
ax = fig.add_subplot(111, aspect="equal")
ax.set_xlim(-R_MAX, R_MAX)
ax.set_ylim(-R_MAX, R_MAX)
ax.axis("off")
ax.add_patch(plt.Circle((0, 0), R_BGC_BOT - 0.05, fill=False, edgecolor=BACKBONE_COL, linewidth=2.5))

if strand_arr is not None:
    for i in range(0, total_genes, max(1, total_genes // 800)):
        s = strand_arr[i]
        if s == 0:
            continue
        theta = angle_of(i, total_genes)
        r_in, r_out = (R0 + 0.05, R_STRAND - 0.05) if s == 1 else (R_STRAND - 0.15, R0 + 0.15)
        (x0, y0), (x1, y1) = polar_to_xy(r_in, theta), polar_to_xy(r_out, theta)
        ax.plot([x0, x1], [y0, y1], color=STRAND_FWD if s == 1 else STRAND_REV, lw=0.35, alpha=0.55)


def draw_hgt_ring(df_in, df_out, r_bot, r_top):
    span = r_top - r_bot
    bw = (2 * math.pi / total_genes) * 2.0
    for df_sub, color in ((df_out, HGT_OUT_COLOR), (df_in, HGT_IN_COLOR)):
        for _, row in df_sub.iterrows():
            val = min(row["Norm_Alien_Index_Family"], AI_SCALE_MAX)
            if val <= 0:
                continue
            theta = angle_of(int(row["index"]), total_genes)
            (x0, y0), (x1, y1) = polar_to_xy(r_bot, theta), polar_to_xy(r_bot + val / AI_SCALE_MAX * span, theta)
            ax.plot([x0, x1], [y0, y1], color=color, lw=max(0.8, bw * 55), alpha=0.85,
                    solid_capstyle="round", zorder=3)


draw_hgt_ring(hgt_in_df, hgt_out_df, R_HGT_BOT, R_HGT_TOP)
ax.add_patch(plt.Circle((0, 0), R_HGT_BOT + 0.5 * (R_HGT_TOP - R_HGT_BOT), fill=False,
                        edgecolor="#EDEDED", linewidth=0.4, linestyle=":", zorder=1))
for r in (R_HGT_BOT, R_HGT_TOP, R_BGC_BOT):
    ax.add_patch(plt.Circle((0, 0), r, fill=False, edgecolor="#E8E8E8", linewidth=0.5))

MIN_ARC_DEG = 0.4
for b in bgc_regions:
    deg_start = math.degrees(angle_of(b["end_idx"], total_genes))
    deg_end = math.degrees(angle_of(b["start_idx"], total_genes))
    if deg_end - deg_start < MIN_ARC_DEG:
        mid = (deg_start + deg_end) / 2
        deg_start, deg_end = mid - MIN_ARC_DEG / 2, mid + MIN_ARC_DEG / 2
    r_mid = (R_BGC_BOT + R_BGC_TOP) / 2
    ax.add_patch(Arc((0, 0), 2 * r_mid, 2 * r_mid, theta1=deg_start, theta2=deg_end,
                     color=BGC_COLORS.get(b["category"], BGC_COLORS["other"]),
                     linewidth=(R_BGC_TOP - R_BGC_BOT) * 55, capstyle="butt"))
    for r_edge in (R_BGC_BOT, R_BGC_TOP):
        ax.add_patch(Arc((0, 0), 2 * r_edge, 2 * r_edge, theta1=deg_start, theta2=deg_end,
                         color="black", linewidth=0.4, capstyle="butt"))

# labels: only BGCs with acquired genes unless --label-all; spread vertically per side
_in_per_unit = 0.77 * FIG_IN / (2 * R_MAX)
LINE_DY = 1.25 * LABEL_FS / 72 / _in_per_unit
label_entries = []
for b in bgc_regions:
    if not a.label_all and b["hgt_count"] == 0:
        continue
    theta = angle_of((b["start_idx"] + b["end_idx"]) / 2, total_genes)
    label_entries.append({"theta": theta, "bgc": b, "has_hgt": b["hgt_count"] > 0,
                          "side": 1 if math.cos(theta) >= 0 else -1, "y": R_LABEL_END * math.sin(theta)})


def _spread(entries, min_dy, n_iter=300):
    entries.sort(key=lambda e: -e["y"])
    for _ in range(n_iter):
        moved = False
        for e1, e2 in zip(entries, entries[1:]):
            overlap = min_dy - (e1["y"] - e2["y"])
            if overlap > 1e-6:
                e1["y"] += overlap / 2
                e2["y"] -= overlap / 2
                moved = True
        if not moved:
            break


for side in (1, -1):
    _spread([e for e in label_entries if e["side"] == side], LINE_DY)

for entry in label_entries:
    b, th, side, yT = entry["bgc"], entry["theta"], entry["side"], entry["y"]
    xT = side * max(math.sqrt(max(R_LABEL_END ** 2 - yT ** 2, 0.0)), 0.35)
    (xL0, yL0), (xL1, yL1) = polar_to_xy(R_BGC_TOP + 0.05, th), polar_to_xy(R_LABEL_START, th)
    lw, lc = (1.4, "#1A5276") if entry["has_hgt"] else (0.7, "#566573")
    ax.plot([xL0, xL1], [yL0, yL1], color=lc, lw=lw, zorder=5)
    ax.plot([xL1, xT - side * 0.1], [yL1, yT], color=lc, lw=lw, zorder=5, linestyle="--")
    prod = b["product"] if len(b["product"]) <= 22 else b["product"][:20] + "..."
    ax.text(xT, yT, prod + (f" \u2605{b['hgt_count']}" if b["hgt_count"] else ""),
            ha="left" if side == 1 else "right", va="center", fontsize=LABEL_FS,
            fontweight="bold" if entry["has_hgt"] else "normal",
            color="#1A5276" if entry["has_hgt"] else "#2C3E50", zorder=6, fontfamily="sans-serif")

# scale bar (optional)
SCALE_FRAC = 0.10
if a.scale_bar:
  sb_center, sb_half, R_SB = -math.pi / 2, math.pi * SCALE_FRAC, R_MAX - 0.5
  xs, ys = zip(*[polar_to_xy(R_SB, t) for t in np.linspace(sb_center - sb_half, sb_center + sb_half, 60)])
  ax.plot(xs, ys, color="#2C3E50", lw=2.5, solid_capstyle="round", zorder=7)
  for th in (sb_center - sb_half, sb_center + sb_half):
      (x0, y0), (x1, y1) = polar_to_xy(R_SB - 0.18, th), polar_to_xy(R_SB + 0.18, th)
      ax.plot([x0, x1], [y0, y1], color="#2C3E50", lw=2.0, zorder=7)
  xsc, ysc = polar_to_xy(R_SB - 0.45, sb_center)
  ax.text(xsc, ysc, f"{int(total_genes * SCALE_FRAC):,} genes (10 %)", ha="center", va="top",
          fontsize=SCALE_FS, color="#2C3E50", fontfamily="sans-serif")

ax.text(0, 0.45, genome_name, ha="center", va="center", fontsize=CENTER_FS, fontweight="bold", color="#1B2631")
ax.text(0, -0.6, f"{total_genes:,} CDS", ha="center", va="center", fontsize=CENTER_SUB_FS, color="#5D6D7E")


ax.text(0.5, 0, "\u2605 = number of foreign HGT genes inside the BGC   \u2022   bar height = normalized Alien Index (0\u20131)",
        ha="center", va="top", fontsize=NOTE_FS, color="#5D6D7E", style="italic",
        transform=offset_copy(ax.transAxes, fig=fig, y=-4, units="points"))

handles = [mpatches.Patch(facecolor=c, edgecolor="black", linewidth=0.5, label=cat) for cat, c in BGC_COLORS.items()]
handles += [Line2D([0], [0], color=HGT_IN_COLOR, lw=4, label="HGT gene inside BGC"),
            Line2D([0], [0], color=HGT_OUT_COLOR, lw=4, label="HGT gene outside BGC")]
if strand_arr is not None:
    handles += [Line2D([0], [0], color=STRAND_FWD, lw=2, label="+ strand CDS"),
                Line2D([0], [0], color=STRAND_REV, lw=2, label="\u2212 strand CDS")]
ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0),
          bbox_transform=offset_copy(ax.transAxes, fig=fig, y=-(4 + NOTE_FS * 1.6 + 8), units="points"),
          ncol=2, fontsize=LEGEND_FS, frameon=False, handlelength=1.4, labelspacing=0.45, columnspacing=1.8)

if a.title:
    fig.text(0.5, 0.97, f"Circular genome map \u2014 {genome_name}", ha="center", va="top",
             fontsize=TITLE_FS, fontweight="bold", color="#1B2631")
    fig.text(0.5, 0.945, "Biosynthetic gene clusters (BGCs) and foreign HGT genes", ha="center", va="top",
             fontsize=SUBTITLE_FS, color="#5D6D7E")

plt.savefig(OUT_PNG, dpi=DPI, bbox_inches="tight", facecolor="white")
plt.savefig(OUT_SVG, bbox_inches="tight", facecolor="white")
plt.close()

# report the printed font sizes
try:
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    w_in = Image.open(OUT_PNG).size[0] / DPI
    f = a.panel_width / w_in
    print(f"\nSaved {OUT_PNG} ({DPI} dpi) and {OUT_SVG}; canvas {w_in:.1f} in wide.")
    print(f"Printed {a.panel_width} in wide (scale {f:.2f}), the text will be:")
    for lab, size in (("BGC labels", LABEL_FS), ("legend", LEGEND_FS), ("genome name", CENTER_FS),
                      ("note", NOTE_FS)):
        print(f"  {lab:18s} {size * f:4.1f} pt" + ("   <- below 6 pt, raise --font-scale" if size * f < 6 else ""))
except Exception as e:
    print(f"Saved {OUT_PNG} and {OUT_SVG} (size check skipped: {e})")
