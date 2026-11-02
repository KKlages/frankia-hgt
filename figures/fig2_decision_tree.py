#!/usr/bin/env python3
"""
visualize_genome_hgt_v3.py
--------------------------
Paper-quality circular genome map (Nature/Science style).
Version 3: Updated to plot strictly reconciled HGTs (prob >= 0.30) from AleRax.
Version 3.1: Merged the in-BGC / out-of-BGC HGT tracks into a single ring.
             Bar height now reflects Norm_Alien_Index_Family on one shared
             scale, so the two categories are directly comparable; colour
             still encodes in-BGC (teal) vs. out-of-BGC (amber). Since a
             gene can only ever be in one category, bars never collide at
             the same angle.
Version 3.2: HGT membership redefined — a gene is now an HGT candidate iff
             HGT_gene == 1 (previously Total_Transfer_Probability >= 0.30,
             which was the wrong column for this decision). Donor confidence
             (Confirmed_donor via donor_species vs. Suspected donor via
             best_blast_hit_species, split at Donor_Transfer_Probability >=
             0.30) is now tracked per gene for consistency with the linear
             BGC plots, though this ring does not yet style by it.
Version 3.3: Larger fonts throughout (FONT SIZES block); headline is 18 pt,
             identical to the linear BGC plots (TITLE_FS there, TITLE_PT /
             CIRC_TITLE_PT in make_composite_figure.py). Legend moved below
             the map so the larger legend cannot cover BGC labels. Genome name
             taken from the updated name list. Also saves an SVG for the
             vector composite figure.

Tracks (outer → inner):
  Track 1 (outermost) : BGC arcs, colour-coded by category
  Track 2             : Reconciled HGT candidates (merged ring) — dark teal
                         bars = inside BGCs, amber bars = outside BGCs,
                         height ∝ normalized alien index on a shared scale
  Track 3 (innermost)  : CDS strand (+ forward / − reverse), tick marks

Annotation:
  • BGC labels with leader lines, spread vertically per side (no overlap)
  • Scale bar
  • Compact, journal-ready legend

Output: 600 dpi PNG + SVG
"""

import os
import re
import sys
import math
import warnings
import numpy as np
import pandas as pd
from Bio import SeqIO

# Set up headless matplotlib before importing pyplot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import Arc
from matplotlib.lines import Line2D
from matplotlib.transforms import offset_copy

# Suppress harmless NumPy warnings for empty slices in sliding windows
warnings.filterwarnings("ignore", message="Mean of empty slice")

# ─────────────────────────── CONFIGURATION ───────────────────────────────────
TARGET_STRAIN  = "GCF_023243045.1"
FAA_PATH       = f"/data/kilian/stockholm_internship/paper_run/database/frankia_faas/{TARGET_STRAIN}.faa"
BGC_TSV        = "/data/kilian/stockholm_internship/paper_run/bigscape_output/bigscape_summary/all_bgcs_mapped.tsv"
MASTER_HGT_CSV = "/data/kilian/stockholm_internship/paper_run/phylogeny_part/category_tables/hgt_classified.csv"
NAMES_FILE     = "/data/kilian/stockholm_internship/paper_run/bigscape_output/bigscape_summary/genome_name_list_updated.txt"
GENOME_NAME_OVERRIDE = None    # e.g. "Dd1_Dg_nod" to force the displayed name
OUT_BASE       = f"genome_map_{TARGET_STRAIN.replace(' ', '_')}_reconciled"
OUT_PNG        = f"{OUT_BASE}.png"
OUT_SVG        = f"{OUT_BASE}.svg"   # used by make_composite_figure.py (vector)

DPI = 600

# ── FONT SIZES (pt) ──────────────────────────────────────────────────────────
TITLE_FS      = 18     # headline; same as TITLE_FS in visualize_linear_bgcs.py
SUBTITLE_FS   = 12
LABEL_FS      = 10     # BGC labels around the circle
CENTER_FS     = 14     # genome name in the centre
CENTER_SUB_FS = 11     # "n CDS"
SCALE_FS      = 10.5   # scale-bar label
TRACK_FS      = 9      # track labels (BGC / HGT)
LEGEND_FS     = 11
LEGEND_TTL_FS = 12
NOTE_FS       = 10     # star / bar-height note

# ── Radii (single merged HGT ring, using the space of the former two rings) ──
R0 = 3.0              # inner white space
R_STRAND = 3.2         # ± strand tick ring outer edge
R_HGT_BOT = 3.5         # merged HGT ring inner edge
R_HGT_TOP = 5.8         # merged HGT ring outer edge
R_BGC_BOT = 6.0        # BGC arc inner edge
R_BGC_TOP = 6.6        # BGC arc outer edge
R_LABEL_START = 6.9    # leader-line start radius
R_LABEL_END = 8.2      # label anchor radius
R_MAX = 9.5            # axis clip

# ── Palette (muted, journal-friendly) ────────────────────────────────────────
BGC_COLORS = {
    "PKS":      "#C0392B",  # muted red
    "NRPS":     "#2471A3",  # steel blue
    "RiPP":     "#1E8449",  # forest green
    "terpene":  "#B7770D",  # ochre
    "other":    "#6C3483",  # grape
}
HGT_IN_COLOR  = "#0E6655"   # dark teal – inside BGC
HGT_OUT_COLOR = "#D4AC0D"   # amber – outside BGC
AI_SCALE_MAX  = 1.0         # Norm_Alien_Index_Family is already normalized to [0, 1];
                            # bar height is scaled against this fixed ceiling (NOT the
                            # observed max) so heights stay comparable across genomes/figures
STRAND_FWD    = "#2C3E50"   # dark slate – forward strand
STRAND_REV    = "#AEB6BF"   # light grey – reverse strand
BACKBONE_COL  = "#BFC9CA"   # chromosome ring

# ─────────────────────────── HELPERS ─────────────────────────────────────────
def angle_of(idx, total):
    """Gene index → radians, starting North (π/2), clockwise."""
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
    """Name from the updated name list (same as the linear BGC plots), else fallback."""
    if GENOME_NAME_OVERRIDE:
        return GENOME_NAME_OVERRIDE
    if os.path.exists(NAMES_FILE):
        for line in open(NAMES_FILE):
            parts = re.split(r"\t|,", line.strip(), maxsplit=1)
            if len(parts) == 2 and _base(parts[0]) == _base(accession):
                return parts[1].strip()
    else:
        print(f"  ⚠ {NAMES_FILE} not found – using genome_name from {BGC_TSV}")
    return fallback

# ─────────────────────────── STEP 1 – GENOME BASELINE ────────────────────────
print(f"[1/6] Loading genomic baseline from FAA …")
if not os.path.exists(FAA_PATH):
    sys.exit(f"❌ FAA not found: {FAA_PATH}")

locus_to_idx = {}
for idx, rec in enumerate(SeqIO.parse(FAA_PATH, "fasta")):
    lt = rec.id.split("|")[-1]
    locus_to_idx[lt] = idx

total_genes = len(locus_to_idx)
if total_genes == 0:
    sys.exit("❌ No genes found in the FAA file.")
print(f"  {total_genes:,} genes indexed.")

# ─────────────────────────── STEP 2 – BGC DATA ───────────────────────────────
print("[2/6] Loading BGC data …")
bgc_df = pd.read_csv(BGC_TSV, sep="\t")

mask = bgc_df["genome_name"].str.contains(TARGET_STRAIN, case=False, na=False)
if not mask.any():
    mask = bgc_df["genome_id"].str.contains(TARGET_STRAIN, case=False, na=False)
if not mask.any():
    sys.exit(f"❌ '{TARGET_STRAIN}' not found in {BGC_TSV}")

genome_id = bgc_df[mask].iloc[0]["genome_id"]
genome_name = _updated_name(genome_id, bgc_df[mask].iloc[0]["genome_name"])
genome_bgcs = bgc_df[mask].copy()
print(f"  {genome_name} ({genome_id}) – {len(genome_bgcs)} BGC rows")

# ─────────────────────────── STEP 3 – MAP BGCs ───────────────────────────────
print("[3/6] Mapping BGCs via GBK files …")
bgc_regions = []
for _, row in genome_bgcs.iterrows():
    gbk_path = row["gbk_path"]
    if not os.path.exists(gbk_path):
        continue
    rec = SeqIO.read(gbk_path, "genbank")
    indices = []
    for feat in rec.features:
        if feat.type == "CDS" and "locus_tag" in feat.qualifiers:
            lt = feat.qualifiers["locus_tag"][0]
            if lt in locus_to_idx:
                indices.append(locus_to_idx[lt])
    if indices:
        bgc_regions.append({
            "start_idx": min(indices),
            "end_idx":   max(indices),
            "category":  _resolve_bgc_category(row["category"]),
            "product":   str(row["product"]),
            "id":        row["bgc_id"],
        })

print(f"  {len(bgc_regions)}/{len(genome_bgcs)} BGCs mapped.")

bgc_gene_set = set()
for b in bgc_regions:
    bgc_gene_set.update(range(b["start_idx"], b["end_idx"] + 1))

# ─────────────────────────── STEP 4 – HGT DATA ───────────────────────────────
print("[4/6] Loading reconciled HGT candidates …")
if not os.path.exists(MASTER_HGT_CSV):
    sys.exit(f"❌ Error: Master HGT summary table not found at: {MASTER_HGT_CSV}")

hgt_master_df = pd.read_csv(MASTER_HGT_CSV)
hgt_master_df["HGT_gene"] = pd.to_numeric(hgt_master_df["HGT_gene"], errors="coerce")

DONOR_PROB_CUTOFF = 0.30  # threshold on Donor_Transfer_Probability for Confirmed_donor vs Suspected donor

# Filter HGT candidates strictly belonging to this host genome
g_hgt = hgt_master_df[hgt_master_df['Genome'] == genome_id].copy()

hgt_in_bgc, hgt_out_bgc = [], []
for _, row in g_hgt.iterrows():
    lt = str(row["Protein"]).strip()
    if lt not in locus_to_idx:
        continue

    # HGT membership is now the HGT_gene flag itself, not a probability threshold.
    if row["HGT_gene"] != 1:
        continue

    # Donor confidence: Confirmed_donor (named via donor_species) if the donor-specific
    # transfer probability clears the cutoff, else Suspected donor (named via
    # best_blast_hit_species). Not used for ring styling here, but carried through
    # for QC / future use and kept consistent with the linear BGC plots.
    donor_prob = float(row["Donor_Transfer_Probability"]) if pd.notna(row["Donor_Transfer_Probability"]) else 0.0
    if donor_prob >= DONOR_PROB_CUTOFF:
        donor_confidence = "Confirmed_donor"
        donor_name = row["donor_species"] if pd.notna(row["donor_species"]) else "Unknown"
    else:
        donor_confidence = "Suspected donor"
        donor_name = row["best_blast_hit_species"] if pd.notna(row["best_blast_hit_species"]) else "Unknown"

    # Fallback keeps the same [0, 1] normalized scale as Norm_Alien_Index_Family
    ai_value = float(row["Norm_Alien_Index_Family"]) if pd.notna(row["Norm_Alien_Index_Family"]) else 0.0
    gi = locus_to_idx[lt]
    entry = {
        "index": gi,
        "Norm_Alien_Index_Family": ai_value,
        "donor_confidence": donor_confidence,
        "donor_name": donor_name,
    }

    if gi in bgc_gene_set:
        hgt_in_bgc.append(entry)
    else:
        hgt_out_bgc.append(entry)

hgt_in_df = pd.DataFrame(hgt_in_bgc, columns=["index", "Norm_Alien_Index_Family", "donor_confidence", "donor_name"])
hgt_out_df = pd.DataFrame(hgt_out_bgc, columns=["index", "Norm_Alien_Index_Family", "donor_confidence", "donor_name"])

for b in bgc_regions:
    sub = hgt_in_df[(hgt_in_df["index"] >= b["start_idx"]) & (hgt_in_df["index"] <= b["end_idx"])] if not hgt_in_df.empty else pd.DataFrame(columns=["index", "Norm_Alien_Index_Family"])
    b["hgt_count"] = len(sub)
    b["max_ai"] = sub["Norm_Alien_Index_Family"].max() if not sub.empty else 0

n_confirmed = (pd.concat([hgt_in_df, hgt_out_df])["donor_confidence"] == "Confirmed_donor").sum() if (len(hgt_in_df) + len(hgt_out_df)) else 0
n_suspected = (len(hgt_in_df) + len(hgt_out_df)) - n_confirmed
print(f"  {len(hgt_in_df)} HGT genes inside BGCs, {len(hgt_out_df)} outside "
      f"({n_confirmed} Confirmed_donor, {n_suspected} Suspected donor).")

# ─────────────────────────── STEP 5 – STRAND DATA ────────────────────────────
print("[5/6] Preparing strand data placeholder …")
# Mock alternating strands since GBK track is not being loaded for strand verification
strand_arr = np.where(np.arange(total_genes) % 2 == 0, 1, -1)

# ─────────────────────────── STEP 6 – DRAW ───────────────────────────────────
print("[6/6] Rendering figure …")
fig = plt.figure(figsize=(14, 14), facecolor="white")
ax = fig.add_subplot(111, aspect="equal")
ax.set_xlim(-R_MAX, R_MAX)
ax.set_ylim(-R_MAX, R_MAX)
ax.axis("off")

# Chromosome backbone
backbone = plt.Circle((0, 0), R_BGC_BOT - 0.05, fill=False, edgecolor=BACKBONE_COL, linewidth=2.5)
ax.add_patch(backbone)

# Strand ticks
TICK_STEP = max(1, total_genes // 800)
for i in range(0, total_genes, TICK_STEP):
    theta = angle_of(i, total_genes)
    strand = strand_arr[i]
    r_in = R0 + 0.05 if strand == 1 else R_STRAND - 0.15
    r_out = R_STRAND - 0.05 if strand == 1 else R0 + 0.15
    col = STRAND_FWD if strand == 1 else STRAND_REV
    x0, y0 = polar_to_xy(r_in, theta)
    x1, y1 = polar_to_xy(r_out, theta)
    ax.plot([x0, x1], [y0, y1], color=col, lw=0.35, alpha=0.55, solid_capstyle="round")

# ── HGT bars — single merged ring ────────────────────────────────────────────
# Both categories share one radial span and are scaled against the FIXED
# ceiling AI_SCALE_MAX = 1.0 (the alien index is already normalized to [0, 1]),
# not against whichever value happens to be largest in this genome's data.
# That keeps bar heights meaningful and comparable across different genomes /
# figures. A gene is never both in and out of a BGC at once, so bars from the
# two categories never land on the same angle / collide.
def draw_hgt_ring_merged(df_in, df_out, r_bot, r_top, color_in, color_out, scale_max=AI_SCALE_MAX):
    if df_in.empty and df_out.empty:
        return
    span = r_top - r_bot
    bw = (2 * math.pi / total_genes) * 2.0
    n_clamped = 0

    def _plot(df_sub, color):
        nonlocal n_clamped
        for _, row in df_sub.iterrows():
            val = row["Norm_Alien_Index_Family"]
            if val <= 0:
                continue
            if val > scale_max:
                n_clamped += 1
                val = scale_max
            theta = angle_of(int(row["index"]), total_genes)
            h = (val / scale_max) * span
            x0, y0 = polar_to_xy(r_bot, theta)
            x1, y1 = polar_to_xy(r_bot + h, theta)
            ax.plot([x0, x1], [y0, y1], color=color, lw=max(0.8, bw * 55), alpha=0.85,
                     solid_capstyle="round", zorder=3)

    _plot(df_out, color_out)
    _plot(df_in, color_in)
    if n_clamped:
        print(f"  ⚠ {n_clamped} HGT value(s) exceeded AI_SCALE_MAX={scale_max} and were clamped — check input data.")

draw_hgt_ring_merged(hgt_in_df, hgt_out_df, R_HGT_BOT, R_HGT_TOP, HGT_IN_COLOR, HGT_OUT_COLOR)

# 50%-of-scale (i.e. alien index = 0.5) reference guide inside the merged ring
r_half = R_HGT_BOT + 0.5 * (R_HGT_TOP - R_HGT_BOT)
ax.add_patch(plt.Circle((0, 0), r_half, fill=False, edgecolor="#EDEDED", linewidth=0.4, linestyle=":", zorder=1))

# Ring separators
for r in [R_HGT_BOT, R_HGT_TOP, R_BGC_BOT]:
    ax.add_patch(plt.Circle((0, 0), r, fill=False, edgecolor="#E8E8E8", linewidth=0.5))

# BGC arcs
MIN_ARC_DEG = 0.4
for b in bgc_regions:
    th_start = angle_of(b["start_idx"], total_genes)
    th_end = angle_of(b["end_idx"], total_genes)

    deg_start = math.degrees(th_end)
    deg_end   = math.degrees(th_start)

    arc_span  = deg_end - deg_start
    if arc_span < MIN_ARC_DEG:
        mid = (deg_start + deg_end) / 2
        deg_start = mid - MIN_ARC_DEG / 2
        deg_end   = mid + MIN_ARC_DEG / 2

    col = BGC_COLORS.get(b["category"], BGC_COLORS["other"])
    r_mid = (R_BGC_BOT + R_BGC_TOP) / 2
    thickness = R_BGC_TOP - R_BGC_BOT

    arc = Arc((0, 0), 2 * r_mid, 2 * r_mid,
              angle=0, theta1=deg_start, theta2=deg_end,
              color=col, linewidth=thickness * 55, capstyle="butt")
    ax.add_patch(arc)

    for r_edge in [R_BGC_BOT, R_BGC_TOP]:
        edge_arc = Arc((0, 0), 2 * r_edge, 2 * r_edge,
                       angle=0, theta1=deg_start, theta2=deg_end,
                       color="black", linewidth=0.4, capstyle="butt")
        ax.add_patch(edge_arc)

# BGC labels with anti-overlap.
# Labels are split into a left and a right column; within each column they are
# spread out VERTICALLY by at least one text line, which is what matters for
# horizontal text (an angular gap alone lets labels collide near 12 and 6 o'clock).
_in_per_unit = min(0.775, 0.77) * 14 / (2 * R_MAX)          # axes inches per data unit
LINE_DY = 1.25 * LABEL_FS / 72 / _in_per_unit              # one text line in data units

label_entries = []
for b in bgc_regions:
    mid_idx = (b["start_idx"] + b["end_idx"]) / 2
    theta = angle_of(mid_idx, total_genes)
    label_entries.append({
        "theta": theta,
        "bgc": b,
        "has_hgt": b["hgt_count"] > 0,
        "side": 1 if math.cos(theta) >= 0 else -1,
        "y": R_LABEL_END * math.sin(theta),
    })

def _spread(entries, min_dy, n_iter=200):
    """Push neighbouring labels apart until every pair is >= min_dy apart."""
    entries.sort(key=lambda e: -e["y"])
    for _ in range(n_iter):
        moved = False
        for a, b in zip(entries, entries[1:]):
            overlap = min_dy - (a["y"] - b["y"])
            if overlap > 1e-6:
                a["y"] += overlap / 2
                b["y"] -= overlap / 2
                moved = True
        if not moved:
            break

for side in (1, -1):
    _spread([e for e in label_entries if e["side"] == side], LINE_DY)

for entry in label_entries:
    b = entry["bgc"]
    orig_th = entry["theta"]
    side = entry["side"]
    yT = entry["y"]
    xT = side * max(math.sqrt(max(R_LABEL_END ** 2 - yT ** 2, 0.0)), 0.35)

    xL0, yL0 = polar_to_xy(R_BGC_TOP + 0.05, orig_th)
    xL1, yL1 = polar_to_xy(R_LABEL_START,    orig_th)

    lw = 1.2 if entry["has_hgt"] else 0.6
    lc = "#1A5276" if entry["has_hgt"] else "#566573"

    ax.plot([xL0, xL1], [yL0, yL1], color=lc, lw=lw, zorder=5)
    ax.plot([xL1, xT - side * 0.1], [yL1, yT], color=lc, lw=lw, zorder=5, linestyle="--")

    prod = b["product"]
    if len(prod) > 22:
        prod = prod[:20] + "…"
    hgt_tag = f" ★{b['hgt_count']}" if b["hgt_count"] > 0 else ""
    label_txt = f"{prod}{hgt_tag}"

    fw  = "bold" if entry["has_hgt"] else "normal"
    col_txt = "#1A5276" if entry["has_hgt"] else "#2C3E50"

    ax.text(xT, yT, label_txt, ha="left" if side == 1 else "right", va="center",
            fontsize=LABEL_FS, fontweight=fw, color=col_txt, zorder=6,
            fontfamily="sans-serif")

# Scale bar
SCALE_FRAC = 0.10
scale_genes = int(total_genes * SCALE_FRAC)
scale_label = f"{scale_genes:,} genes (10 %)"
sb_center_theta = -math.pi / 2
sb_half = math.pi * SCALE_FRAC
sb_th1 = sb_center_theta - sb_half
sb_th2 = sb_center_theta + sb_half
R_SCALEBAR = R_MAX - 0.5

pts = [polar_to_xy(R_SCALEBAR, t) for t in np.linspace(sb_th1, sb_th2, 60)]
xs, ys = zip(*pts)
ax.plot(xs, ys, color="#2C3E50", lw=2.5, solid_capstyle="round", zorder=7)

for th in [sb_th1, sb_th2]:
    x0, y0 = polar_to_xy(R_SCALEBAR - 0.18, th)
    x1, y1 = polar_to_xy(R_SCALEBAR + 0.18, th)
    ax.plot([x0, x1], [y0, y1], color="#2C3E50", lw=2.0, zorder=7)

xsc, ysc = polar_to_xy(R_SCALEBAR - 0.45, sb_center_theta)
ax.text(xsc, ysc, scale_label, ha="center", va="top", fontsize=SCALE_FS, color="#2C3E50", fontfamily="sans-serif")

# Genome name in the centre
ax.text(0, 0.3, genome_name, ha="center", va="center", fontsize=CENTER_FS, fontweight="bold", color="#1B2631", fontfamily="sans-serif")
ax.text(0, -0.45, f"{total_genes:,} CDS", ha="center", va="center", fontsize=CENTER_SUB_FS, color="#5D6D7E", fontfamily="sans-serif")

# Track labels
track_labels = [
    (R_BGC_BOT + 0.3, "BGC"),
    (R_HGT_BOT + 0.55, "HGT\n(alien index)"),
]
TRACK_LABEL_THETA = math.radians(195)
for r_t, txt in track_labels:
    xt, yt = polar_to_xy(r_t, TRACK_LABEL_THETA)
    ax.text(xt, yt, txt, ha="right", va="center", fontsize=TRACK_FS, color="#626567", style="italic", fontfamily="sans-serif")

# HGT star note, directly below the map
ax.text(0.5, 0, "★ = number of reconciled HGT genes inside BGC  •  bar height ∝ normalized alien index (0–1 scale)",
        ha="center", va="top", fontsize=NOTE_FS, color="#5D6D7E", style="italic", fontfamily="sans-serif",
        transform=offset_copy(ax.transAxes, fig=fig, y=-4, units="points"))

# Legend below the note (was in the upper-right corner, where the larger
# version would cover BGC labels)
bgc_handles = [
    mpatches.Patch(facecolor=c, edgecolor="black", linewidth=0.5, label=cat)
    for cat, c in BGC_COLORS.items()
]
hgt_handles = [
    Line2D([0], [0], color=HGT_IN_COLOR, lw=3, label="Confirmed HGT inside BGC"),
    Line2D([0], [0], color=HGT_OUT_COLOR, lw=3, label="Confirmed HGT outside BGC"),
    Line2D([0], [0], color=STRAND_FWD, lw=1.5, linestyle="-", label="+ strand CDS"),
    Line2D([0], [0], color=STRAND_REV, lw=1.5, linestyle="-", label="− strand CDS"),
]

all_handles = bgc_handles + hgt_handles
leg = ax.legend(handles=all_handles, loc="upper center", bbox_to_anchor=(0.5, 0),
                bbox_transform=offset_copy(ax.transAxes, fig=fig, y=-(4 + NOTE_FS * 1.6 + 8), units="points"),
                ncol=3, fontsize=LEGEND_FS, title="Legend", title_fontsize=LEGEND_TTL_FS,
                frameon=True, framealpha=0.95, edgecolor="#BFC9CA", handlelength=1.4, handleheight=1.0,
                labelspacing=0.45, columnspacing=1.8)
leg.get_title().set_fontfamily("sans-serif")

# Title
fig.text(0.5, 0.97, f"Circular genome map — {genome_name}", ha="center", va="top", fontsize=TITLE_FS, fontweight="bold", color="#1B2631", fontfamily="sans-serif")
fig.text(0.5, 0.945, "Biosynthetic gene clusters (BGCs) and reconciled horizontal gene transfer (HGT) candidates", ha="center", va="top", fontsize=SUBTITLE_FS, color="#5D6D7E", fontfamily="sans-serif")

# ─────────────────────────── SAVE ─────────────────────────────────────────────
plt.savefig(OUT_PNG, dpi=DPI, bbox_inches="tight", facecolor="white", edgecolor="none")
plt.savefig(OUT_SVG, bbox_inches="tight", facecolor="white", edgecolor="none")
plt.close()
print(f"\n✅ Saved → {OUT_PNG} ({DPI} dpi) and {OUT_SVG}")
