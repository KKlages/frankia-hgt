#!/usr/bin/env python3
"""
visualize_linear_bgcs.py
------------------------
Generates high-quality linear BGC plots (AntiSMASH style).
Automatically finds the BGCs most enriched with reconciled HGT genes and
draws their physical gene structure, colour-coded by function.

HGT definition (v2):
  - A gene is an HGT gene iff HGT_gene == 1 in the master reconciliation table.
    (Total_Transfer_Probability is NOT the membership test — it was in an
    earlier version of this script, which was wrong.)
  - Donor confidence, for every HGT gene:
      Donor_Transfer_Probability >= 0.30  -> "Confirmed_donor", name from
                                              the 'donor_species' column
      Donor_Transfer_Probability <  0.30  -> "Suspected donor",  name from
                                              the 'best_blast_hit_species' column
    Both are real species/strain names already, taken directly from the
    master CSV — no accession-to-name lookup is needed for donors.

HGT markers (▲) are color-coded by donor name (Confirmed_donor and Suspected
donor share the same colour space, so the same donor always gets the same
colour regardless of which confidence tier it's in). Confidence is instead
shown via marker/border style:
  - Confirmed_donor : filled triangle, solid coloured gene border
  - Suspected donor  : hollow triangle, dashed coloured gene border

v2.1:
  - Host genome names in the titles come from NAMES_FILE (the updated name
    list, e.g. "... Dd1_Dg_nod"), then GENOME_NAME_OVERRIDE, and only fall back
    to the genome_name column of all_bgcs_mapped.tsv.
  - Larger fonts (FONT SIZES block). TITLE_FS = 18 matches the circular genome
    map, so both headlines are identical in the composite figure.
  - T/D/AI boxes that would overlap are stacked with a leader line.
  - Legend split into gene functions (one row) and donors (below).

Output: High-res SVG files suitable for publication/reports.
"""

import os
import re
import sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.transforms import offset_copy
import matplotlib.ticker as ticker
from Bio import SeqIO

# ─────────────────────────── CONFIGURATION ───────────────────────────────────
BGC_TSV        = "/data/kilian/stockholm_internship/paper_run/bigscape_output/bigscape_summary/all_bgcs_mapped.tsv"
MASTER_HGT_CSV = "/data/kilian/stockholm_internship/paper_run/phylogeny_part/category_tables/hgt_classified.csv"
NAMES_FILE     = "/data/kilian/stockholm_internship/paper_run/visualization/genome_name_list_updated.txt"
OUT_DIR        = "linear_bgc_plots"
TOP_N          = 40    # Top 40 BGCs sorted by total number of reconciled HGT genes (HGT_gene == 1)
DONOR_PROB_CUTOFF = 0.30  # Donor_Transfer_Probability threshold: Confirmed_donor vs. Suspected donor

# Manual display names (accession WITHOUT version -> name); these win over NAMES_FILE.
# e.g. {"GCF_900634765": "Dd1_Dg_nod"} for the short strain name only.
GENOME_NAME_OVERRIDE = {
}

# ── FONT SIZES (pt) ──────────────────────────────────────────────────────────
TITLE_FS   = 18     # headline; identical to TITLE_FS in fig6_circular_genome.py
LABEL_FS   = 14     # x-axis label
TICK_FS    = 12     # x-axis tick labels
LEGEND_FS  = 12
ANNOT_FS   = 9.5    # T / D / AI boxes above HGT genes
MARKER_SZ  = 13     # HGT triangle

os.makedirs(OUT_DIR, exist_ok=True)

# Colors matching standard AntiSMASH schemes
COLOR_MAP = {
    "biosynthetic":             "#E74C3C",  # Red
    "biosynthetic-additional":  "#F1948A",  # Light Red / Pink
    "regulatory":               "#2ECC71",  # Green
    "transport":                "#3498DB",  # Blue
    "other":                    "#BDC3C7"   # Grey
}

FIGSIZE = (14, 5.0)
Y_BASE  = 0.5
ARROW_H = 0.4
Y_LIM   = (-0.1, 1.1)
AX_RECT = (0.125, 0.11, 0.775, 0.77)   # matplotlib default; used to convert data <-> points


# ─────────────────────────── NAME LOOKUP ─────────────────────────────────────
def base(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


def load_names(path):
    names = {}
    if not os.path.exists(path):
        print(f"⚠️  {path} not found - genome names fall back to all_bgcs_mapped.tsv")
        return names
    for line in open(path):
        parts = re.split(r"\t|,", line.strip(), maxsplit=1)
        if len(parts) == 2 and parts[0].lower() not in {"genome", "genome_id", "id"}:
            names[base(parts[0])] = parts[1].strip()
    print(f"Loaded {len(names)} genome names from {path}")
    return names


# ─────────────────────────── DRAWING FUNCTIONS ───────────────────────────────
def draw_gene_arrow(ax, start, end, strand, gene_kind, is_hgt, confidence,
                    donor_color='#2C3E50', y_base=Y_BASE, height=ARROW_H):
    """Draws a single gene as a directional arrow polygon (plus HGT triangle).

    confidence: None (not HGT), "Confirmed_donor", or "Suspected_donor".
    """
    length = end - start
    head_len = min(length * 0.3, 400)

    color = COLOR_MAP.get(gene_kind, COLOR_MAP["other"])

    if strand == 1:
        points = [
            (start, y_base - height/2),
            (end - head_len, y_base - height/2),
            (end, y_base),
            (end - head_len, y_base + height/2),
            (start, y_base + height/2)
        ]
    else:
        points = [
            (end, y_base - height/2),
            (start + head_len, y_base - height/2),
            (start, y_base),
            (start + head_len, y_base + height/2),
            (end, y_base + height/2)
        ]

    # Style borders: solid = Confirmed_donor, dashed = Suspected_donor, plain black = not HGT
    edgecolor = 'black'
    linewidth = 0.5
    linestyle = 'solid'
    if confidence == "Confirmed_donor":
        edgecolor = donor_color
        linewidth = 1.8
    elif confidence == "Suspected_donor":
        edgecolor = donor_color
        linewidth = 1.5
        linestyle = 'dashed'

    ax.add_patch(Polygon(points, facecolor=color, edgecolor=edgecolor, linewidth=linewidth,
                         linestyle=linestyle, zorder=3))

    # Every HGT gene gets the marker: filled for Confirmed_donor, hollow for Suspected_donor
    if is_hgt:
        if confidence == "Confirmed_donor":
            face, edge, ew = donor_color, 'black', 0.6
        else:
            face, edge, ew = 'white', donor_color, 1.8
        ax.plot(start + length / 2, y_base - height/2 - 0.15, marker='^',
                markerfacecolor=face, markeredgecolor=edge,
                markeredgewidth=ew, markersize=MARKER_SZ, zorder=4)


# Annotation box geometry in points (3 lines of bold text + padding)
ANNOT_W_PT   = 5.6 * ANNOT_FS + 4
ANNOT_H_PT   = 4.0 * ANNOT_FS
ANNOT_GAP_PT = 3
ANNOT_OFFSET = 6     # distance between arrow top and the first box


def assign_annotation_levels(hgt_genes, bp_per_pt):
    """Greedy stacking: boxes that would overlap horizontally go one level up."""
    half_w = ANNOT_W_PT / 2 * bp_per_pt
    gap = ANNOT_GAP_PT * bp_per_pt
    level_right = []
    levels = {}
    for g in sorted(hgt_genes, key=lambda g: (g['start'] + g['end']) / 2):
        mid = (g['start'] + g['end']) / 2
        for lvl, right in enumerate(level_right):
            if mid - half_w > right + gap:
                level_right[lvl] = mid + half_w
                levels[g['locus_tag']] = lvl
                break
        else:
            level_right.append(mid + half_w)
            levels[g['locus_tag']] = len(level_right) - 1
    return levels, len(level_right)


def draw_annotation(ax, g, level, donor_color):
    mid = (g['start'] + g['end']) / 2
    dy = ANNOT_OFFSET + level * (ANNOT_H_PT + ANNOT_GAP_PT)
    arrowprops = (dict(arrowstyle='-', lw=0.7, color=donor_color, shrinkA=0, shrinkB=0)
                  if level > 0 else None)
    ax.annotate(f"T: {g['total_prob']:.2f}\nD: {g['donor_prob']:.2f}\nAI: {g['ai_val']:.2f}",
                xy=(mid, Y_BASE + ARROW_H / 2), xytext=(0, dy), textcoords='offset points',
                ha="center", va="bottom", fontsize=ANNOT_FS, fontweight="bold", color="#111111",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor=donor_color,
                          alpha=0.95, lw=0.9),
                arrowprops=arrowprops, zorder=5)


# ─────────────────────────── DATA PROCESSING ───────────────────────────────
print("Loading BGC and reconciled HGT data...")
if not os.path.exists(MASTER_HGT_CSV):
    sys.exit(f"❌ Error: Master HGT table not found at: {MASTER_HGT_CSV}\n   Please run 'extract_bgc_hgt_summary.py' first.")

bgc_df = pd.read_csv(BGC_TSV, sep="\t")
hgt_master_df = pd.read_csv(MASTER_HGT_CSV)

name_list = load_names(NAMES_FILE)


def display_name(accession, fallback):
    """Override > updated name list > genome_name in all_bgcs_mapped.tsv."""
    b = base(accession)
    return GENOME_NAME_OVERRIDE.get(b) or name_list.get(b) or str(fallback)


hgt_master_df['Genome'] = hgt_master_df['Genome'].astype(str)
hgt_master_df['Protein'] = hgt_master_df['Protein'].astype(str)
hgt_master_df['HGT_gene'] = pd.to_numeric(hgt_master_df['HGT_gene'], errors='coerce')

hgt_lookup = {}
for _, row in hgt_master_df.iterrows():
    hgt_lookup[(row['Genome'], row['Protein'])] = {
        'HGT_gene': row['HGT_gene'],
        'AI_Value': row['Norm_Alien_Index_Family'],                    # normalized family-level alien index (0-1 scale)
        'Total_Transfer_Probability': row['Total_Transfer_Probability'],
        'Donor_Transfer_Probability': row['Donor_Transfer_Probability'],
        'Donor_Species_Name': row['donor_species'],                    # used when Confirmed_donor
        'Best_Blast_Hit_Species': row['best_blast_hit_species'],       # used when Suspected_donor
    }

print("Scanning BGCs for reconciled HGT overlaps...")
bgc_candidates = []

for _, row in bgc_df.iterrows():
    gbk_path = row['gbk_path']
    genome_id = row['genome_id']

    if not os.path.exists(gbk_path):
        continue
    try:
        record = SeqIO.read(gbk_path, 'genbank')
    except Exception:
        continue

    bgc_hgt_count = 0               # total genes with HGT_gene == 1
    bgc_confirmed_donor_count = 0   # subset with Confirmed_donor
    bgc_genes = []
    region_id = os.path.basename(gbk_path).replace('.gbk', '')

    for feat in record.features:
        if feat.type == 'CDS' and 'locus_tag' in feat.qualifiers:
            lt = feat.qualifiers['locus_tag'][0]
            gene_kind = feat.qualifiers.get('gene_kind', ['other'])[0]

            info = hgt_lookup.get((genome_id, lt))
            is_hgt = info is not None and info['HGT_gene'] == 1

            confidence = None
            total_prob = donor_prob = ai_val = 0.0
            donor = "Unknown"

            if is_hgt:
                total_prob = float(info['Total_Transfer_Probability']) if pd.notna(info['Total_Transfer_Probability']) else 0.0
                donor_prob = float(info['Donor_Transfer_Probability']) if pd.notna(info['Donor_Transfer_Probability']) else 0.0
                ai_val = float(info['AI_Value']) if pd.notna(info['AI_Value']) else 0.0

                if donor_prob >= DONOR_PROB_CUTOFF:
                    confidence = "Confirmed_donor"
                    donor = info['Donor_Species_Name'] if pd.notna(info['Donor_Species_Name']) else "Unknown"
                    bgc_confirmed_donor_count += 1
                else:
                    confidence = "Suspected_donor"
                    donor = info['Best_Blast_Hit_Species'] if pd.notna(info['Best_Blast_Hit_Species']) else "Unknown"

                bgc_hgt_count += 1

            bgc_genes.append({
                'locus_tag': lt,
                'start': int(feat.location.start),
                'end': int(feat.location.end),
                'strand': feat.location.strand,
                'gene_kind': gene_kind,
                'is_hgt': is_hgt,
                'confidence': confidence,
                'total_prob': total_prob,
                'donor_prob': donor_prob,
                'ai_val': ai_val,
                'donor': donor
            })

    if bgc_hgt_count > 0:
        bgc_candidates.append({
            'bgc_id': row['bgc_id'],
            'genome_id': str(genome_id),
            'genome': display_name(genome_id, row['genome_name']),
            'product': row['product'],
            'region_id': region_id,
            'hgt_count': bgc_hgt_count,
            'confirmed_donor_count': bgc_confirmed_donor_count,
            'genes': bgc_genes,
            'length': len(record.seq)
        })

bgc_candidates.sort(key=lambda x: x['hgt_count'], reverse=True)
top_bgcs = bgc_candidates[:TOP_N]

print(f"Found {len(bgc_candidates)} BGCs containing reconciled HGT genes.")
print(f"Rendering linear plots for the top {len(top_bgcs)}...\n")
print(f"{'rank':<5} {'genome_id':<18} {'name in title':<50} region")

# ─────────────────────────── PLOTTING LOOP ─────────────────────────────────
for i, bgc in enumerate(top_bgcs, 1):
    product = bgc['product']
    genes = bgc['genes']
    region = bgc['region_id']
    print(f"{i:<5} {bgc['genome_id']:<18} {bgc['genome']:<50} {region}")

    # Donors from ALL HGT genes in this BGC, confirmed or suspected — one shared colour space
    hgt_genes_here = [g for g in genes if g['is_hgt']]
    unique_donors = sorted(set(g['donor'] for g in hgt_genes_here))

    cmap = plt.get_cmap('tab20')
    donor_colors = {}
    palette_donors = [d for d in unique_donors if d != "Unknown"]
    if "Unknown" in unique_donors:
        donor_colors["Unknown"] = "#7F8C8D"
    for j, donor in enumerate(palette_donors):
        donor_colors[donor] = cmap(j % 20)

    fig = plt.figure(figsize=FIGSIZE, facecolor='white')
    ax = fig.add_axes(AX_RECT)

    min_start = min(g['start'] for g in genes)
    max_end = max(g['end'] for g in genes)
    padding = (max_end - min_start) * 0.05
    x0, x1 = min_start - padding, max_end + padding

    ax.set_xlim(x0, x1)
    ax.set_ylim(*Y_LIM)
    ax.plot([x0, x1], [Y_BASE, Y_BASE], color='#BDC3C7', linewidth=2, zorder=1)

    for g in genes:
        draw_gene_arrow(ax, g['start'], g['end'], g['strand'], g['gene_kind'],
                        is_hgt=g['is_hgt'], confidence=g['confidence'],
                        donor_color=donor_colors.get(g['donor'], '#2C3E50'))

    # T / D / AI boxes for every HGT gene, stacked where neighbours would overlap
    ax_w_pt = AX_RECT[2] * FIGSIZE[0] * 72
    ax_h_pt = AX_RECT[3] * FIGSIZE[1] * 72
    levels, n_levels = assign_annotation_levels(hgt_genes_here, (x1 - x0) / ax_w_pt)
    for g in hgt_genes_here:
        draw_annotation(ax, g, levels[g['locus_tag']], donor_colors.get(g['donor'], '#2C3E50'))

    # Room between arrow tops and the axes top; push the title up if the boxes need more
    room_pt = (Y_LIM[1] - (Y_BASE + ARROW_H / 2)) / (Y_LIM[1] - Y_LIM[0]) * ax_h_pt
    need_pt = ANNOT_OFFSET + n_levels * (ANNOT_H_PT + ANNOT_GAP_PT)
    title_pad = 15 + max(0.0, need_pt - room_pt)

    for s in ('top', 'right', 'left'):
        ax.spines[s].set_visible(False)
    ax.get_yaxis().set_visible(False)
    ax.tick_params(axis='x', labelsize=TICK_FS)

    ax.set_xlabel(f"Genomic Position (bp) within {region}", fontsize=LABEL_FS, fontweight='bold',
                  color="#333333", labelpad=12)
    ax.xaxis.set_major_formatter(ticker.StrMethodFormatter('{x:,.0f}'))

    # --- LEGENDS: gene functions on one row, donors below ---
    base_legend = [
        mpatches.Patch(facecolor=COLOR_MAP["biosynthetic"], edgecolor='black', label='Biosynthetic (Core)'),
        mpatches.Patch(facecolor=COLOR_MAP["biosynthetic-additional"], edgecolor='black', label='Biosynthetic (Add.)'),
        mpatches.Patch(facecolor=COLOR_MAP["regulatory"], edgecolor='black', label='Regulatory'),
        mpatches.Patch(facecolor=COLOR_MAP["transport"], edgecolor='black', label='Transport'),
        mpatches.Patch(facecolor=COLOR_MAP["other"], edgecolor='black', label='Other')
    ]

    donor_legend = []
    for d in unique_donors:
        display_donor = (d[:35] + '...') if len(d) > 35 else d
        # A donor may be Confirmed in one gene and Suspected in another; show each tier present
        tiers_present = sorted(set(g['confidence'] for g in hgt_genes_here if g['donor'] == d))
        for tier in tiers_present:
            if tier == "Confirmed_donor":
                donor_legend.append(Line2D([0], [0], marker='^', color='w', markerfacecolor=donor_colors[d],
                                           markeredgecolor='black', markersize=MARKER_SZ * 0.85,
                                           label=f"Confirmed donor: {display_donor}"))
            else:
                donor_legend.append(Line2D([0], [0], marker='^', color='w', markerfacecolor='white',
                                           markeredgecolor=donor_colors[d], markeredgewidth=1.6,
                                           markersize=MARKER_SZ * 0.85,
                                           label=f"Suspected donor: {display_donor}"))

    below_axis = 3.5 + 3.5 + TICK_FS * 1.2 + 12 + LABEL_FS * 1.2 + 10
    leg1 = ax.legend(handles=base_legend, loc='upper center', bbox_to_anchor=(0.5, 0),
                     bbox_transform=offset_copy(ax.transAxes, fig=fig, y=-below_axis, units="points"),
                     ncol=5, frameon=False, fontsize=LEGEND_FS, handlelength=1.4, columnspacing=1.5)
    if donor_legend:
        ax.add_artist(leg1)
        ax.legend(handles=donor_legend, loc='upper center', bbox_to_anchor=(0.5, 0),
                  bbox_transform=offset_copy(ax.transAxes, fig=fig, y=-(below_axis + LEGEND_FS * 2.2),
                                             units="points"),
                  ncol=min(2, len(donor_legend)), frameon=False, fontsize=LEGEND_FS,
                  handlelength=1.4, columnspacing=1.5)

    ax.set_title(f"{bgc['genome']} — {product} BGC\nRegion: {region} | {bgc['hgt_count']} Reconciled HGT genes "
                 f"({bgc['confirmed_donor_count']} confirmed donor)",
                 fontsize=TITLE_FS, fontweight='bold', pad=title_pad)

    out_file = os.path.join(OUT_DIR, f"linear_BGC_rank{i:02d}_{region}.svg")
    fig.savefig(out_file, format='svg', bbox_inches='tight')
    plt.close(fig)

print(f"\n✅ Done! Check the '{OUT_DIR}' folder for publication SVG plots.")
