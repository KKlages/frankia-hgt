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
    master CSV — no accession-to-name lookup is needed or used anymore.

HGT markers (▲) are color-coded by donor name (Confirmed_donor and Suspected
donor share the same colour space, so the same donor always gets the same
colour regardless of which confidence tier it's in). Confidence is instead
shown via marker/border style:
  - Confirmed_donor : filled triangle, solid coloured gene border
  - Suspected donor  : hollow triangle, dashed coloured gene border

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
import matplotlib.ticker as ticker
from Bio import SeqIO

# ─────────────────────────── CONFIGURATION ───────────────────────────────────
BGC_TSV       = "/data/kilian/stockholm_internship/paper_run/bigscape_output/bigscape_summary/all_bgcs_mapped.tsv"
MASTER_HGT_CSV = "/data/kilian/stockholm_internship/paper_run/phylogeny_part/category_tables/hgt_classified.csv"
OUT_DIR       = "linear_bgc_plots"
TOP_N         = 40    # Top 40 BGCs sorted by total number of reconciled HGT genes (HGT_gene == 1)
DONOR_PROB_CUTOFF = 0.30  # Donor_Transfer_Probability threshold: Confirmed_donor vs. Suspected donor

os.makedirs(OUT_DIR, exist_ok=True)

# Colors matching standard AntiSMASH schemes
COLOR_MAP = {
    "biosynthetic":             "#E74C3C",  # Red
    "biosynthetic-additional":  "#F1948A",  # Light Red / Pink
    "regulatory":               "#2ECC71",  # Green
    "transport":                "#3498DB",  # Blue
    "other":                    "#BDC3C7"   # Grey
}

# ─────────────────────────── DRAWING FUNCTION ──────────────────────────────
def draw_gene_arrow(ax, start, end, strand, gene_kind, is_hgt, confidence,
                     total_prob=0.0, donor_prob=0.0, ai_val=0.0, donor_color='#2C3E50',
                     y_base=0.5, height=0.4):
    """Draws a single gene as a directional arrow polygon.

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
        linewidth = 1.6
        linestyle = 'solid'
    elif confidence == "Suspected_donor":
        edgecolor = donor_color
        linewidth = 1.3
        linestyle = 'dashed'

    poly = Polygon(points, facecolor=color, edgecolor=edgecolor, linewidth=linewidth,
                    linestyle=linestyle, zorder=3)
    ax.add_patch(poly)

    # Every HGT gene (HGT_gene == 1) gets the marker + textbox, regardless of donor confidence
    if is_hgt:
        midpoint = start + (length / 2)

        # 1. HGT Marker (Triangle pointing up): filled for Confirmed_donor, hollow for Suspected_donor
        if confidence == "Confirmed_donor":
            marker_face = donor_color
            marker_edge = 'black'
            marker_ew = 0.5
        else:
            marker_face = 'white'
            marker_edge = donor_color
            marker_ew = 1.6

        ax.plot(midpoint, y_base - height/2 - 0.15, marker='^',
                markerfacecolor=marker_face, markeredgecolor=marker_edge,
                markeredgewidth=marker_ew, markersize=10, zorder=4)

        # 2. Text Box annotation above the gene arrow showing T (transfer prob), D (donor prob), and AI (alien index)
        ax.text(midpoint, y_base + height/2 + 0.14, f"T: {total_prob:.2f}\nD: {donor_prob:.2f}\nAI: {ai_val:.2f}",
                ha="center", va="bottom", fontsize=6.5, fontweight="bold", color="#111111",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor=donor_color, alpha=0.9, lw=0.8),
                zorder=5)

# ─────────────────────────── DATA PROCESSING ───────────────────────────────
print("Loading BGC and reconciled HGT data...")
if not os.path.exists(MASTER_HGT_CSV):
    sys.exit(f"❌ Error: Master HGT table not found at: {MASTER_HGT_CSV}\n   Please run 'extract_bgc_hgt_summary.py' first.")

bgc_df = pd.read_csv(BGC_TSV, sep="\t")
hgt_master_df = pd.read_csv(MASTER_HGT_CSV)

# Index master HGT table by (Genome, Protein) for fast checking.
# Column names match the actual master CSV header, including the columns added
# for the v2 HGT definition: HGT_gene, donor_species, best_blast_hit_species.
hgt_master_df['Genome'] = hgt_master_df['Genome'].astype(str)
hgt_master_df['Protein'] = hgt_master_df['Protein'].astype(str)
hgt_master_df['HGT_gene'] = pd.to_numeric(hgt_master_df['HGT_gene'], errors='coerce')

hgt_lookup = {}
for _, row in hgt_master_df.iterrows():
    key = (row['Genome'], row['Protein'])
    hgt_lookup[key] = {
        'HGT_gene': row['HGT_gene'],
        'AI_Value': row['Norm_Alien_Index_Family'],                    # normalized family-level alien index (0-1 scale)
        'Total_Transfer_Probability': row['Total_Transfer_Probability'],
        'Donor_Transfer_Probability': row['Donor_Transfer_Probability'],
        'Donor_Species_Name': row['donor_species'],                    # used when Confirmed_donor
        'Best_Blast_Hit_Species': row['best_blast_hit_species'],       # used when Suspected_donor
    }

# Scan all BGCs to map genes and count reconciled HGTs
print("Scanning BGCs for reconciled HGT overlaps...")
bgc_candidates = []

for _, row in bgc_df.iterrows():
    gbk_path = row['gbk_path']
    genome_id = row['genome_id']

    if not os.path.exists(gbk_path): continue

    try:
        record = SeqIO.read(gbk_path, 'genbank')
    except Exception:
        continue

    bgc_hgt_count = 0            # total genes with HGT_gene == 1
    bgc_confirmed_donor_count = 0  # subset with Confirmed_donor
    bgc_genes = []

    region_id = os.path.basename(gbk_path).replace('.gbk', '')

    for feat in record.features:
        if feat.type == 'CDS' and 'locus_tag' in feat.qualifiers:
            lt = feat.qualifiers['locus_tag'][0]
            gene_kind = feat.qualifiers.get('gene_kind', ['other'])[0]

            hgt_key = (genome_id, lt)
            info = hgt_lookup.get(hgt_key)
            is_hgt = info is not None and info['HGT_gene'] == 1

            confidence = None   # None, "Confirmed_donor", or "Suspected_donor"
            total_prob = 0.0
            donor_prob = 0.0
            ai_val = 0.0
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
            'genome': row['genome_name'],
            'product': row['product'],
            'region_id': region_id,
            'hgt_count': bgc_hgt_count,
            'confirmed_donor_count': bgc_confirmed_donor_count,
            'genes': bgc_genes,
            'length': len(record.seq)
        })

# Sort by total reconciled HGT genes (HGT_gene == 1) and take the top N
bgc_candidates.sort(key=lambda x: x['hgt_count'], reverse=True)
top_bgcs = bgc_candidates[:TOP_N]

print(f"Found {len(bgc_candidates)} BGCs containing reconciled HGT genes.")
print(f"Rendering linear plots for the top {len(top_bgcs)}...")

# ─────────────────────────── PLOTTING LOOP ─────────────────────────────────
for i, bgc in enumerate(top_bgcs, 1):
    product = bgc['product']
    genes = bgc['genes']
    region = bgc['region_id']

    # Donors from ALL HGT genes in this BGC, confirmed or suspected — they share one
    # colour space so the same donor name always gets the same colour either way.
    hgt_genes_here = [g for g in genes if g['is_hgt']]
    unique_donors = sorted(set(g['donor'] for g in hgt_genes_here))

    # Map each donor to a distinct color (using tab20 palette for high contrast)
    cmap = plt.get_cmap('tab20')
    donor_colors = {}

    # Intercept "Unknown" (donor name missing from both source columns) to force grey
    palette_donors = [d for d in unique_donors if d != "Unknown"]
    if "Unknown" in unique_donors:
        donor_colors["Unknown"] = "#7F8C8D"

    for j, donor in enumerate(palette_donors):
        donor_colors[donor] = cmap(j % 20)

    # Taller figure to comfortably fit the top gene annotations and legend
    fig, ax = plt.subplots(figsize=(14, 4.8), facecolor='white')

    # Determine bounds
    min_start = min([g['start'] for g in genes])
    max_end = max([g['end'] for g in genes])
    padding = (max_end - min_start) * 0.05

    ax.set_xlim(min_start - padding, max_end + padding)
    ax.set_ylim(-0.1, 1.1)

    # Draw backbone line
    ax.plot([min_start - padding, max_end + padding], [0.5, 0.5], color='#BDC3C7', linewidth=2, zorder=1)

    # Draw genes
    for g in genes:
        dc = donor_colors.get(g['donor'], '#2C3E50')  # Fallback color if no donor
        draw_gene_arrow(
            ax, g['start'], g['end'], g['strand'], g['gene_kind'],
            is_hgt=g['is_hgt'], confidence=g['confidence'],
            total_prob=g['total_prob'], donor_prob=g['donor_prob'],
            ai_val=g['ai_val'], donor_color=dc
        )

    # Formatting axes
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.get_yaxis().set_visible(False)

    ax.set_xlabel(f"Genomic Position (bp) within {region}", fontsize=11, fontweight='bold', color="#333333", labelpad=12)
    ax.xaxis.set_major_formatter(ticker.StrMethodFormatter('{x:,.0f}'))

    # --- BUILD DYNAMIC LEGEND ---
    base_legend = [
        mpatches.Patch(facecolor=COLOR_MAP["biosynthetic"], edgecolor='black', label='Biosynthetic (Core)'),
        mpatches.Patch(facecolor=COLOR_MAP["biosynthetic-additional"], edgecolor='black', label='Biosynthetic (Add.)'),
        mpatches.Patch(facecolor=COLOR_MAP["regulatory"], edgecolor='black', label='Regulatory'),
        mpatches.Patch(facecolor=COLOR_MAP["transport"], edgecolor='black', label='Transport'),
        mpatches.Patch(facecolor=COLOR_MAP["other"], edgecolor='black', label='Other')
    ]

    donor_legend = []
    for d in unique_donors:
        # Truncate exceptionally long donor names so the legend remains neat
        display_donor = (d[:35] + '...') if len(d) > 35 else d
        # A donor may appear as Confirmed in one gene and Suspected in another within
        # the same BGC; show it once per confidence tier actually present here.
        tiers_present = sorted(set(g['confidence'] for g in hgt_genes_here if g['donor'] == d))
        for tier in tiers_present:
            if tier == "Confirmed_donor":
                label_str = f"Confirmed donor: {display_donor}"
                donor_legend.append(Line2D([0], [0], marker='^', color='w', markerfacecolor=donor_colors[d],
                                           markeredgecolor='black', markersize=10, label=label_str))
            else:
                label_str = f"Suspected donor: {display_donor}"
                donor_legend.append(Line2D([0], [0], marker='^', color='w', markerfacecolor='white',
                                           markeredgecolor=donor_colors[d], markeredgewidth=1.6,
                                           markersize=10, label=label_str))

    legend_elements = base_legend + donor_legend

    # Draw legend
    ax.legend(handles=legend_elements, loc='upper center', bbox_to_anchor=(0.5, -0.40),
              ncol=4, frameon=False, fontsize=9)

    # Title
    ax.set_title(f"{bgc['genome']} — {product} BGC\nRegion: {region} | {bgc['hgt_count']} Reconciled HGT genes "
                 f"({bgc['confirmed_donor_count']} confirmed donor)",
                 fontsize=14, fontweight='bold', pad=15)

    out_file = os.path.join(OUT_DIR, f"linear_BGC_rank{i:02d}_{region}.svg")
    plt.tight_layout()
    plt.savefig(out_file, format='svg', bbox_inches='tight')
    plt.close()

print(f"\n✅ Done! Check the '{OUT_DIR}' folder for publication SVG plots.")
