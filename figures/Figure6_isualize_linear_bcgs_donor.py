#!/usr/bin/env python3
"""
visualize_linear_bgcs.py
------------------------
Generates high-quality linear BGC plots (AntiSMASH style).
Automatically finds the BGCs most enriched with confirmed HGT candidates and
draws their physical gene structure, colour-coded by function.

NEW: Reads directly from 'bgc_hgt_reconciliation_summary.csv' to annotate each HGT
gene with its actual AleRax total transfer probability (T), donor transfer probability (D),
and normalized family-level alien index (Norm_Alien_Index_Family, 0-1 scale).

HGT markers (▲) are color-coded:
  - Strictly by the confirmed donor species (if both T and D >= 0.30)
  - In black as "Unconfirmed Donor" (if T >= 0.30 but D < 0.30)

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
MASTER_HGT_CSV = "/data/kilian/stockholm_internship/paper_run/phylogeny_part/alerax_donor_transfer_summary_with_pangenome_bgc_family_ai.csv"
OUT_DIR       = "linear_bgc_plots"
TOP_N         = 40   # Top 40 BGCs sorted by confirmed HGTs (T >= 0.30)
PROB_CUTOFF   = 0.30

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
def draw_gene_arrow(ax, start, end, strand, gene_kind, is_hgt, is_confirmed, total_prob=0.0, donor_prob=0.0, ai_val=0.0, donor_color='#2C3E50', y_base=0.5, height=0.4):
    """Draws a single gene as a directional arrow polygon."""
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

    # Style borders
    edgecolor = 'black'
    linewidth = 0.5
    if is_confirmed:
        edgecolor = donor_color  # Confirmed HGT gene border matches donor color (black if unconfirmed donor)
        linewidth = 1.6
    elif is_hgt:
        edgecolor = '#7F8C8D'    # Unconfirmed candidate border is dotted/grey
        linewidth = 0.8

    poly = Polygon(points, facecolor=color, edgecolor=edgecolor, linewidth=linewidth, zorder=3)
    ax.add_patch(poly)

    # Draw HGT details ONLY if the HGT has total transfer prob >= 0.30
    if is_confirmed:
        midpoint = start + (length / 2)

        # 1. HGT Marker (Triangle pointing up)
        ax.plot(midpoint, y_base - height/2 - 0.15, marker='^',
                markerfacecolor=donor_color, markeredgecolor='black',
                markeredgewidth=0.5, markersize=10, zorder=4)

        # 2. Text Box annotation above the gene arrow showing T (transfer prob), D (donor prob), and AI (blast value)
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

# Accession → display-name lookup, built from the BGC table (genome_id → genome_name).
# The master HGT CSV's 'Donor' column only holds raw NCBI accessions (e.g. "GCF_920888515.1"),
# so donors are mapped through this dict to show an actual species/strain name where available.
# NOTE: this only covers genomes present in all_bgcs_mapped.tsv (i.e. genomes with annotated
# BGCs) — an outgroup/reference donor genome without BGCs will fall back to its raw accession.
accession_to_name = dict(zip(bgc_df['genome_id'].astype(str), bgc_df['genome_name'].astype(str)))

# Index master HGT table by (Genome, Protein) for fast checking
# NOTE: column names below match the actual master CSV header:
#   Genome, Protein, Total_Transfer_Probability, Donor, Donor_Transfer_Probability,
#   Norm_Alien_Index, Norm_Alien_Index_Family, ..., Alien_Index_Raw, ...
hgt_master_df['Genome'] = hgt_master_df['Genome'].astype(str)
hgt_master_df['Protein'] = hgt_master_df['Protein'].astype(str)

hgt_lookup = {}
for _, row in hgt_master_df.iterrows():
    key = (row['Genome'], row['Protein'])
    hgt_lookup[key] = {
        'AI_Value': row['Norm_Alien_Index_Family'],                # normalized family-level alien index (0-1 scale)
        'Total_Transfer_Probability': row['Total_Transfer_Probability'],
        'Best_Donor_Probability': row['Donor_Transfer_Probability'],
        'Donor_Species': row['Donor']
    }

# Scan all BGCs to map genes and count CONFIRMED HGTs
print("Scanning BGCs for confirmed HGT overlaps...")
bgc_candidates = []

for _, row in bgc_df.iterrows():
    gbk_path = row['gbk_path']
    genome_id = row['genome_id']

    if not os.path.exists(gbk_path): continue

    try:
        record = SeqIO.read(gbk_path, 'genbank')
    except Exception:
        continue

    bgc_hgt_count = 0
    bgc_confirmed_count = 0
    bgc_genes = []

    region_id = os.path.basename(gbk_path).replace('.gbk', '')

    for feat in record.features:
        if feat.type == 'CDS' and 'locus_tag' in feat.qualifiers:
            lt = feat.qualifiers['locus_tag'][0]
            gene_kind = feat.qualifiers.get('gene_kind', ['other'])[0]

            hgt_key = (genome_id, lt)
            is_hgt = hgt_key in hgt_lookup
            is_confirmed = False

            total_prob = 0.0
            donor_prob = 0.0
            ai_val = 0.0
            donor = "Unknown"

            if is_hgt:
                info = hgt_lookup[hgt_key]
                total_prob = float(info['Total_Transfer_Probability'])
                donor_prob = float(info['Best_Donor_Probability'])
                ai_val = float(info['AI_Value'])

                donor_accession = info['Donor_Species']
                if pd.notna(donor_accession):
                    # Resolve accession -> species/strain name; fall back to the raw
                    # accession if this donor genome isn't in all_bgcs_mapped.tsv
                    donor = accession_to_name.get(str(donor_accession), str(donor_accession))
                else:
                    donor = "Unknown"

                if total_prob >= PROB_CUTOFF:
                    is_confirmed = True
                    bgc_confirmed_count += 1
                    # If specific donor probability is too low, classify as Unconfirmed Donor
                    if donor_prob < PROB_CUTOFF:
                        donor = "Unconfirmed Donor"
                bgc_hgt_count += 1

            bgc_genes.append({
                'locus_tag': lt,
                'start': int(feat.location.start),
                'end': int(feat.location.end),
                'strand': feat.location.strand,
                'gene_kind': gene_kind,
                'is_hgt': is_hgt,
                'is_confirmed': is_confirmed,
                'total_prob': total_prob,
                'donor_prob': donor_prob,
                'ai_val': ai_val,
                'donor': donor
            })

    if bgc_confirmed_count > 0:
        bgc_candidates.append({
            'bgc_id': row['bgc_id'],
            'genome': row['genome_name'],
            'product': row['product'],
            'region_id': region_id,
            'hgt_count': bgc_hgt_count,
            'confirmed_hgt_count': bgc_confirmed_count,
            'genes': bgc_genes,
            'length': len(record.seq)
        })

# Sort by confirmed HGTs and take the top N
bgc_candidates.sort(key=lambda x: x['confirmed_hgt_count'], reverse=True)
top_bgcs = bgc_candidates[:TOP_N]

print(f"Found {len(bgc_candidates)} BGCs containing confirmed HGTs.")
print(f"Rendering linear plots for the top {len(top_bgcs)}...")

# ─────────────────────────── PLOTTING LOOP ─────────────────────────────────
for i, bgc in enumerate(top_bgcs, 1):
    product = bgc['product']
    genes = bgc['genes']
    region = bgc['region_id']

    # Find unique confirmed outgroup donors in this specific BGC
    unique_donors = sorted(list(set([g['donor'] for g in genes if g['is_confirmed']])))

    # Map each donor to a distinct color (using tab20 palette for high contrast)
    cmap = plt.get_cmap('tab20')
    donor_colors = {}

    # Intercept "Unconfirmed Donor" to explicitly force it to black (#000000)
    palette_donors = [d for d in unique_donors if d != "Unconfirmed Donor"]
    if "Unconfirmed Donor" in unique_donors:
        donor_colors["Unconfirmed Donor"] = "#000000"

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
            is_hgt=g['is_hgt'], is_confirmed=g['is_confirmed'],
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
        label_str = f"Confirmed Donor: {display_donor}" if d != "Unconfirmed Donor" else "Unconfirmed Donor"
        donor_legend.append(Line2D([0], [0], marker='^', color='w', markerfacecolor=donor_colors[d],
                                   markeredgecolor='black', markersize=10, label=label_str))

    legend_elements = base_legend + donor_legend

    # Draw legend
    ax.legend(handles=legend_elements, loc='upper center', bbox_to_anchor=(0.5, -0.40),
              ncol=4, frameon=False, fontsize=9)

    # Title
    ax.set_title(f"{bgc['genome']} — {product} BGC\nRegion: {region} | {bgc['confirmed_hgt_count']} Reconciled HGTs",
                 fontsize=14, fontweight='bold', pad=15)

    out_file = os.path.join(OUT_DIR, f"linear_BGC_rank{i:02d}_{region}.svg")
    plt.tight_layout()
    plt.savefig(out_file, format='svg', bbox_inches='tight')
    plt.close()

print(f"\n✅ Done! Check the '{OUT_DIR}' folder for publication SVG plots.")
