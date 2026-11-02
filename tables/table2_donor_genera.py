#!/usr/bin/env python3
"""
plot_top15_donor_genera.py
---------------------------
Publication-grade horizontal bar chart of the top 15 non-Frankia HGT donor
genera, styled for a Molecular Biology and Evolution (MBE)-level figure.

Filter (unchanged from the original 3-figure script):
  HGT_gene == 1 AND Donor_Transfer_Probability >= 0.30 (Confirmed_donor tier)
  Frankia / Protofrankia / Parafrankia / Pseudofrankia donors excluded.

v2 (this file): dropped the Top 40 Individual Donors and Top 40 Donor Species
figures — this script now produces ONLY the Top 15 Donor Genera figure,
re-styled from a "poster" look to a restrained single-panel journal figure:
  - Monochrome sequential fill (pale tint -> the paper's established dark
    teal, #0E6655, also used for "HGT inside BGC" in the circular genome
    map) instead of a multi-hue colormap, so rank stays legible without
    reading as decorative.
  - No in-image title — per journal convention, descriptive text belongs in
    the figure caption in the manuscript text, not the artwork; the sample
    size is folded into the x-axis label instead.
  - Genus names italicized per standard taxonomic nomenclature (only for
    entries that are actual single-word genus calls; ambiguous ancestral /
    ">1 candidate genus" labels are left upright).
  - Regular (non-bold) tick labels and value annotations; bold reserved for
    the axis title only. No gridlines — thin outward tick marks instead.
  - Sized to MBE's "1.5-column" width (11.4 cm) by default; see
    FIG_WIDTH_CM below to switch to single- (8.5 cm) or double-column
    (17.4 cm) if your final layout needs it.
  - 600 dpi PNG + vector PDF.
"""

import re
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')  # Headless mode for server
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

# ─────────────────────────── CONFIGURATION ───────────────────────────────────
BASE_CSV = "/data/kilian/stockholm_internship/paper_run/phylogeny_part/alerax_donor_transfer_summary_with_pangenome_bgc_family_ai.csv"
DONOR_PROB_CUTOFF = 0.30
TOP_N_GENERA = 15

# MBE column widths, in cm: single = 8.5, "1.5-column" = 11.4, double = 17.4
FIG_WIDTH_CM  = 11.4
FIG_HEIGHT_CM = 14.0
DPI = 600
CM_TO_IN = 1 / 2.54

# Monochrome ramp anchor — matches HGT_IN_COLOR in visualize_genome_hgt_v3.py
# so this figure shares a visual identity with the rest of the manuscript.
ACCENT_COLOR = "#0E6655"
PALE_TINT    = "#EAF3F0"
EDGE_COLOR   = "#1B2631"
TEXT_COLOR   = "#1B2631"

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
plt.rcParams['axes.edgecolor'] = EDGE_COLOR
plt.rcParams['axes.linewidth'] = 0.7
plt.rcParams['text.color'] = TEXT_COLOR
plt.rcParams['axes.labelcolor'] = TEXT_COLOR
plt.rcParams['xtick.color'] = TEXT_COLOR
plt.rcParams['ytick.color'] = TEXT_COLOR

# ── 1. LOAD AND FILTER DATASET ────────────────────────────────────────────────
print(f"Loading data from {BASE_CSV}...")
df = pd.read_csv(BASE_CSV, low_memory=False)

df['HGT_gene'] = pd.to_numeric(df['HGT_gene'], errors='coerce')
df['Donor_Transfer_Probability'] = pd.to_numeric(df['Donor_Transfer_Probability'], errors='coerce')

# Frankia masks
frankia_flag = df['Frankia_Donor'].isin([1, 1.0, '1', True, 'True'])
frankia_name = df['donor_species'].astype(str).str.contains(
    'Frankia|Protofrankia|Parafrankia|Pseudofrankia', case=False, na=False
)

# Strict filter: HGT_gene == 1, Donor Prob >= cutoff, and strictly non-Frankia
hgt_foreign = df[
    (df['HGT_gene'] == 1) &
    (df['Donor_Transfer_Probability'] >= DONOR_PROB_CUTOFF) &
    (~frankia_flag) &
    (~frankia_name) &
    (df['donor_species'].notna()) &
    (df['donor_species'].astype(str).str.strip() != '') &
    (df['donor_species'].astype(str) != 'nan')
].copy()

total_transfers = len(hgt_foreign)
print(f"✅ High-confidence foreign HGT genes (Confirmed_donor, non-Frankia): n = {total_transfers:,}")

# ── 2. GENUS EXTRACTION ────────────────────────────────────────────────────────
def extract_genus_or_lineage(sp_str):
    s = str(sp_str).strip()
    if s.startswith("Node_"):
        genera = re.findall(r'([A-Z][a-z]+)', s[5:])
        genera = [g for g in genera if g not in ['sp', 'Node', 'subsp']]
        uniq = sorted(set(genera))
        if len(uniq) == 1:
            return uniq[0]
        elif len(uniq) >= 2:
            return f"{uniq[0]}/{uniq[1]}"
        return "Ancestral stem node"

    if "bacterium" in s.lower() or "archaeon" in s.lower():
        return s.split()[0].strip()

    m = re.match(r'^([A-Z][a-z]+)', s)
    return m.group(1) if m else s.split()[0].strip()

hgt_foreign['donor_genus'] = hgt_foreign['donor_species'].apply(extract_genus_or_lineage)

# ── 3. FIGURE: TOP 15 DONOR GENERA ─────────────────────────────────────────────
print(f"Generating Top {TOP_N_GENERA} Donor Genera figure...")
top_genera = hgt_foreign['donor_genus'].value_counts().head(TOP_N_GENERA)

# Monochrome shade keyed to rank: the largest donor gets the darkest, most
# saturated tone; the smallest gets the palest tint. One hue family only —
# no rainbow gradient — so shading reinforces rank without adding noise.
ramp = LinearSegmentedColormap.from_list('accent_ramp', [PALE_TINT, ACCENT_COLOR])
shades = ramp(np.linspace(0.30, 1.0, len(top_genera)))[::-1]

fig, ax = plt.subplots(figsize=(FIG_WIDTH_CM * CM_TO_IN, FIG_HEIGHT_CM * CM_TO_IN), dpi=DPI)
y_pos = np.arange(len(top_genera))[::-1]

bars = ax.barh(y_pos, top_genera.values, color=shades, height=0.68,
                edgecolor=EDGE_COLOR, linewidth=0.6, zorder=3)

ax.set_yticks(y_pos)
ax.set_yticklabels(top_genera.index, fontsize=8.5)

# Italicize only genuine single-word genus names (standard nomenclature
# convention); leave ambiguous / ancestral-node labels upright.
for label, name in zip(ax.get_yticklabels(), top_genera.index):
    if re.match(r'^[A-Z][a-z]+$', str(name)):
        label.set_fontstyle('italic')

ax.set_xlabel('Reconciled HGT genes donated', fontsize=9, fontweight='bold', labelpad=8)

# Sample size and threshold as a small, unobtrusive in-panel annotation (bottom-right,
# in the empty space beyond the shorter bars) rather than crammed into the axis label.
ax.text(0.98, 0.03, f'$P_{{donor}} \\geq {DONOR_PROB_CUTOFF:.2f}$; n = {total_transfers:,}',
        transform=ax.transAxes, ha='right', va='bottom', fontsize=7.5, color='#5D6D7E')

max_val = top_genera.values.max()
ax.set_xlim(0, max_val * 1.22)
ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['left'].set_linewidth(0.7)
ax.spines['bottom'].set_linewidth(0.7)
ax.tick_params(axis='both', which='both', direction='out', length=3, width=0.7, labelsize=8)
ax.tick_params(axis='y', length=0)  # no tick marks needed on the label axis

for bar, val in zip(bars, top_genera.values):
    pct = val / total_transfers * 100
    ax.text(bar.get_width() + max_val * 0.02, bar.get_y() + bar.get_height() / 2,
            f'{val:,} ({pct:.1f}%)', va='center', ha='left', fontsize=7.5, color=TEXT_COLOR)

fig.tight_layout()
fig.savefig("figure_top15_donor_genera.png", dpi=DPI, bbox_inches='tight')
fig.savefig("figure_top15_donor_genera.pdf", bbox_inches='tight')
plt.close(fig)

print("✅ Saved: figure_top15_donor_genera.[png|pdf]")
