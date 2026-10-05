#!/usr/bin/env python3
"""
bigscape_summary.py
--------------------
Extracts BGC overview statistics from BiG-SCAPE 2.0 results and generates
polished PNG plots and tables for the internship report.
"""

import os
import sqlite3
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

# --- CONFIGURATION ---
DB_PATH = "/data/kilian/stockholm_internship/paper_run/bigscape_output/bigscape_output.db"
OUT_DIR = "/data/kilian/stockholm_internship/paper_run/bigscape_summary"
TAX_CSV = "/data/kilian/stockholm_internship/paper_run/results/all_frankia_with_taxid.csv"
RUN_ID  = 2   

# Add the genome IDs you want to drop here! 
EXCLUDE_GENOMES = []

os.makedirs(OUT_DIR, exist_ok=True)

# ── 1. LOAD TAXONOMY MAPPING ──────────────────────────────────────────────────
print("Loading taxonomy mapping...")
tax_df = pd.read_csv(TAX_CSV)

raw_mapping_dict = {}
for _, row in tax_df.iterrows():
    genome_id = str(row.iloc[0]).strip()
    species   = str(row.iloc[1]).strip()
    strain    = str(row.iloc[2]).strip()
    
    if strain in ['nan', 'None', '', 'NaN'] or strain in species:
        base_name = species
    else:
        base_name = f"{species} {strain}"
        
    raw_mapping_dict[genome_id] = base_name

def get_base_name(genome_id):
    if genome_id in raw_mapping_dict:
        return raw_mapping_dict[genome_id]
    base_id = genome_id.split('.')[0]
    for k, v in raw_mapping_dict.items():
        if k.split('.')[0] == base_id:
            return v
    return genome_id

# ── 2. LOAD BGC RECORDS & FAMILIES ────────────────────────────────────────────
print("Connecting to DB...")
conn = sqlite3.connect(DB_PATH)

bgc = pd.read_sql("""
    SELECT
        br.id           AS bgc_id,
        br.product,
        br.category,
        br.record_type,
        br.nt_start,
        br.nt_stop,
        br.contig_edge,
        br.merged,
        g.path          AS gbk_path
    FROM bgc_record br
    JOIN gbk g ON br.gbk_id = g.id
    WHERE br.record_type = 'region'
""", conn)

families = pd.read_sql(f"""
    SELECT
        f.id        AS family_id,
        f.cutoff,
        f.bin_label,
        brf.record_id AS bgc_id
    FROM family f
    JOIN bgc_record_family brf ON f.id = brf.family_id
    WHERE f.run_id = {RUN_ID}
""", conn)
conn.close()

# ── 3. FILTER OUT BAD GENOMES AND ENSURE UNIQUE LABELS ────────────────────────
bgc['genome_id'] = bgc['gbk_path'].apply(lambda p: os.path.basename(os.path.dirname(p)))

before_count = bgc['genome_id'].nunique()
bgc = bgc[~bgc['genome_id'].isin(EXCLUDE_GENOMES)].copy()
after_count = bgc['genome_id'].nunique()
print(f"Filtered out {before_count - after_count} duplicate/unwanted genomes.")

unique_gids = bgc['genome_id'].unique()
base_name_to_gids = {}

for gid in unique_gids:
    bname = get_base_name(gid)
    if bname not in base_name_to_gids:
        base_name_to_gids[bname] = []
    base_name_to_gids[bname].append(gid)

final_unique_mapping = {}
for bname, gids in base_name_to_gids.items():
    if len(gids) == 1:
        final_unique_mapping[gids[0]] = bname
    else:
        for gid in gids:
            final_unique_mapping[gid] = f"{bname} ({gid})"

bgc['genome_name'] = bgc['genome_id'].map(final_unique_mapping)
merged = bgc.merge(families, on='bgc_id', how='left')

# ── 4. SUMMARY STATS ──────────────────────────────────────────────────────────
n_bgc = len(bgc)
n_genomes = bgc['genome_name'].nunique()
class_counts = bgc['category'].value_counts()
product_counts = bgc['product'].value_counts()

print("\n" + "=" * 60 + "\nBIGSCAPE OVERVIEW SUMMARY\n" + "=" * 60)
print(f"  Total BGC regions:       {n_bgc}")
print(f"  Total unique genomes:    {n_genomes}")

# ── 5. PLOT 1: BGC CATEGORY DISTRIBUTION ──────────────────────────────────────
print("\nGenerating BGC Category Distribution Plot...")
plt.figure(figsize=(10, 6))
ax = plt.gca()

class_counts_sorted = class_counts.sort_values(ascending=True)
colors = plt.cm.Set2(np.linspace(0, 1, len(class_counts_sorted)))

bars = ax.barh(class_counts_sorted.index, class_counts_sorted.values, color=colors, edgecolor='black', linewidth=0.5)
ax.set_xlabel('Number of BGCs', fontsize=12)
ax.set_title(f'BGC Category Distribution (Total BGCs: {n_bgc})', fontsize=14, fontweight='bold')

for bar in bars:
    ax.text(bar.get_width() + 5, bar.get_y() + bar.get_height()/2,
            f'{int(bar.get_width())}', va='center', fontsize=10)

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "bgc_category_distribution.png"), dpi=300, bbox_inches='tight')
plt.close()

# ── 6. PLOT 2: COMPREHENSIVE STACKED BGCs PER GENOME ──────────────────────────
print("Generating Stacked BGCs per Genome Plot (All Genomes)...")
per_genome_class = bgc.groupby(['genome_name', 'category']).size().unstack(fill_value=0)
per_genome_class['Total'] = per_genome_class.sum(axis=1)

per_genome_class = per_genome_class.sort_values('Total', ascending=True)

categories = [c for c in per_genome_class.columns if c != 'Total']
colors2 = plt.cm.tab20(np.linspace(0, 1, len(categories)))

fig_height = max(10, n_genomes * 0.25)
fig, ax = plt.subplots(figsize=(16, fig_height))
bottom = np.zeros(len(per_genome_class))

for cat, color in zip(categories, colors2):
    vals = per_genome_class[cat].values
    ax.barh(per_genome_class.index, vals, left=bottom, label=cat, color=color, edgecolor='white', linewidth=0.3)
    bottom += vals

ax.set_xlabel('Number of BGCs', fontsize=14)
ax.set_title(f'BGC Category Composition per Genome (n={n_genomes})', fontsize=16, fontweight='bold')
ax.legend(title='BGC Categories', bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=12)

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.margins(y=0.005)

plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "bgcs_stacked_all_genomes.png"), dpi=300, bbox_inches='tight')
plt.close()

# ── 7. PLOT 3: GCF SIZE DISTRIBUTIONS ─────────────────────────────────────────
print("Generating GCF Size Distribution Plot...")
fig, axes = plt.subplots(1, 3, figsize=(18, 5))

for i, cutoff in enumerate([0.3, 0.5, 0.7]):
    sub = families[families['cutoff'] == cutoff]
    gcf_sizes = sub.groupby('family_id').size()
    
    # FIXED: Wrapped gcf_sizes.max() in int() to satisfy range()
    max_size = int(gcf_sizes.max()) if not gcf_sizes.empty else 1
    
    axes[i].hist(gcf_sizes, bins=range(1, max_size + 2), color='steelblue', edgecolor='black', linewidth=0.5, log=True)
    axes[i].axvline(gcf_sizes.median(), color='red', linestyle='--', alpha=0.8, label=f'Median Size: {gcf_sizes.median():.0f}')
    
    axes[i].set_xlabel('Number of BGCs in Family', fontsize=12)
    if i == 0:
        axes[i].set_ylabel('Number of GCFs (log scale)', fontsize=12)
        
    axes[i].set_title(f'Distance Cutoff {cutoff} ({gcf_sizes.nunique()} GCFs)', fontsize=13)
    axes[i].legend()
    axes[i].spines['top'].set_visible(False)
    axes[i].spines['right'].set_visible(False)

plt.suptitle('Gene Cluster Family (GCF) Size Distributions', fontsize=16, fontweight='bold', y=1.05)
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "gcf_size_distribution.png"), dpi=300, bbox_inches='tight')
plt.close()

# ── 8. EXPORT TABLES ──────────────────────────────────────────────────────────
bgc.to_csv(os.path.join(OUT_DIR, "all_bgcs_mapped.tsv"), sep='\t', index=False)
per_genome_class.sort_values('Total', ascending=False).to_csv(os.path.join(OUT_DIR, "bgcs_per_genome_per_class.tsv"), sep='\t')

print(f"\n✅ All PNG outputs and tables strictly saved to {OUT_DIR}")
