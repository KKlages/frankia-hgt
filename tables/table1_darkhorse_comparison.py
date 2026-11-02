#!/usr/bin/env python3
"""
compare_gtari.py
----------------
Compares Gtari et al. (DarkHorse) HGT counts with our BLAST-based putative counts
AND our confirmed HGT counts for overlapping strains. Calculates correlation statistics.

Confirmed count = number of rows per unique Genome in final_hgt_table.csv
(no additional filtering; genomes absent from the table get 0).
"""

import pandas as pd
import numpy as np
from scipy import stats
import os
import re

HGT_CSV         = "/data/kilian/stockholm_internship/paper_run/results/hgt_candidates_final_clean_final.csv"
FINAL_TABLE     = "/data/kilian/stockholm_internship/paper_run/phylogeny_part/category_tables/final_hgt_table.csv"
GTARI_TXT       = "Ghatari_analysis_results.txt"
OUT_TSV         = "gtari_vs_ours_comparison.tsv"

# ── 1. PARSE GTARI FILE ───────────────────────────────────────────────────────
rows = []
print(f"Loading Gtari results from {GTARI_TXT}...")

with open(GTARI_TXT) as f:
    for line in f:
        line_clean = line.strip()
        if not line_clean:
            continue

        # Split on any whitespace (handles spaces or tabs)
        tokens = line_clean.split()
        if not tokens:
            continue

        # Only process lines that start with an NCBI assembly accession
        if tokens[0].startswith(('GCF_', 'GCA_')):
            gcf_match = re.search(r'(GC[FA]_\d+\.\d+)', tokens[0])
            gcf = gcf_match.group(1) if gcf_match else tokens[0]

            # Last column is HGT count, second-to-last is genome size, third-to-last is clade
            hgt_gtari   = int(tokens[-1].replace(',', ''))
            genome_size = int(tokens[-2].replace(',', ''))
            clade       = tokens[-3]
            strain      = " ".join(tokens[1:-3])

            rows.append({
                'GCF':         gcf,
                'Strain':      strain,
                'Clade':       clade,
                'Genome_size': genome_size,
                'HGT_Gtari':   hgt_gtari,
            })

gtari = pd.DataFrame(rows)
print(f"Gtari entries: {len(gtari)}")


# ── 2. LOAD OUR PUTATIVE HGT COUNTS ───────────────────────────────────────────
print(f"\nLoading Putative HGT candidates from {HGT_CSV}...")
hgt = pd.read_csv(HGT_CSV)

# Extract standard accession (e.g. GCF_000058485.1) from qseqid
hgt['genome'] = hgt['qseqid'].astype(str).str.extract(r'(GC[FA]_\d+\.\d+)', expand=False)
if hgt['genome'].isna().all():
    # Fallback to split by '|' if not in GCF_ format
    hgt['genome'] = hgt['qseqid'].astype(str).str.split('|').str[0]

our_putative_counts = hgt.groupby('genome').size().reset_index(name='HGT_Ours_Putative')
print(f"Our genomes with putative HGT candidates: {len(our_putative_counts)}")


# ── 3. LOAD OUR CONFIRMED HGT COUNTS (rows per genome in final_hgt_table.csv) ─
if os.path.exists(FINAL_TABLE):
    print(f"\nLoading confirmed HGT genes from {FINAL_TABLE}...")
    final_df = pd.read_csv(FINAL_TABLE, usecols=["Genome"], low_memory=False)

    # Extract clean accession from Genome column if needed
    final_df['Genome_clean'] = (
        final_df['Genome'].astype(str)
        .str.extract(r'(GC[FA]_\d+\.\d+)', expand=False)
        .fillna(final_df['Genome'].astype(str))
    )

    our_confirmed_counts = (
        final_df.groupby("Genome_clean")
        .size()
        .reset_index(name="HGT_Ours_Confirmed")
    )
    print(f"Rows in final table: {len(final_df):,} across {len(our_confirmed_counts)} genomes")
else:
    print(f"\n⚠️  Warning: {FINAL_TABLE} not found. Confirmed counts will default to 0.")
    our_confirmed_counts = pd.DataFrame(columns=["Genome_clean", "HGT_Ours_Confirmed"])


# ── 4. MERGE DATASETS ─────────────────────────────────────────────────────────
merged = gtari.merge(our_putative_counts, left_on='GCF', right_on='genome', how='left')
merged['HGT_Ours_Putative'] = merged['HGT_Ours_Putative'].fillna(0).astype(int)
merged = merged.drop(columns=['genome'], errors='ignore')

merged = merged.merge(our_confirmed_counts, left_on='GCF', right_on='Genome_clean', how='left')
merged['HGT_Ours_Confirmed'] = merged['HGT_Ours_Confirmed'].fillna(0).astype(int)
merged = merged.drop(columns=['Genome_clean'], errors='ignore')


# ── 5. SAVE COMPARISON TABLE ──────────────────────────────────────────────────
merged.to_csv(OUT_TSV, sep='\t', index=False)
print(f"\n✅ Saved comparison to {OUT_TSV}")


# ── 6. CORRELATION ANALYSIS ───────────────────────────────────────────────────
overlap = merged[merged['HGT_Ours_Putative'] > 0].copy()
print(f"\nStrains analyzed in both datasets: {len(overlap)} / {len(gtari)}")
print(f"Strains in Gtari but not in ours: {len(merged[merged['HGT_Ours_Putative'] == 0])}")

if len(overlap) >= 3:
    p_put_r,  p_put_p  = stats.pearsonr(overlap['HGT_Gtari'], overlap['HGT_Ours_Putative'])
    s_put_r, s_put_p   = stats.spearmanr(overlap['HGT_Gtari'], overlap['HGT_Ours_Putative'])

    p_conf_r,  p_conf_p = stats.pearsonr(overlap['HGT_Gtari'], overlap['HGT_Ours_Confirmed'])
    s_conf_r, s_conf_p  = stats.spearmanr(overlap['HGT_Gtari'], overlap['HGT_Ours_Confirmed'])

    print()
    print("=" * 65)
    print(f"CORRELATION ANALYSIS (n = {len(overlap)} overlapping strains)")
    print("=" * 65)
    print("  1. Gtari (DarkHorse) vs. Our Putative Candidates (BLAST):")
    print(f"     Pearson  r = {p_put_r:+.4f}  (p = {p_put_p:.4e})")
    print(f"     Spearman r = {s_put_r:+.4f}  (p = {s_put_p:.4e})")
    print("-" * 65)
    print("  2. Gtari (DarkHorse) vs. Our Confirmed HGTs (final table):")
    print(f"     Pearson  r = {p_conf_r:+.4f}  (p = {p_conf_p:.4e})")
    print(f"     Spearman r = {s_conf_r:+.4f}  (p = {s_conf_p:.4e})")
    print("=" * 65)
else:
    print("\nNot enough overlapping strains for correlation.")


# ── 7. PRINT COMPARISON TABLE ─────────────────────────────────────────────────
print()
print("=" * 95)
print(f"{'GCF':<18} {'Strain':<14} {'Clade':<6} {'Gtari':>8} {'Putative':>10} {'Confirmed':>10} {'Ratio (Conf)':>12}")
print("-" * 95)
for _, row in merged.iterrows():
    ratio = f"{row['HGT_Ours_Confirmed']/row['HGT_Gtari']:.2f}" if row['HGT_Gtari'] > 0 else 'N/A'
    putative  = str(int(row['HGT_Ours_Putative'])) if row['HGT_Ours_Putative'] > 0 else '-'
    confirmed = str(int(row['HGT_Ours_Confirmed'])) if row['HGT_Ours_Confirmed'] > 0 else '-'
    print(f"{row['GCF']:<18} {row['Strain']:<14} {row['Clade']:<6} {row['HGT_Gtari']:>8} {putative:>10} {confirmed:>10} {ratio:>12}")
print("=" * 95)
