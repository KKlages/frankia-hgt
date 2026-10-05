#!/usr/bin/env python3
"""
integrate_count_with_hgt.py

Merges Count ML posterior results with the master AleRax + Pangenome + BGC table
AND with the final HGT table (final_hgt_table.csv, all verified HGT genes).

The final HGT table defines which orthogroups are HGT. The master table supplies the
full candidate screen (needed for the rejected-candidate control set) and
pangenome/BGC annotations for non-HGT orthogroups.

Validates HGT orthogroups against:
  1. The True Whole-Pangenome Background (all non-HGT orthogroups in Count)
  2. The Candidate Control Subset (rejected candidate orthogroups)
and breaks the HGT set down by foreign / tier-1 / HGT category.
"""

import pandas as pd
import numpy as np
from pathlib import Path
from scipy.stats import mannwhitneyu, fisher_exact

# ── 1. CONFIGURATION & PATHS ──────────────────────────────────────────────────
BASE_DIR      = Path("/data/kilian/stockholm_internship/paper_run/phylogeny_part")
MASTER_CSV    = BASE_DIR / "alerax_donor_transfer_summary_with_pangenome_bgc_family_ai.csv"
FINAL_HGT_CSV = BASE_DIR / "category_tables" / "final_hgt_table.csv"
COUNT_FILE    = BASE_DIR / "count_results_1"
OUT_CSV       = BASE_DIR / "master_table_with_count_and_hgt.csv"
OUT_FINAL_CSV = BASE_DIR / "category_tables" / "final_hgt_table_with_count.csv"

# ── 2. LOAD COUNT RESULTS (ALL ORTHOGROUPS) ───────────────────────────────────
print(f"📂 Loading Count results from: {COUNT_FILE}")

count_raw = pd.read_csv(
    COUNT_FILE,
    sep="\t",
    comment="#",
    low_memory=False
)
count_raw.columns = [c.strip() for c in count_raw.columns]

count_summary = pd.DataFrame({
    'Orthogroup':         count_raw['Family'].astype(str).str.strip(),
    'Count_Rarity':       pd.to_numeric(count_raw.get('Rarity', 0.0), errors='coerce').fillna(0.0),
    'Count_Gains':        pd.to_numeric(count_raw.get('Gains', 1.0), errors='coerce').fillna(1.0),
    'Count_Losses':       pd.to_numeric(count_raw.get('Losses', 0.0), errors='coerce').fillna(0.0),
    'Count_Expansions':   pd.to_numeric(count_raw.get('Expansions', 0.0), errors='coerce').fillna(0.0),
    'Count_Contractions': pd.to_numeric(count_raw.get('Contractions', 0.0), errors='coerce').fillna(0.0)
})

# Excess Gains beyond baseline 1.0
count_summary['Count_Excess_Gains'] = (count_summary['Count_Gains'] - 1.0).clip(lower=0.0)
count_summary['Count_Multi_Gain']   = count_summary['Count_Gains'] > 1.05

count_cols = [c for c in count_summary.columns if c != 'Orthogroup']
print(f"  -> Successfully parsed {len(count_summary):,} Orthogroups from Count.")


def bgc_flag(df):
    """True where a gene sits in a BGC region (non-empty Region_ID)."""
    if 'Region_ID' not in df.columns:
        return pd.Series(False, index=df.index)
    reg = df['Region_ID'].astype(str).str.strip()
    return df['Region_ID'].notna() & (reg != '') & (reg != 'nan')


# ── 3. LOAD FINAL HGT TABLE AND MASTER TABLE; MERGE WITH COUNT ────────────────
print(f"\n📂 Loading final HGT table from: {FINAL_HGT_CSV}")
final_df = pd.read_csv(FINAL_HGT_CSV, low_memory=False)
final_df['Orthogroup'] = final_df['Orthogroup'].astype(str).str.strip()
final_df['is_bgc_clean'] = bgc_flag(final_df)

if 'HGT_gene' in final_df.columns:
    hgt_mask = pd.to_numeric(final_df['HGT_gene'], errors='coerce') == 1
else:
    print("  ⚠ 'HGT_gene' column missing; treating every row of the final table as HGT.")
    hgt_mask = pd.Series(True, index=final_df.index)

print(f"  -> {len(final_df):,} rows, {int(hgt_mask.sum()):,} flagged HGT_gene == 1, "
      f"{final_df.loc[hgt_mask, 'Orthogroup'].nunique():,} unique HGT orthogroups")

final_with_count = final_df.merge(count_summary, on="Orthogroup", how="left")
n_missing = int(final_with_count['Count_Gains'].isna().sum())
print(f"  -> Count data found for {len(final_with_count) - n_missing:,}/{len(final_with_count):,} HGT genes"
      + (f"  ⚠ {n_missing:,} without Count match (orthogroup names differ?)" if n_missing else ""))
final_with_count.to_csv(OUT_FINAL_CSV, index=False)
print(f"✅ Saved final HGT table with Count data to: {OUT_FINAL_CSV}")

print(f"\n📂 Loading Master dataset from: {MASTER_CSV}")
master_df = pd.read_csv(MASTER_CSV, low_memory=False)
master_df['Orthogroup'] = master_df['Orthogroup'].astype(str).str.strip()
master_df['is_bgc_clean'] = bgc_flag(master_df)

merged_df = master_df.merge(count_summary, on="Orthogroup", how="left")
merged_df.to_csv(OUT_CSV, index=False)
print(f"✅ Saved updated master table with Count data to: {OUT_CSV}")

# ── 4. DEFINE HGT VS. BACKGROUND ORTHOGROUPS ──────────────────────────────────
# HGT orthogroups come from the FINAL HGT table; the candidate screen from the master table.
hgt_ogs_set = set(final_df.loc[hgt_mask, 'Orthogroup'].dropna().unique())
all_candidates_ogs_set = set(master_df['Orthogroup'].dropna().unique()) | set(final_df['Orthogroup'].dropna().unique())

in_count = hgt_ogs_set & set(count_summary['Orthogroup'])
print(f"\n  -> {len(in_count):,}/{len(hgt_ogs_set):,} HGT orthogroups are present in the Count results")

count_summary['Is_HGT_Family'] = count_summary['Orthogroup'].isin(hgt_ogs_set)
count_summary['In_Candidate_Screen'] = count_summary['Orthogroup'].isin(all_candidates_ogs_set)

og_hgt       = count_summary[count_summary['Is_HGT_Family']].copy()
og_true_bg   = count_summary[~count_summary['Is_HGT_Family']].copy()
og_cand_ctrl = count_summary[count_summary['In_Candidate_Screen'] & (~count_summary['Is_HGT_Family'])].copy()

# ── 5. STATISTICAL VALIDATION ─────────────────────────────────────────────────
print("\n" + "="*85)
print(f"     INDEPENDENT PHYLETIC VALIDATION: ALERAX HGT vs. COUNT ({len(count_summary):,} OGs)")
print("="*85)

h_multi  = int(og_hgt['Count_Multi_Gain'].sum())
h_single = len(og_hgt) - h_multi
bg_multi  = int(og_true_bg['Count_Multi_Gain'].sum())
bg_single = len(og_true_bg) - bg_multi

odds_bg, p_fish_bg = fisher_exact([[h_multi, h_single], [bg_multi, bg_single]], alternative='greater')
_, p_mwu_bg = mannwhitneyu(og_hgt['Count_Excess_Gains'], og_true_bg['Count_Excess_Gains'], alternative='greater')

print(f"1. BENCHMARK AGAINST TRUE PANGENOME BACKGROUND (Total OGs = {len(count_summary):,}):")
print(f"   • Verified HGT Orthogroups:        {len(og_hgt):>6,} ({len(og_hgt)/len(count_summary)*100:5.1f}%)")
print(f"   • Non-HGT Background Orthogroups: {len(og_true_bg):>6,} ({len(og_true_bg)/len(count_summary)*100:5.1f}%)")
print(f"   ──────────────────────────────────────────────────────────────────────────")
print(f"   • Recurrent Multi-Gains (>1.0):")
print(f"     - HGT Families:                  {h_multi:>5,} / {len(og_hgt):,} ({h_multi/len(og_hgt)*100:.1f}%)")
print(f"     - True Pangenome Background:     {bg_multi:>5,} / {len(og_true_bg):,} ({bg_multi/len(og_true_bg)*100:.1f}%)")
print(f"   • Fisher's Exact Test Multi-Gain:  Odds Ratio = {odds_bg:.2f}, p-value = {p_fish_bg:.3e}")
print(f"   • Mann-Whitney U Excess Gains:     p-value    = {p_mwu_bg:.3e}")
print(f"     (Mean Excess Gains: HGT = {og_hgt['Count_Excess_Gains'].mean():.3f} vs. Background = {og_true_bg['Count_Excess_Gains'].mean():.3f})")

c_multi  = int(og_cand_ctrl['Count_Multi_Gain'].sum())
c_single = len(og_cand_ctrl) - c_multi

if len(og_cand_ctrl) > 0:
    odds_ctrl, p_fish_ctrl = fisher_exact([[h_multi, h_single], [c_multi, c_single]], alternative='greater')
    p_ctrl_str = f"Odds Ratio = {odds_ctrl:.2f}, p-value = {p_fish_ctrl:.3e}"
else:
    p_ctrl_str = "N/A"

print(f"\n2. STRESS TEST AGAINST REJECTED CANDIDATE CONTROLS (n = {len(og_cand_ctrl):,} OGs):")
if len(og_cand_ctrl) > 0:
    print(f"   • Multi-Gains in Rejected Controls: {c_multi:>5,} / {len(og_cand_ctrl):,} ({c_multi/len(og_cand_ctrl)*100:.1f}%)")
else:
    print("   • No rejected candidate controls found.")
print(f"   • Fisher's Exact Test vs Controls: {p_ctrl_str}")
print("="*85)

# ── 6. PANGENOMIC COMPARTMENTS & BGC BREAKDOWN ─────────────────────────────────
# Annotations from the master table (all candidates) plus the final HGT table (all HGT genes).
annot = pd.concat(
    [final_df[['Orthogroup', 'Pangenome_Category', 'is_bgc_clean']],
     master_df[['Orthogroup', 'Pangenome_Category', 'is_bgc_clean']]],
    ignore_index=True
)
pan_map = annot.dropna(subset=['Pangenome_Category']).groupby('Orthogroup')['Pangenome_Category'].first().to_dict()
bgc_map = annot.groupby('Orthogroup')['is_bgc_clean'].any().to_dict()

count_summary['Pangenome_Category'] = count_summary['Orthogroup'].map(pan_map)
count_summary['is_bgc_clean'] = count_summary['Orthogroup'].map(bgc_map).fillna(False).astype(bool)

print("\n" + "-"*85)
print(f"{'Category':<22} | {'OG Count':<10} | {'Mean Total Gains':<18} | {'Multi-Gain (>1) %':<18}")
print("-"*85)

for cat in ['Cloud', 'Shell', 'Soft-core', 'Core']:
    grp = count_summary[count_summary['Pangenome_Category'] == cat]
    if len(grp) == 0: continue
    multi_pct = (grp['Count_Multi_Gain'].sum() / len(grp)) * 100
    print(f"{cat:<22} | {len(grp):>9,} | {grp['Count_Gains'].mean():>16.2f} | {multi_pct:>16.1f}%")

bgc_ogs     = count_summary[count_summary['is_bgc_clean'] == True]
non_bgc_ogs = count_summary[count_summary['is_bgc_clean'] == False]

if len(bgc_ogs) > 0:
    bgc_multi_pct = (bgc_ogs['Count_Multi_Gain'].sum() / len(bgc_ogs)) * 100
    print(f"{'BGC Orthogroups':<22} | {len(bgc_ogs):>9,} | {bgc_ogs['Count_Gains'].mean():>16.2f} | {bgc_multi_pct:>16.1f}%")

if len(non_bgc_ogs) > 0:
    non_bgc_multi_pct = (non_bgc_ogs['Count_Multi_Gain'].sum() / len(non_bgc_ogs)) * 100
    print(f"{'Non-BGC Orthogroups':<22} | {len(non_bgc_ogs):>9,} | {non_bgc_ogs['Count_Gains'].mean():>16.2f} | {non_bgc_multi_pct:>16.1f}%")

print("="*85)

# ── 7. HGT SUBSETS FROM THE FINAL TABLE vs. TRUE BACKGROUND ───────────────────
# Each subset = orthogroups containing >=1 gene of that class. An orthogroup with genes
# of several classes appears in each of them, so subsets overlap.
def flag(col):
    if col not in final_df.columns:
        return None
    return pd.to_numeric(final_df[col], errors='coerce') == 1


subsets = [("All HGT genes (HGT_gene == 1)", hgt_mask)]
f_foreign, f_tier1 = flag('foreign_hgt_gene'), flag('foreign_hgt_tier1')
if f_foreign is not None:
    subsets.append(("Foreign HGT (foreign_hgt_gene == 1)", hgt_mask & f_foreign))
    subsets.append(("HGT, not foreign (foreign_hgt_gene == 0)", hgt_mask & ~f_foreign))
if f_tier1 is not None:
    subsets.append(("Foreign HGT tier 1", hgt_mask & f_tier1))
if 'HGT_Category' in final_df.columns:
    for cat in sorted(final_df.loc[hgt_mask, 'HGT_Category'].dropna().unique()):
        subsets.append((f"Category: {cat}", hgt_mask & (final_df['HGT_Category'] == cat)))

print("\nHGT SUBSETS vs. TRUE PANGENOME BACKGROUND (one-sided tests, HGT > background)")
print("-"*125)
print(f"{'Subset':<52} | {'OGs':>6} | {'Multi-Gain %':>12} | {'Mean Excess':>11} | {'OR':>6} | {'Fisher p':>9} | {'MWU p':>9}")
print("-"*125)
print(f"{'Non-HGT background':<52} | {len(og_true_bg):>6,} | {bg_multi/len(og_true_bg)*100:>11.1f}% | "
      f"{og_true_bg['Count_Excess_Gains'].mean():>11.3f} | {'-':>6} | {'-':>9} | {'-':>9}")

subset_rows = []
for label, mask in subsets:
    og_set = set(final_df.loc[mask, 'Orthogroup'].dropna())
    og_sub = count_summary[count_summary['Orthogroup'].isin(og_set)]
    if len(og_sub) == 0:
        continue
    m = int(og_sub['Count_Multi_Gain'].sum())
    odds, p_f = fisher_exact([[m, len(og_sub) - m], [bg_multi, bg_single]], alternative='greater')
    _, p_m = mannwhitneyu(og_sub['Count_Excess_Gains'], og_true_bg['Count_Excess_Gains'], alternative='greater')
    print(f"{label[:52]:<52} | {len(og_sub):>6,} | {m/len(og_sub)*100:>11.1f}% | "
          f"{og_sub['Count_Excess_Gains'].mean():>11.3f} | {odds:>6.2f} | {p_f:>9.2e} | {p_m:>9.2e}")
    subset_rows.append({'Subset': label, 'OG_Count': len(og_sub), 'Multi_Gain_OGs': m,
                        'Multi_Gain_Pct': m / len(og_sub) * 100,
                        'Mean_Excess_Gains': og_sub['Count_Excess_Gains'].mean(),
                        'Odds_Ratio': odds, 'Fisher_p': p_f, 'MWU_p': p_m})
print("-"*125)

out_subsets = BASE_DIR / "category_tables" / "count_validation_hgt_subsets.csv"
pd.DataFrame(subset_rows).to_csv(out_subsets, index=False)
print(f"✅ Saved subset validation table to: {out_subsets}")
