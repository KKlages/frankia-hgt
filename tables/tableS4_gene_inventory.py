#!/usr/bin/env python3
"""
build_master_hgt_table.py
Builds the comprehensive Master HGT Annotation Table (Supplementary Table S1)
classifying every gene into T1, T2, T-IGX, or T3.
"""

import os
import pandas as pd
import numpy as np

# ── 1. LOAD BASE FILE ─────────────────────────────────────────────────────────
INPUT_CSV  = "category_tables/hgt_classified.csv"
OUTPUT_TSV = "master_hgt_catalog_table_s1.tsv"

print(f"Loading base dataset from {INPUT_CSV}...")
df = pd.read_csv(INPUT_CSV, low_memory=False)

# Numeric conversions
df['Norm_Alien_Index'] = pd.to_numeric(df['Norm_Alien_Index'], errors='coerce')
df['Norm_Alien_Index_Family'] = pd.to_numeric(df['Norm_Alien_Index_Family'], errors='coerce')
df['Total_Transfer_Probability'] = pd.to_numeric(df['Total_Transfer_Probability'], errors='coerce')
df['Donor_Transfer_Probability'] = pd.to_numeric(df['Donor_Transfer_Probability'], errors='coerce')
df['Terminal_Node_Support'] = pd.to_numeric(df['Terminal_Node_Support'], errors='coerce')

frankia_mask = df['Frankia_Donor'].isin([1, 1.0, '1', True, 'True'])

# ── 2. ASSIGN TIERS & CLASSES ─────────────────────────────────────────────────
print("Assigning Tiers (T1, T2, T-IGX, T3)...")

tier_list = []
class_list = []

for _, r in df.iterrows():
    ai_init  = r['Norm_Alien_Index']
    ai_fam   = r['Norm_Alien_Index_Family']
    p_total  = r['Total_Transfer_Probability']
    p_donor  = r['Donor_Transfer_Probability']
    is_fr_donor = (r['Frankia_Donor'] in [1, 1.0, '1', True, 'True'])
    
    # Check baseline AI
    if pd.isna(ai_init) or ai_init <= 0:
        tier_list.append("T3 — Compositionally Flagged, Topologically Discarded")
        class_list.append("T3-NegInitialAI")
        continue

    # Step 3 Check: Family AI
    if pd.isna(ai_fam) or ai_fam <= 0:
        tier_list.append("T3 — Compositionally Flagged, Topologically Discarded")
        class_list.append("T3-FlippedNative")
        continue

    # Step 4 Check: Reconciled Transfer Prob >= 0.30
    if pd.isna(p_total) or p_total < 0.30:
        tier_list.append("T3 — Compositionally Flagged, Topologically Discarded")
        class_list.append("T3-LowReconciliationProb")
        continue

    # Step 5: Donor Resolution
    if pd.notna(p_donor) and p_donor >= 0.30:
        if not is_fr_donor:
            tier_list.append("T1 — Donor-Resolved Xenolog")
            class_list.append("T1")
        else:
            tier_list.append("T-IGX — Intra-Genus Xenolog (Secondary Transfer)")
            class_list.append("T-IGX")
    else:
        tier_list.append("T2 — Transfer-Confirmed, Donor-Diffuse")
        class_list.append("T2")

df['tier']  = tier_list
df['class'] = class_list

# ── 3. ASSEMBLE TARGET COLUMNS ────────────────────────────────────────────────
# Donor Genus extraction (heuristics from donor string or title if present)
def extract_genus(donor_str):
    if pd.isna(donor_str) or not str(donor_str).strip():
        return ""
    d = str(donor_str).strip()
    if d.startswith("Node_"):
        return "Ancestral_Frankia_Node" if any(k in d for k in ["CcCS1", "GCF_000"]) else "Ancestral_Node"
    # If GCF / GCA accession without genus name, keep accession or blank for lookup
    return d.split("_")[0] if not d.startswith(("GCF_", "GCA_")) else d

# BGC Flag
in_bgc_bool = df['Region_ID'].notna() & (df['Region_ID'].astype(str).str.strip() != '') & (df['Region_ID'].astype(str) != 'nan')

master_df = pd.DataFrame({
    'gene_id':                     df['Protein'],
    'genome':                      df['Genome'],
    'tier':                        df['tier'],
    'class':                       df['class'],
    'initial_AI':                  df['Norm_Alien_Index'].round(4),
    'family_AI':                   df['Norm_Alien_Index_Family'].round(4),
    'total_transfer_prob':         df['Total_Transfer_Probability'].round(3),
    'donor_transfer_prob':         df['Donor_Transfer_Probability'].round(3),
    'donor_taxon':                 df['Donor'].fillna(""),
    'donor_genus':                 df['Donor'].apply(extract_genus),
    'in_BGC':                      in_bgc_bool,
    'BGC_region_id':               df['Region_ID'].fillna(""),
    'BGC_category':                df['BGC_Category'].fillna(""),
    'GCF_id':                      df.get('BGC_ID_x', df.get('BGC_ID', "")).fillna(""),
    'pangenome_compartment':       df['Pangenome_Category'].fillna(""),
    
    # Mobilome hooks (initialized from pipeline if exists, else placeholders)
    'nearest_MGE_type':            df.get('nearest_MGE_type', np.nan),
    'nearest_MGE_distance_bp':     df.get('nearest_MGE_distance_bp', np.nan),
    'in_HGT_block':                df.get('in_HGT_block', np.nan),
    'block_id':                    df.get('block_id', np.nan),
    
    # Phylogenetic Tree Metrics
    'gene_tree_n_taxa':            df.get('gene_tree_n_taxa', np.nan),
    'alignment_length':            df.get('alignment_length', np.nan),
    'UFBoot_at_transfer_node':     df['Terminal_Node_Support'].round(1),
    
    # Count Phyletic Modeling Metrics
    'count_excess_gain':           df.get('count_excess_gain', np.nan),
    'count_multigain_flag':        df.get('count_multigain_flag', np.nan),
    
    # Functional Context
    'annotation_product':          df['Annotation_Product'].fillna("")
})

# ── 4. SUMMARY & SAVE ─────────────────────────────────────────────────────────
print("\n" + "=" * 80)
print("MASTER HGT CATALOG DISTRIBUTION SUMMARY")
print("=" * 80)
summary = master_df['class'].value_counts()
pcts = master_df['class'].value_counts(normalize=True) * 100
for c, count in summary.items():
    print(f"  • {c:<25} : {count:>6,} ({pcts[c]:5.1f}%)")
print("=" * 80)

master_df.to_csv(OUTPUT_TSV, sep='\t', index=False)
print(f"✅ Saved Master HGT Catalog ({len(master_df):,} genes) to:\n   {os.path.abspath(OUTPUT_TSV)}")
