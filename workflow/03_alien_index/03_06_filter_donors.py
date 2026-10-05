#!/usr/bin/env python3
"""
filter_donor_summary.py
------------------------
Filters global_donor_species_summary.csv to remove:
  1. Genuine eukaryotes (plants, animals, fungi)
  2. Donors with no available genome assembly
  
While correctly handling:
  - Miscategorised bacteria (Rhodococcus, Serratia, Rothia, Gordonia)
    that get wrong kingdom due to NCBI multiple taxid ambiguity
  - Archaea: kept
  - Unknown/Lookup Error: kept (conservative)
"""

import pandas as pd

IN_FILE  = 'global_donor_species_summary.csv'
OUT_FILE = 'global_donor_species_summary_filtered.csv'

# ── KNOWN BACTERIA MISCATEGORISED BY NCBI TAXID AMBIGUITY ────────────────────
# These are genera where NCBI returns multiple taxids and picks the wrong one.
# Verified manually — all are Actinobacteria/Proteobacteria.
KNOWN_BACTERIA = {
    'Rhodococcus',
    'Serratia',
    'Rothia',
    'Gordonia',
}

# ── KINGDOMS TO DROP ──────────────────────────────────────────────────────────
DROP_KINGDOMS = {'Viridiplantae', 'Metazoa', 'Heunggongvirae', 'Eukaryota', 'Fungi'}

# ── LOAD ──────────────────────────────────────────────────────────────────────
print(f"Loading {IN_FILE}...")
df = pd.read_csv(IN_FILE)
print(f"  {len(df)} total donors")

# ── PATCH KNOWN MISCATEGORISED BACTERIA ───────────────────────────────────────
patched = df['exact_donor'].isin(KNOWN_BACTERIA) & df['Kingdom'].isin(DROP_KINGDOMS)
if patched.any():
    print(f"\nPatching {patched.sum()} known bacteria miscategorised as eukaryotes:")
    for name in df.loc[patched, 'exact_donor'].tolist():
        print(f"  {name} -> Bacteria")
    df.loc[patched, 'Kingdom'] = 'Bacteria'

# ── IDENTIFY ROWS TO DROP ─────────────────────────────────────────────────────
# 1. Genuine Eukaryotes
mask_euk = df['Kingdom'].isin(DROP_KINGDOMS)

# 2. No Assembly Found (or NaN)
mask_no_asm = (df['GCF_Accession'] == 'No Assembly Found') | df['GCF_Accession'].isna()

# Combine both drop conditions
to_drop = mask_euk | mask_no_asm

# Split for clean reporting (don't double-print if an eukaryote ALSO had no assembly)
dropped_euk = df[mask_euk]
dropped_no_asm = df[mask_no_asm & ~mask_euk]

print(f"\n--- DROPPING GENUINE EUKARYOTES ({len(dropped_euk)}) ---")
if not dropped_euk.empty:
    print(dropped_euk[['exact_donor', 'Kingdom']].to_string(index=False))

print(f"\n--- DROPPING MISSING ASSEMBLIES ({len(dropped_no_asm)}) ---")
if not dropped_no_asm.empty:
    # Print the donor name and how many genes we are losing from them
    print(dropped_no_asm[['exact_donor', 'Total_Genes']].to_string(index=False))

# ── FILTER THE DATAFRAME ──────────────────────────────────────────────────────
df_clean = df[~to_drop].copy()

# ── KINGDOM SUMMARY ───────────────────────────────────────────────────────────
print(f"\n{'='*50}")
print("KINGDOM BREAKDOWN (filtered)")
print(f"{'='*50}")
for kingdom, count in df_clean['Kingdom'].value_counts().items():
    print(f"  {kingdom:<25} {count}")
print(f"{'='*50}")
print(f"\nKept:    {len(df_clean)} / {len(df)} donors")
print(f"Dropped: {to_drop.sum()} total")

# ── SAVE ──────────────────────────────────────────────────────────────────────
df_clean.to_csv(OUT_FILE, index=False)
print(f"\n✅ Saved to {OUT_FILE}")
