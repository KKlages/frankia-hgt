#!/usr/bin/env python3
"""
generate_master_bgc_hgt_table.py
--------------------------------
Combines:
  1. all_bgcs_mapped.tsv (For BGC region metadata and GBK file paths)
  2. AntiSMASH .gbk files (To extract exact gene start/end coordinates and strand)
  3. alerax_donor_transfer_summary_annotated.csv (For AI values, donors, and AleRax probabilities)

Output: A single comprehensive master CSV table containing all integrated data.
"""

import os
import sys
import pandas as pd
from Bio import SeqIO
import re
# --- PATH CONFIGURATION ---
BASE_DIR          = "/data/kilian/stockholm_internship/paper_run/phylogeny_part"
BGC_TSV           = "/data/kilian/stockholm_internship/paper_run/bigscape_summary/all_bgcs_mapped.tsv"
ALERAX_SUMMARY = os.path.join(BASE_DIR, "category_tables", "hgt_classified.csv")
OUTPUT_MASTER_CSV = os.path.join(BASE_DIR, "master_bgc_hgt_report.csv")

def main():
    # Verify inputs
    for path, name in [(BGC_TSV, "BGC mapping TSV"), (ALERAX_SUMMARY, "AleRax summary CSV")]:
        if not os.path.exists(path):
            print(f"❌ Error: {name} not found at: {path}")
            sys.exit(1)

    print(f"Loading AleRax summary data from: {ALERAX_SUMMARY}...")
    alerax_df = pd.read_csv(ALERAX_SUMMARY, low_memory=False)
    
    # Clean/standardize identifier columns
    alerax_df['Genome'] = alerax_df['Genome'].astype(str).str.strip()
    alerax_df['Protein'] = alerax_df['Protein'].astype(str).str.strip()

    print(f"Loading BGC mapping from: {BGC_TSV}...")
    bgc_df = pd.read_csv(BGC_TSV, sep="\t")

    print("Parsing AntiSMASH region GenBank files for exact gene coordinates...")
    
    # We will build a lookup or a list of expanded records mapping BGCs to genes
    master_records = []
    
    # Cache parsed GBK contents to avoid opening the same file multiple times
    gbk_cache = {}

    for idx, row in bgc_df.iterrows():
        gbk_path = row['gbk_path']
        genome_id = row['genome_id']
        bgc_id = row['bgc_id']
        bgc_product = row['product']
        bgc_category = row['category']

        if not os.path.exists(gbk_path):
            continue

        region_id = os.path.basename(gbk_path).replace('.gbk', '')

        # Parse GenBank file
        if gbk_path not in gbk_cache:
            try:
                gbk_cache[gbk_path] = list(SeqIO.parse(gbk_path, 'genbank'))
            except Exception:
                gbk_cache[gbk_path] = []

        records = gbk_cache[gbk_path]
        for record in records:
            for feat in record.features:
                if feat.type == 'CDS' and 'locus_tag' in feat.qualifiers:
                    lt = feat.qualifiers['locus_tag'][0]
                    gene_product = feat.qualifiers.get('product', ['hypothetical protein'])[0]
                    gene_kind = feat.qualifiers.get('gene_kind', ['other'])[0]
                    start_pos = int(feat.location.start)
                    end_pos = int(feat.location.end)
                    strand = int(feat.location.strand)

                    master_records.append({
                        'Genome': genome_id,
                        'Protein': lt,
                        'BGC_ID': bgc_id,
                        'Region_ID': region_id,
                        'BGC_Product': bgc_product,
                        'BGC_Category': bgc_category,
                        'Gene_Kind': gene_kind,
                        'Annotation_Product': gene_product,
                        'Start_Coord': start_pos,
                        'End_Coord': end_pos,
                        'Strand': strand
                    })

    # Convert gene mapping records to DataFrame
    genes_df = pd.DataFrame(master_records)
    print(f"  -> Extracted {len(genes_df):,} total gene features inside BGC regions.")

    # Merge spatial BGC gene records with the AleRax/HGT summary table
    print("Merging spatial BGC data with HGT and AleRax metrics...")
    
    # The HGT table still carries BGC columns from earlier merges (BGC_ID, BGC_ID_x, BGC_ID_y, ...).
    # Drop them so that BGC information comes only from the antiSMASH GenBank files.
    dup = [c for c in alerax_df.columns
           if c not in ("Genome", "Protein")
           and (c in genes_df.columns or re.sub(r"_[xy]$", "", c) in genes_df.columns)]
    alerax_df = alerax_df.drop(columns=dup)
    print(f"  -> Dropped {len(dup)} stale BGC columns from the HGT table: {', '.join(dup)}")

    master_df = pd.merge(genes_df, alerax_df, on=["Genome", "Protein"], how="inner")
    # Reorder columns logically for readability
    preferred_cols = [
        'Genome', 'Protein', 'BGC_ID', 'Region_ID', 'BGC_Product', 'BGC_Category',
        'Gene_Kind', 'Annotation_Product', 'Start_Coord', 'End_Coord', 'Strand',
        'Norm_Alien_Index', 'Total_Transfer_Probability', 'Donor', 
        'Donor_Transfer_Probability', 'Frankia_Donor', 'Node_Transfer', 'BGC_Gene'
    ]
    
    # Keep any extra columns safely included
    existing_cols = [c for c in preferred_cols if c in master_df.columns]
    extra_cols = [c for c in master_df.columns if c not in existing_cols]
    master_df = master_df[existing_cols + extra_cols]

    # Save to CSV
    print(f"\nWriting master report to: {OUTPUT_MASTER_CSV}...")
    master_df.to_csv(OUTPUT_MASTER_CSV, index=False)

    print("="*60)
    print("MASTER TABLE GENERATION COMPLETE")
    print("="*60)
    print(f"  Total BGC-associated HGT genes matched : {len(master_df):,}")
    print(f"  Master Table File Path                 : {OUTPUT_MASTER_CSV}")
    print("="*60)
    print("\n✅ Success! You now have a complete, coordinate-resolved master table.")

if __name__ == "__main__":
    main()
