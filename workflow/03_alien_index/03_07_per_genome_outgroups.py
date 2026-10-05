#!/usr/bin/env python3
import os
import pandas as pd

# --- CONFIGURATION ---
HGT_FILE       = 'hgt_candidates_final_clean_final.csv'
GLOBAL_SUMMARY = 'global_donor_species_summary_filtered.csv'
BASE_DIR       = 'split_blast'

print("Loading datasets...")
hgt = pd.read_csv(HGT_FILE)
global_donors = pd.read_csv(GLOBAL_SUMMARY)

# 1. Clean exact donor names in the HGT file to match the global summary
first_token = hgt['qseqid'].astype(str).str.split('|').str[0]
extracted   = first_token.str.extract(r'(GC[FA]_\d+\.\d+)', expand=False)
hgt['genome'] = extracted.fillna(first_token)
hgt['exact_donor'] = hgt['top_out_stitle'].str.extract(r'\[([^\]]+)\]$')
hgt['exact_donor'] = hgt['exact_donor'].fillna(hgt['top_out_sscinames'])
hgt['exact_donor'] = hgt['exact_donor'].str.replace("MULTISPECIES: ", "").str.replace("unclassified ", "")

# 2. Create mapping dictionaries from your global summary
gcf_map = dict(zip(global_donors['exact_donor'], global_donors['GCF_Accession']))
avail_map = dict(zip(global_donors['exact_donor'], global_donors['Files_Available']))

# 3. Iterate through every genome and create the files
genomes = hgt['genome'].unique()
print(f"Generating per-genome outgroup files for {len(genomes)} genomes...")

for genome_id in genomes:
    genome_folder = os.path.join(BASE_DIR, genome_id)
    os.makedirs(genome_folder, exist_ok=True)
    
    # Get just the hits for this specific Frankia genome
    g_hgt = hgt[hgt['genome'] == genome_id]
    
    # Count how many HGTs came from each donor
    donor_counts = g_hgt['exact_donor'].value_counts().reset_index()
    donor_counts.columns = ['Donor_Name', 'HGT_Hits_Count']
    
    # Map the GCF Accessions and Availability from the global summary
    donor_counts['GCF_Accession'] = donor_counts['Donor_Name'].map(gcf_map).fillna("No Assembly Found")
    donor_counts['File_Available'] = donor_counts['Donor_Name'].map(avail_map).fillna("Unknown")
    
    # --- GENERATE: donor_stats.csv & donor_assembly_stats.csv ---
    # This is your complete tracking file for this genome
    stats_csv = os.path.join(genome_folder, "donor_stats.csv")
    donor_counts.to_csv(stats_csv, index=False)
    
    # --- GENERATE: tree_outgroups.csv ---
    # This is the filtered file containing ONLY donors that have a valid GCF/GCA to download for the trees
    valid_outgroups = donor_counts[donor_counts['GCF_Accession'].str.contains(r'^GC[FA]_', na=False)]
    out_csv = os.path.join(genome_folder, "tree_outgroups.csv")
    valid_outgroups.to_csv(out_csv, index=False)

print("✅ Success! Every genome folder now has 'tree_outgroups.csv' and 'donor_stats.csv'!")
