#!/usr/bin/env python3
"""
09_07_diagnose_and_filter_hgt.py
Filter HGT candidates using the AUTHORITATIVE in_final_tree status from each
genome's GToTree output (Genomes_summary_info.tsv).
Rewrites tree_outgroups.csv and extracts the valid query FASTA files.
"""
import os
import re
import pandas as pd

HGT_FILE      = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/results/paper_run/hgt_candidates_final_clean_final.csv"
SUMMARY_FILE  = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/results/paper_run/global_donor_species_summary_filtered.csv"
SPLIT_DIR     = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/results/paper_run/split_blast"
SPECIES_DIR   = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/species_trees"
GENOME_LIST = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/second_run.txt"
FRANKIA_FAA   = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/database/clustered_nr/all_frankia_proteins.faa"

def strip_version(acc):
    """GCF_005519465.1 -> GCF_005519465, for robust matching against GToTree IDs."""
    if pd.isna(acc):
        return acc
    return re.sub(r'\.\d+$', '', str(acc).strip())

print("Loading HGT + donor summary...")
hgt = pd.read_csv(HGT_FILE)
donors = pd.read_csv(SUMMARY_FILE)

hgt['exact_donor'] = hgt['top_out_stitle'].str.extract(r'\[([^\]]+)\]$')
hgt['exact_donor'] = hgt['exact_donor'].fillna(hgt['top_out_sscinames'])
hgt['exact_donor'] = hgt['exact_donor'].str.replace("MULTISPECIES: ", "").str.replace("unclassified ", "")
gcf_map = dict(zip(donors['exact_donor'], donors['GCF_Accession']))
hgt['GCF_Accession'] = hgt['exact_donor'].map(gcf_map).fillna("No Assembly Found")
hgt['GCF_base'] = hgt['GCF_Accession'].apply(strip_version)

print(f"Total HGT rows: {len(hgt):,}  |  Unique qseqid: {hgt['qseqid'].nunique():,}")
print(f"Rows with no assembly match: {(hgt['GCF_Accession']=='No Assembly Found').sum():,}")

with open(GENOME_LIST) as f:
    valid_genomes = [l.strip() for l in f if l.strip()]

summary_rows = []
all_kept_qseqids = set()

for genome in valid_genomes:
    outgroups_csv    = os.path.join(SPLIT_DIR, genome, "tree_outgroups.csv")
    tree_summary_tsv = os.path.join(SPECIES_DIR, genome, "gtotree_out", "Genomes_summary_info.tsv")

    if not os.path.exists(outgroups_csv):
        continue
    if not os.path.exists(tree_summary_tsv):
        print(f"  [{genome}] WARNING: no Genomes_summary_info.tsv found, skipping")
        continue

    outgroups_df = pd.read_csv(outgroups_csv)
    n_candidate_outgroups = len(outgroups_df)

    tree_df = pd.read_csv(tree_summary_tsv, sep='\t')
    tree_df['assembly_base'] = tree_df['assembly_id'].apply(strip_version)

    final_tree_bases = set(
        tree_df.loc[tree_df['in_final_tree'].astype(str).str.strip().str.lower() == 'yes', 'assembly_base']
    )

    outgroups_df['GCF_base'] = outgroups_df['GCF_Accession'].apply(strip_version)
    kept_outgroups = outgroups_df[outgroups_df['GCF_base'].isin(final_tree_bases)]
    valid_gcf_bases = set(kept_outgroups['GCF_base'])

    # --- 1. OVERWRITE tree_outgroups.csv ---
    # We drop the temporary GCF_base column before saving so the file format remains pristine
    kept_outgroups.drop(columns=['GCF_base']).to_csv(outgroups_csv, index=False)

    genome_hgt = hgt[hgt['qseqid'].str.startswith(genome)]
    filtered_hgt = genome_hgt[genome_hgt['GCF_base'].isin(valid_gcf_bases)]

    out_path = os.path.join(SPLIT_DIR, genome, "hgt_candidates_final_tree_filtered.csv")
    filtered_hgt.drop(columns=['GCF_base']).to_csv(out_path, index=False)

    all_kept_qseqids.update(filtered_hgt['qseqid'].tolist())

    summary_rows.append({
        "genome": genome,
        "candidate_outgroups": n_candidate_outgroups,
        "outgroups_in_final_tree": len(kept_outgroups),
        "total_hgt_hits_for_genome": len(genome_hgt),
        "hgt_hits_kept": len(filtered_hgt),
    })

summary_df = pd.DataFrame(summary_rows)
summary_df.to_csv("hgt_filter_diagnostic_summary.csv", index=False)

print("\n" + "="*60)
print(summary_df.to_string(index=False))
print("-"*60)
print(f"TOTAL candidate outgroups (pre-tree):   {summary_df['candidate_outgroups'].sum():,}")
print(f"TOTAL outgroups retained in final tree: {summary_df['outgroups_in_final_tree'].sum():,}")
print(f"TOTAL HGT hits considered:              {summary_df['total_hgt_hits_for_genome'].sum():,}")
print(f"TOTAL HGT hits kept (final-tree basis):  {summary_df['hgt_hits_kept'].sum():,}")
print(f"Unique qseqids kept globally:            {len(all_kept_qseqids):,}")
print("="*60)

# --- 2. EXTRACT VALID FASTA SEQUENCES ---
print(f"\nExtracting {len(all_kept_qseqids):,} valid sequences from {FRANKIA_FAA}...")

handles = {}
for genome in valid_genomes:
    out_path = os.path.join(SPLIT_DIR, genome, "hgt_proteins.faa")
    handles[genome] = open(out_path, 'w')

write_to = None
saved_count = 0

with open(FRANKIA_FAA, 'r') as f:
    for line in f:
        if line.startswith(">"):
            seq_id = line[1:].split()[0]
            if seq_id in all_kept_qseqids:
                # Determine genome prefix (handles both | and __)
                genome_prefix = seq_id.replace('|', '__').split('__')[0]
                if genome_prefix in handles:
                    write_to = handles[genome_prefix]
                    write_to.write(line)
                    saved_count += 1
                else:
                    write_to = None
            else:
                write_to = None
        elif write_to:
            write_to.write(line)

for h in handles.values():
    h.close()

print(f"✅ Success! Extracted {saved_count:,} proteins into genome-specific hgt_proteins.faa files.")
