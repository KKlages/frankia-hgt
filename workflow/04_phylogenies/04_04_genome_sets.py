#!/usr/bin/env python3
"""
prep_species_trees.py
----------------------
Creates species_trees/<genome>/ directories and a fasta_files.txt
for each genome with HGT candidates, containing:
  - All Frankia genome FAA paths
  - Fixed outgroup (Bifidobacterium)
  - Donor genome paths (deduplicated, from tree_outgroups.csv)
"""

import os
import glob
import pandas as pd

# --- CONFIGURATION ---
SPLIT_DIR      = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/results/paper_run/split_blast"
FRANKIA_DIR    = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/database/frankia_faas"
DONOR_DIR      = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/donor_genomes"
OUT_BASE       = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/species_trees"
FIXED_OUTGROUP = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/outgroup_genome/GCF_000585375.1.faa"
FRANKIA_EXT    = ".faa"
GENOME_LIST    = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/complete_genomes.txt"

# --- COLLECT FRANKIA GENOME PATHS ---
frankia_files = sorted(glob.glob(os.path.join(FRANKIA_DIR, f"*{FRANKIA_EXT}")))
print(f"Found {len(frankia_files)} Frankia genome files")

if not os.path.exists(FIXED_OUTGROUP):
    print(f"WARNING: Fixed outgroup not found: {FIXED_OUTGROUP}")

os.makedirs(OUT_BASE, exist_ok=True)

# --- PROCESS EACH GENOME ---
processed = 0
skipped   = 0
valid_genomes = []

outgroup_files = sorted(glob.glob(os.path.join(SPLIT_DIR, "*", "tree_outgroups.csv")))
print(f"Found {len(outgroup_files)} genomes with tree_outgroups.csv\n")

for fpath in outgroup_files:
    genome = os.path.basename(os.path.dirname(fpath))

    # Read donor accessions
    df = pd.read_csv(fpath)
    if df.empty:
        skipped += 1
        continue

    donor_accs = df[df['GCF_Accession'].str.contains('GC[FA]_', na=False)]['GCF_Accession'].tolist()
    if not donor_accs:
        skipped += 1
        continue

    # Resolve donor FAA paths — deduplicate by accession
    seen_accs   = set()
    donor_paths = []
    missing     = []
    for acc in donor_accs:
        if acc in seen_accs:
            continue
        seen_accs.add(acc)
        faa = os.path.join(DONOR_DIR, f"{acc}.faa")
        if os.path.exists(faa):
            donor_paths.append(faa)
        else:
            missing.append(acc)

    # Create output directory
    genome_out = os.path.join(OUT_BASE, genome)
    os.makedirs(genome_out, exist_ok=True)

    # Build full deduplicated file list (Frankia + outgroup + donors)
    seen_names = set()
    all_files  = []
    for fp in frankia_files + ([FIXED_OUTGROUP] if os.path.exists(FIXED_OUTGROUP) else []) + donor_paths:
        name = os.path.basename(fp)
        if name not in seen_names:
            all_files.append(fp)
            seen_names.add(name)

    # Write fasta_files.txt
    file_list = os.path.join(genome_out, "fasta_files.txt")
    with open(file_list, "w") as f:
        for fp in all_files:
            f.write(fp + "\n")

    n_frankia  = len(frankia_files)
    n_outgroup = 1 if os.path.exists(FIXED_OUTGROUP) else 0
    n_donors   = len(donor_paths)
    total      = len(all_files)

    print(f"  ✅  {genome:<30} {n_frankia} Frankia + {n_outgroup} outgroup + {n_donors} donors = {total} total")
    if missing:
        print(f"       ⚠️  {len(missing)} donors missing: {missing[:3]}{'...' if len(missing) > 3 else ''}")

    processed += 1
    valid_genomes.append(genome)

# Write the Slurm array input list
with open(GENOME_LIST, "w") as f:
    for g in valid_genomes:
        f.write(g + "\n")

print(f"\n{'='*60}")
print(f"  Prepared: {processed} genomes")
print(f"  Skipped:  {skipped} (empty outgroups)")
print(f"  Output:   {OUT_BASE}")
print(f"{'='*60}")
print(f"\n✅ Ready. Submit with:")
print(f"   sbatch --array=1-{len(valid_genomes)} 09_02_run_gtotree_array.sh")
