#!/usr/bin/env python3
# split_blast_results.py

import os

BLAST_FILE = "frankia_vs_combined_fast_v2.tsv"
OUT_DIR    = "split_blast"

# Create the output directory
os.makedirs(OUT_DIR, exist_ok=True)

print(f"Splitting {BLAST_FILE} into genome-specific files...")

file_handles = {}

try:
    with open(BLAST_FILE, 'r') as infile:
        for i, line in enumerate(infile):
            # Print progress every 2 million lines
            if i > 0 and i % 2000000 == 0:
                print(f"  ...processed {i:,} HSPs")
            
            # The first column is qseqid (e.g., GCF_023243055.1|FBCMMI_04319)
            # We split by tab to get the first column, then by pipe to get the genome ID
            qseqid = line.split('\t', 1)[0]
            genome_id = qseqid.split('|')[0]
            
            # Open a new file handle if we haven't seen this genome yet
            if genome_id not in file_handles:
                out_path = os.path.join(OUT_DIR, f"{genome_id}_blast_complete.tsv")
                file_handles[genome_id] = open(out_path, 'w')
            
            # Write the line to the corresponding genome's file
            file_handles[genome_id].write(line)

finally:
    # Safely close all 116 open file handles when done
    for fh in file_handles.values():
        fh.close()

print(f"\n✅ Done! Created {len(file_handles)} separate BLAST files in the '{OUT_DIR}' directory.")
