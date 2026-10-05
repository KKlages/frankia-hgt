#!/usr/bin/env python3
"""
extract_alerax_donor_transfers.py
---------------------------------
Loops through all HGT candidates in hgt_candidates_filtered.csv,
reads each protein's AleRax meanSpeciesEventCounts and meanTransfers summaries,
and writes a clean consolidated table of:
    Genome | Protein | Total_Transfer_Probability | Donor | Donor_Transfer_Probability
"""

import os
import sys
import csv
import pandas as pd
from concurrent.futures import ThreadPoolExecutor

# --- PATH CONFIGURATION ---
RESULTS_DIR  = "/data/kilian/stockholm_internship/paper_run/results"
BASE_DIR     = "/data/kilian/stockholm_internship/paper_run/phylogeny_part"

HGT_FILTERED_CSV = os.path.join(RESULTS_DIR, "all_filtered_hgt_candidates.csv")
CLEANED_DIR      = os.path.join(BASE_DIR, "cleaned_hgt_data")

OUTPUT_CSV = "alerax_donor_transfer_summary.csv"
N_THREADS  = 8


def extract_alerax_metrics(row_data):
    """
    For a single (genome_id, protein_id) pair, reads both:
      1) Total transfer probability (from _meanSpeciesEventCounts.txt)
      2) Most likely donor & donor probability (from _meanTransfers.txt)

    Returns (genome_id, protein_id, total_prob, donor, donor_prob)
    """
    genome_id, protein_id = row_data

    summary_dir = os.path.join(
        CLEANED_DIR, genome_id,
        "AleRax_Output", "reconciliations", "summaries"
    )

    counts_file = os.path.join(summary_dir, f"{protein_id}_meanSpeciesEventCounts.txt")
    transfers_file = os.path.join(summary_dir, f"{protein_id}_meanTransfers.txt")

    # --- 1. Extract Total Transfer Probability ---
    total_prob = float("nan")
    if os.path.exists(counts_file):
        try:
            with open(counts_file, "r") as f:
                reader = csv.reader(f)
                header = next(reader, None)
                if header is not None:
                    header = [h.strip() for h in header]
                    if "species_label" in header and "transfers_to" in header:
                        label_idx = header.index("species_label")
                        trans_idx = header.index("transfers_to")
                        for row in reader:
                            row = [r.strip() for r in row]
                            if len(row) > max(label_idx, trans_idx):
                                if row[label_idx] == genome_id:
                                    total_prob = float(row[trans_idx])
                                    break
        except Exception as e:
            print(f"  [WARNING] Could not parse counts file {counts_file}: {e}")

    # --- 2. Extract Most Likely Donor & Specific Donor Probability ---
    donor = None
    donor_prob = float("nan")
    if os.path.exists(transfers_file):
        try:
            with open(transfers_file, "r") as f:
                for line in f:
                    parts = line.strip().split()
                    if len(parts) >= 3:
                        curr_donor = parts[0]
                        curr_recipient = parts[1]
                        try:
                            curr_prob = float(parts[2])
                        except ValueError:
                            continue  # Skip lines with malformed probabilities

                        # Grab the first (highest probability) entry matching the recipient
                        if curr_recipient == genome_id:
                            donor = curr_donor
                            donor_prob = curr_prob
                            break
        except Exception as e:
            print(f"  [WARNING] Could not parse transfers file {transfers_file}: {e}")

    return (genome_id, protein_id, total_prob, donor, donor_prob)


def main():
    print(f"Loading HGT candidates from:\n  {HGT_FILTERED_CSV}\n")
    try:
        df = pd.read_csv(HGT_FILTERED_CSV)
    except FileNotFoundError:
        print(f"❌  Error: '{HGT_FILTERED_CSV}' not found.")
        sys.exit(1)

    df["Genome"]  = df["qseqid"].astype(str).str.split("|").str[0]
    df["Protein"] = df["qseqid"].astype(str).str.split("|").str[-1]

    candidate_pairs = list(zip(df["Genome"], df["Protein"]))
    total = len(candidate_pairs)
    print(f"Processing {total:,} candidates across "
          f"{df['Genome'].nunique()} genomes using {N_THREADS} threads...\n")

    with ThreadPoolExecutor(max_workers=N_THREADS) as executor:
        results = list(executor.map(extract_alerax_metrics, candidate_pairs))

    # Build consolidated output table
    columns = [
        "Genome",
        "Protein",
        "Total_Transfer_Probability",
        "Donor",
        "Donor_Transfer_Probability"
    ]
    out_df = pd.DataFrame(results, columns=columns)

    # Preserve original row order
    out_df = out_df.reset_index(drop=True)

    # Save
    out_df.to_csv(OUTPUT_CSV, index=False)

    # Generate summary stats
    n_counts_found = out_df["Total_Transfer_Probability"].notna().sum()
    n_donors_found = out_df["Donor_Transfer_Probability"].notna().sum()

    print(f"✅  Saved combined table to: {OUTPUT_CSV}")
    print(f"\n{'='*55}")
    print(f"  Total candidates              : {total:,}")
    print(f"  With Total Prob result        : {n_counts_found:,} ({n_counts_found/total*100:.1f}%)")
    print(f"  With Donor & Donor Prob result: {n_donors_found:,} ({n_donors_found/total*100:.1f}%)")
    print(f"{'='*55}\n")
    print("Preview (first 10 rows):")
    print(out_df.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
