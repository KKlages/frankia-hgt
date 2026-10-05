#!/usr/bin/env python3
"""
build_transfer_probability_report.py
-------------------------------------
Adapted from count_transfers_03_threshold.py.

For each genome folder under --base-dir (expected layout:
<genome>/AleRax_Output/reconciliations/{summary,summaries}/), this script:

  1. Extracts the CONTINUOUS 'transfers_to' probability for the exact-genome
     row of every family's *_meanSpeciesEventCounts.txt file
     -> written per-family as "Total_Transfer_Probability", matching the
        column name in master_bgc_hgt_report.csv.
  2. Looks up the best-supported donor + its probability from the matching
     *_meanTransfers.txt file (recipient == genome)
     -> "Donor" / "Donor_Transfer_Probability", again matching your master
        report's schema, so the two CSVs can be concatenated directly.
  3. Runs an internal consistency check: sum of all donor-specific
     probabilities for that family/genome vs. the aggregated
     Total_Transfer_Probability (they should be close; large mismatches
     flag something odd in that family's reconciliation).
  4. Produces a per-genome summary: mean/median transfer probability,
     % of families above the AleRax-recommended 0.3 cutoff, AND a
     cross-check against reconciliations/origins/<genome>.txt (which sums
     HGT mass into that genome across ALL families independently).
  5. Ancestral-node ("Node_GC*") signal is reported SEPARATELY and flagged
     as a heuristic substring match, not a true ancestor-path lookup -- it
     answers a different question (deep-lineage transfer) than your
     Alien-Index hypothesis (terminal-branch transfer into this exact
     genome), so it is not folded into Total_Transfer_Probability.

Usage:
    python build_transfer_probability_report.py --base-dir cleaned_hgt_data \
        --threshold 0.3 \
        --out-families hgt_negative_control_per_family.csv \
        --out-genomes  hgt_negative_control_per_genome_summary.csv
"""

import os
import glob
import csv
import argparse
import statistics
import pandas as pd


def get_summaries_dir(genome_dir: str):
    """AleRax docs call it 'summary', but real output is often 'summaries' -- check both."""
    for name in ("summaries", "summary"):
        candidate = os.path.join(genome_dir, "AleRax_Output", "reconciliations", name)
        if os.path.isdir(candidate):
            return candidate
    return None


def read_event_counts_rows(path):
    """Yield (identifier, transfers_to_float) for every row, or nothing if columns missing."""
    with open(path, newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader, None)
        if not header:
            return
        header = [h.strip() for h in header]
        try:
            label_idx = header.index("species_label")
            trans_idx = header.index("transfers_to")
        except ValueError:
            return
        for row in reader:
            row = [r.strip() for r in row]
            if len(row) <= max(label_idx, trans_idx):
                continue
            try:
                val = float(row[trans_idx])
            except ValueError:
                continue
            yield row[label_idx], val


def get_genome_total_transfer_prob(path, genome):
    """Exact-genome (terminal branch) transfers_to value. This is what maps
    onto the Alien-Index hypothesis: was THIS genome the direct recipient?"""
    for identifier, val in read_event_counts_rows(path):
        if identifier == genome:
            return val
    return None


def count_ancestor_hits(path, genome, threshold):
    """Heuristic only: AleRax internal-node labels are built from just two
    representative leaf names (e.g. Node_GCF_A_GCF_B_0), so a substring match
    is NOT a reliable ancestor-path lookup -- most true ancestors won't
    contain the genome's name at all, and a hit doesn't guarantee the
    transferred lineage survived down to this genome. Reported separately,
    never merged into Total_Transfer_Probability."""
    hits = 0
    for identifier, val in read_event_counts_rows(path):
        if identifier.startswith("Node_GC") and genome in identifier and val > threshold:
            hits += 1
    return hits


def parse_mean_transfers(path, genome):
    """donor recipient value, whitespace-separated, no header.
    Returns (best_donor, best_value, {donor: value, ...}) for rows where
    this genome is the recipient."""
    donors = {}
    if not os.path.isfile(path):
        return None, None, donors
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) != 3:
                continue
            donor, recipient, val = parts
            if recipient == genome:
                try:
                    donors[donor] = float(val)
                except ValueError:
                    continue
    if not donors:
        return None, None, donors
    best_donor = max(donors, key=donors.get)
    return best_donor, donors[best_donor], donors


def parse_origins(path):
    """reconciliations/origins/<genome>.txt:
       'vertical: X.XX'
       'DONOR, value'  (one or more HGT lines)
    Returns (vertical_total, hgt_total) or None if file absent."""
    if not os.path.isfile(path):
        return None
    vertical = 0.0
    hgt_total = 0.0
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.lower().startswith("vertical"):
                try:
                    vertical += float(line.split(":", 1)[1].strip())
                except (IndexError, ValueError):
                    pass
            else:
                parts = [p.strip() for p in line.split(",")]
                if len(parts) == 2:
                    try:
                        hgt_total += float(parts[1])
                    except ValueError:
                        pass
    return vertical, hgt_total


def main():
    ap = argparse.ArgumentParser(
        description="Build a per-family AleRax transfer-probability report "
                     "matching the master_bgc_hgt_report.csv schema."
    )
    ap.add_argument("--base-dir", default=".", help="Directory containing one subfolder per genome")
    ap.add_argument("--threshold", type=float, default=0.3,
                     help="AleRax-recommended significance cutoff (default 0.3)")
    ap.add_argument("--out-families", default="hgt_negative_control_per_family.csv")
    ap.add_argument("--out-genomes", default="hgt_negative_control_per_genome_summary.csv")
    args = ap.parse_args()

    genome_dirs = sorted(d for d in glob.glob(os.path.join(args.base_dir, "*")) if os.path.isdir(d))
    genomes = [os.path.basename(d) for d in genome_dirs]

    if not genomes:
        print(f"No genome folders found in {os.path.abspath(args.base_dir)}")
        return

    family_rows = []
    genome_summary_rows = []

    for genome, genome_dir in zip(genomes, genome_dirs):
        summaries_dir = get_summaries_dir(genome_dir)
        if summaries_dir is None:
            continue

        event_files = sorted(glob.glob(os.path.join(summaries_dir, "*_meanSpeciesEventCounts.txt")))
        if not event_files:
            continue

        per_genome_values = []

        for ef in event_files:
            family = os.path.basename(ef).replace("_meanSpeciesEventCounts.txt", "")
            total_prob = get_genome_total_transfer_prob(ef, genome)
            if total_prob is None:
                # This family's tree does not include a branch matching this
                # genome's exact label -- not applicable, skip rather than
                # silently recording a 0.
                continue

            per_genome_values.append(total_prob)

            transfers_path = os.path.join(summaries_dir, f"{family}_meanTransfers.txt")
            donor, donor_prob, all_donors = parse_mean_transfers(transfers_path, genome)
            sum_donor_probs = sum(all_donors.values()) if all_donors else 0.0

            ancestor_hits = count_ancestor_hits(ef, genome, args.threshold)

            family_rows.append({
                "Genome": genome,
                "Protein": family,  # gene-family / gene-tree ID, matches master report's "Protein"
                "Total_Transfer_Probability": total_prob,
                "Donor": donor or "",
                "Donor_Transfer_Probability": donor_prob if donor_prob is not None else "",
                "N_Candidate_Donors": len(all_donors),
                "Sum_Donor_Probabilities": sum_donor_probs,
                "Consistency_Diff": round(total_prob - sum_donor_probs, 4),
                "Node_Transfer_Hits_gt_threshold": ancestor_hits,
                "Exceeds_Threshold": total_prob > args.threshold,
            })

        if per_genome_values:
            n = len(per_genome_values)
            n_exceed = sum(v > args.threshold for v in per_genome_values)

            origins_path = os.path.join(genome_dir, "AleRax_Output", "reconciliations",
                                         "origins", f"{genome}.txt")
            origins = parse_origins(origins_path)
            if origins:
                vertical, hgt_total = origins
                denom = vertical + hgt_total
                origins_hgt_fraction = hgt_total / denom if denom > 0 else None
            else:
                hgt_total = None
                origins_hgt_fraction = None

            sum_total = sum(per_genome_values)

            genome_summary_rows.append({
                "Genome": genome,
                "N_Families": n,
                "Mean_Total_Transfer_Probability": statistics.mean(per_genome_values),
                "Median_Total_Transfer_Probability": statistics.median(per_genome_values),
                "Pct_Families_gt_0": sum(v > 0 for v in per_genome_values) / n * 100,
                "Pct_Families_gt_threshold": n_exceed / n * 100,
                "N_Families_gt_threshold": n_exceed,
                "Sum_Total_Transfer_Probability": sum_total,
                "Origins_HGT_Sum_CrossCheck": hgt_total,
                "Origins_HGT_Fraction_CrossCheck": origins_hgt_fraction,
                "CrossCheck_Diff": (round(sum_total - hgt_total, 4)
                                     if hgt_total is not None else None),
            })

    fam_df = pd.DataFrame(family_rows)
    fam_df.to_csv(args.out_families, index=False)

    genome_df = pd.DataFrame(genome_summary_rows)
    genome_df.to_csv(args.out_genomes, index=False)

    print(f"Per-family report:  {os.path.abspath(args.out_families)}  ({len(fam_df)} rows)")
    print(f"Per-genome summary: {os.path.abspath(args.out_genomes)}  ({len(genome_df)} rows)")

    if not fam_df.empty:
        print("\nOverall across all families/genomes:")
        print(f"  Mean Total_Transfer_Probability: {fam_df['Total_Transfer_Probability'].mean():.4f}")
        print(f"  Median Total_Transfer_Probability: {fam_df['Total_Transfer_Probability'].median():.4f}")
        print(f"  Families with prob > 0:        {(fam_df['Total_Transfer_Probability'] > 0).mean()*100:.2f}%")
        print(f"  Families exceeding {args.threshold} cutoff: {(fam_df['Total_Transfer_Probability'] > args.threshold).mean()*100:.2f}%")

        bad_consistency = fam_df[fam_df["Consistency_Diff"].abs() > 0.05]
        if not bad_consistency.empty:
            print(f"\n  NOTE: {len(bad_consistency)} family/genome rows show a >0.05 mismatch between "
                  f"Total_Transfer_Probability and the sum of donor-specific probabilities. "
                  f"Worth a manual check (see Consistency_Diff column).")


if __name__ == "__main__":
    main()
