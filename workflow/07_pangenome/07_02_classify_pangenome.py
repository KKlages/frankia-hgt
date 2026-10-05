#!/usr/bin/env python3
"""
Classify each Orthogroup as Core / Soft-core / Shell / Cloud based on the
fraction of genomes it's present in, then add that classification as a
column onto a table that already has an 'Orthogroup' column (e.g. the
output of add_orthogroups.py).

Thresholds (fraction of genomes an orthogroup is present in, count > 0):
    Core:      >= 0.99
    Soft-core: >= 0.95 and < 0.99
    Shell:     >= 0.15 and < 0.95
    Cloud:     <  0.15   (includes singletons / unassigned genes)

Usage:
    python classify_pangenome.py \
        --genecount Orthogroups.GeneCount.tsv \
        --summary alerax_donor_transfer_summary_with_orthogroups.csv \
        --out alerax_donor_transfer_summary_with_pangenome.csv \
        [--unassigned-default-fraction 0]   # override if you want to compute
                                             # a real fraction for singletons
                                             # instead of assuming 1 genome
"""

import argparse
import csv
import sys


def classify(fraction):
    if fraction >= 0.99:
        return "Core"
    elif fraction >= 0.95:
        return "Soft-core"
    elif fraction >= 0.15:
        return "Shell"
    else:
        return "Cloud"


def load_genecount(path):
    """Return {orthogroup: (n_genomes_present, total_genomes, fraction)}."""
    with open(path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        # last column is usually 'Total' (sum of gene counts, not genome count)
        genome_cols = header[1:]
        if genome_cols and genome_cols[-1].strip().lower() == "total":
            genome_cols = genome_cols[:-1]
        n_genomes = len(genome_cols)

        result = {}
        for row in reader:
            if not row:
                continue
            og = row[0]
            counts = row[1:1 + n_genomes]
            present = sum(1 for c in counts if c.strip() not in ("", "0"))
            fraction = present / n_genomes if n_genomes else 0.0
            result[og] = (present, n_genomes, fraction)
    return result, n_genomes, genome_cols


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genecount", required=True)
    ap.add_argument("--summary", required=True,
                     help="CSV that already has an 'Orthogroup' column")
    ap.add_argument("--out", required=True)
    ap.add_argument("--og-col", default="Orthogroup")
    args = ap.parse_args()

    print(f"Reading {args.genecount} ...")
    og_stats, n_genomes, genome_cols = load_genecount(args.genecount)
    print(f"  {len(og_stats)} orthogroups across {n_genomes} genome columns: "
          f"{genome_cols}")

    with open(args.summary) as fh:
        reader = csv.DictReader(fh)
        fieldnames = reader.fieldnames
        rows = list(reader)

    if args.og_col not in fieldnames:
        sys.exit(f"Column '{args.og_col}' not found in {args.summary}. "
                  f"Available columns: {fieldnames}")

    print(f"Read {len(rows)} rows from {args.summary}")

    n_found_in_genecount = 0
    n_singleton_assumed = 0
    n_blank_og = 0
    category_counts = {}

    for r in rows:
        og = r.get(args.og_col, "").strip()
        if not og:
            r["Genomes_Present"] = ""
            r["Total_Genomes"] = ""
            r["Presence_Fraction"] = ""
            r["Pangenome_Category"] = ""
            n_blank_og += 1
            continue

        if og in og_stats:
            present, total, fraction = og_stats[og]
            n_found_in_genecount += 1
        else:
            # Not in GeneCount.tsv -> almost certainly a singleton from
            # Orthogroups_UnassignedGenes.tsv (present in exactly 1 genome).
            present, total, fraction = 1, n_genomes, 1 / n_genomes if n_genomes else 0.0
            n_singleton_assumed += 1

        category = classify(fraction)
        category_counts[category] = category_counts.get(category, 0) + 1

        r["Genomes_Present"] = present
        r["Total_Genomes"] = total
        r["Presence_Fraction"] = round(fraction, 4)
        r["Pangenome_Category"] = category

    out_fields = fieldnames + ["Genomes_Present", "Total_Genomes",
                                "Presence_Fraction", "Pangenome_Category"]
    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=out_fields)
        writer.writeheader()
        writer.writerows(rows)

    print(f"\n{n_found_in_genecount} rows matched directly in GeneCount.tsv")
    print(f"{n_singleton_assumed} rows assumed singleton (not in GeneCount.tsv, "
          f"presence fraction = 1/{n_genomes})")
    print(f"{n_blank_og} rows had no Orthogroup at all (left blank)")
    print("Category breakdown:")
    for cat in ("Core", "Soft-core", "Shell", "Cloud"):
        print(f"  {cat}: {category_counts.get(cat, 0)}")
    print(f"\nWritten to {args.out}")


if __name__ == "__main__":
    main()
