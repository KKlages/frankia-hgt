#!/usr/bin/env python3
"""
10_06_sample_bgc_non_hgt.py
-----------------------------------------
Draws a random sample of BGC genes that are NOT high-confidence HGT
candidates (i.e. set "B" from the 2x2 contingency table used in
10_05_test_bgc_hgt_enrichment.py):

    B = (genes inside a BGC) MINUS (genes with Total_Transfer_Probability >= PROB_THRESHOLD)

Uses the exact same parsing logic as the enrichment script, so the
sampled set is consistent with the table reported there.

Output: a CSV with columns [genome_id, locus_tag], one row per sampled gene.
"""

import os
import random
import argparse
import pandas as pd
from Bio import SeqIO

# --- PATH CONFIGURATION (same as 10_05) ---
BGC_TSV        = "/data/kilian/stockholm_internship/paper_run/bigscape_summary/all_bgcs_mapped.tsv"
ALERAX_SUMMARY = "alerax_donor_transfer_summary_annotated.csv"

PROB_THRESHOLD = 0.3
SAMPLE_SIZE    = 1000
SEED           = 42  # set to None for non-reproducible sampling
OUT_CSV        = "bgc_non_hgt_sample.csv"


def get_bgc_gene_tuples(bgc_tsv):
    """Parses AntiSMASH .gbk files to get the set of (genome_id, locus_tag) inside BGCs."""
    print("Scanning AntiSMASH .gbk files to collect genes inside BGCs...")
    bgc_df = pd.read_csv(bgc_tsv, sep="\t")

    unique_bgc_genes = set()
    gbk_cache = {}

    for _, row in bgc_df.iterrows():
        gbk_path = row['gbk_path']
        genome_id = row['genome_id']

        if not os.path.exists(gbk_path):
            continue

        if gbk_path not in gbk_cache:
            try:
                gbk_cache[gbk_path] = list(SeqIO.parse(gbk_path, 'genbank'))
            except Exception:
                gbk_cache[gbk_path] = []

        for record in gbk_cache[gbk_path]:
            for feat in record.features:
                if feat.type == 'CDS' and 'locus_tag' in feat.qualifiers:
                    lt = feat.qualifiers['locus_tag'][0]
                    unique_bgc_genes.add((genome_id, lt))

    print(f"  -> Found {len(unique_bgc_genes):,} unique genes inside BGCs.")
    return unique_bgc_genes


def get_high_conf_hgt_set(alerax_summary, threshold):
    """Returns the set of (Genome, Protein) tuples with Total_Transfer_Probability >= threshold."""
    print(f"Loading HGT calls from {alerax_summary}...")
    alerax_df = pd.read_csv(alerax_summary)

    alerax_df['Genome'] = alerax_df['Genome'].astype(str).str.strip()
    alerax_df['Protein'] = alerax_df['Protein'].astype(str).str.strip()
    alerax_df['Total_Transfer_Probability'] = pd.to_numeric(
        alerax_df['Total_Transfer_Probability'], errors='coerce'
    ).fillna(0.0)

    high_conf = alerax_df[alerax_df['Total_Transfer_Probability'] >= threshold]
    hgt_set = set(zip(high_conf['Genome'], high_conf['Protein']))
    print(f"  -> Found {len(hgt_set):,} high-confidence HGT genes (>= {threshold}).")
    return hgt_set


def main():
    parser = argparse.ArgumentParser(description="Sample random BGC genes that are not high-confidence HGT.")
    parser.add_argument("--bgc-tsv", default=BGC_TSV)
    parser.add_argument("--alerax-summary", default=ALERAX_SUMMARY)
    parser.add_argument("--threshold", type=float, default=PROB_THRESHOLD)
    parser.add_argument("--n", type=int, default=SAMPLE_SIZE, help="Sample size (default 1000)")
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--out", default=OUT_CSV)
    args = parser.parse_args()

    for path, name in [(args.alerax_summary, "AleRax summary CSV"), (args.bgc_tsv, "BGC TSV")]:
        if not os.path.exists(path):
            print(f"❌ Error: {name} not found at {path}")
            return

    bgc_genes = get_bgc_gene_tuples(args.bgc_tsv)
    hgt_genes = get_high_conf_hgt_set(args.alerax_summary, args.threshold)

    # Set B: inside BGC, NOT high-confidence HGT
    non_hgt_bgc_genes = bgc_genes - hgt_genes
    print(f"\nBGC genes that are NOT high-confidence HGT (set B): {len(non_hgt_bgc_genes):,}")

    if len(non_hgt_bgc_genes) < args.n:
        print(f"⚠️  Only {len(non_hgt_bgc_genes):,} genes available, which is fewer than "
              f"the requested sample size of {args.n:,}. Sampling all of them instead.")
        sample_size = len(non_hgt_bgc_genes)
    else:
        sample_size = args.n

    rng = random.Random(args.seed)
    sample = rng.sample(sorted(non_hgt_bgc_genes), sample_size)

    out_df = pd.DataFrame(sample, columns=["genome_id", "locus_tag"])
    out_df.to_csv(args.out, index=False)

    print(f"\n✅ Wrote {len(out_df):,} sampled genes to {args.out}")


if __name__ == "__main__":
    main()
