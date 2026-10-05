#!/usr/bin/env python3
"""
10_05_test_bgc_hgt_enrichment.py

Tests whether foreign HGT genes are enriched inside biosynthetic gene clusters
(BGCs) and counts the BGCs that contain acquired genes (Section 2.7, Table 3).

  HGT genes   the final foreign HGT set (foreign_hgt column written by
              classify_hgt_sets.py; 6,190 genes)
  BGC genes   every CDS inside an antiSMASH region, read from the region GenBank
              files listed in all_bgcs_mapped.tsv (same source as 10_04 and 10_07)
  all genes   every protein in the Bakta proteomes of the 109 genomes

2 x 2 table: inside/outside BGC x HGT/other. One-sided Fisher's exact test for
enrichment; odds ratio with a Woolf 95% confidence interval.

Outputs
  bgc_hgt_contingency.tsv   the 2 x 2 table and test results
  bgc_hgt_per_cluster.tsv   per BGC: genes, foreign HGT genes and their share

Usage
  python 10_05_test_bgc_hgt_enrichment.py
"""

import argparse
import math
import re
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from scipy.stats import fisher_exact

BASE = Path("/data/kilian/stockholm_internship/paper_run")


def base(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


def is_true(s):
    return s.astype(str).str.strip().str.lower().isin(["true", "1", "1.0"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default=str(BASE / "phylogeny_part/category_tables/hgt_classified.csv"))
    ap.add_argument("--bgc-tsv", default=str(BASE / "bigscape_summary/all_bgcs_mapped.tsv"))
    ap.add_argument("--faa-dir", default=str(BASE / "database/frankia_faas"))
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    # foreign HGT genes
    d = pd.read_csv(a.table, low_memory=False)
    hgt_rows = d[is_true(d["foreign_hgt"])] if "foreign_hgt" in d.columns else d
    hgt = set(zip(hgt_rows["Genome"].map(base), hgt_rows["Protein"].astype(str).str.strip()))
    print(f"Foreign HGT genes: {len(hgt):,}  (from {a.table})")

    # all coding sequences
    faas = sorted(Path(a.faa_dir).glob("*.faa"))
    n_all = sum(sum(1 for line in open(f) if line.startswith(">")) for f in faas)
    print(f"Coding sequences:  {n_all:,} in {len(faas)} genomes")

    # genes inside BGCs, and the genes of each BGC
    bgc_meta = pd.read_csv(a.bgc_tsv, sep="\t")
    bgc_genes, per_bgc, missing = set(), [], 0
    for _, row in bgc_meta.iterrows():
        gbk = Path(str(row["gbk_path"]))
        if not gbk.exists():
            missing += 1
            continue
        genome = base(row["genome_id"])
        genes = {(genome, f.qualifiers["locus_tag"][0])
                 for rec in SeqIO.parse(str(gbk), "genbank")
                 for f in rec.features if f.type == "CDS" and "locus_tag" in f.qualifiers}
        bgc_genes |= genes
        n_hgt = len(genes & hgt)
        per_bgc.append({"Genome": row["genome_id"], "BGC_ID": row["bgc_id"], "Region": gbk.stem,
                        "Product": row.get("product", ""), "Category": row.get("category", ""),
                        "Genes": len(genes), "Foreign_HGT_genes": n_hgt,
                        "Foreign_HGT_pct": round(100 * n_hgt / len(genes), 1) if genes else 0.0})
    if missing:
        print(f"WARNING: {missing} GenBank files listed in {a.bgc_tsv} were not found")
    print(f"BGCs:              {len(per_bgc):,} with {len(bgc_genes):,} genes")

    # 2 x 2 table
    A = len(hgt & bgc_genes)          # inside BGC, HGT
    B = len(bgc_genes) - A            # inside BGC, other
    C = len(hgt) - A                  # outside BGC, HGT
    D = n_all - len(bgc_genes) - C    # outside BGC, other
    odds, p = fisher_exact([[A, B], [C, D]], alternative="greater")
    se = math.sqrt(1 / A + 1 / B + 1 / C + 1 / D)
    lo, hi = math.exp(math.log(odds) - 1.96 * se), math.exp(math.log(odds) + 1.96 * se)

    print("\n2 x 2 table          Foreign HGT        Other        Total")
    print(f"  inside BGCs      {A:>11,} {B:>12,} {A + B:>12,}")
    print(f"  outside BGCs     {C:>11,} {D:>12,} {C + D:>12,}")
    print(f"  total            {A + C:>11,} {B + D:>12,} {n_all:>12,}")
    print(f"\nForeign HGT genes inside BGCs: {100 * A / (A + C):.1f}%   all genes inside BGCs: {100 * (A + B) / n_all:.1f}%")
    print(f"One-sided Fisher's exact test: OR = {odds:.2f} (95% CI {lo:.2f}-{hi:.2f}), p = {p:.2e}")

    pb = pd.DataFrame(per_bgc)
    with_hgt = pb[pb["Foreign_HGT_genes"] > 0]
    print(f"\nBGCs with >= 1 foreign HGT gene: {len(with_hgt):,} of {len(pb):,} ({100 * len(with_hgt) / len(pb):.1f}%)")
    print(f"  of these, >= 50% foreign HGT genes: {int((with_hgt['Foreign_HGT_pct'] >= 50).sum())}")
    print(f"  of these, >= 80% foreign HGT genes: {int((with_hgt['Foreign_HGT_pct'] >= 80).sum())}")
    if "Category" in with_hgt and with_hgt["Category"].notna().any():
        print("\nBGCs with foreign HGT genes by category:")
        print(with_hgt["Category"].value_counts().to_string())

    pd.DataFrame([{"inside_BGC_HGT": A, "inside_BGC_other": B, "outside_BGC_HGT": C, "outside_BGC_other": D,
                   "odds_ratio": round(odds, 4), "ci_low": round(lo, 4), "ci_high": round(hi, 4),
                   "p_one_sided": p, "BGCs": len(pb), "BGCs_with_HGT": len(with_hgt)}]
                 ).to_csv(out / "bgc_hgt_contingency.tsv", sep="\t", index=False)
    pb.sort_values(["Foreign_HGT_pct", "Foreign_HGT_genes"], ascending=False).to_csv(
        out / "bgc_hgt_per_cluster.tsv", sep="\t", index=False)
    print(f"\nWritten: {out / 'bgc_hgt_contingency.tsv'} and {out / 'bgc_hgt_per_cluster.tsv'}")


if __name__ == "__main__":
    main()
