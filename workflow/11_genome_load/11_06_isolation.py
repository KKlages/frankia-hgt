#!/usr/bin/env python3
"""
hgt_vs_isolation.py

Tests the sampling-density confound of the Alien Index screen: a gene acquired before two sampled
strains diverged finds an ingroup hit in the relative and is not called, so genomes with close
sampled relatives should show low HGT load and isolated genomes high load, independent of biology.

For every genome the script takes, from the reference species tree,
  - the terminal branch length, and
  - the distance to the nearest other ingroup genome (patristic, substitutions per site),
and relates them to the foreign HGT load (genes per 1,000 genes):
  1. Spearman correlation over all genomes and within each cluster
  2. median isolation per cluster (is a cluster densely or sparsely sampled?)
  3. OLS on log10(load + 1) with cluster, log10 genome size (and isolation): does the difference
     between clusters survive adjustment for isolation? (descriptive: genomes are not independent;
     for a formal test add the isolation measure as a covariate to the PGLS)

Usage
  python3 hgt_vs_isolation.py --tree species_tree_rooted.nwk --load hgt_load_per_genome.tsv \
      [--outgroup GCF_000585375]
Inputs: --load is the table of cluster_hgt_summary.py (columns Genome, Cluster, CDS, Foreign_HGT,
HGT_per_1000_CDS). Tip labels are matched to Genome by accession (version number ignored) or by
exact name. Output: hgt_vs_isolation.tsv
"""

import argparse
import re

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from Bio import Phylo
from scipy.stats import spearmanr


def base(x):
    m = re.search(r"GC[AF]_\d+", str(x))
    return m.group(0) if m else str(x).strip()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--load", required=True)
    ap.add_argument("--outgroup", default="GCF_000585375", help="accession/name of the outgroup tip(s) to drop")
    ap.add_argument("--out", default="hgt_vs_isolation.tsv")
    a = ap.parse_args()

    tree = Phylo.read(a.tree, "newick")
    tips = {base(t.name): t for t in tree.get_terminals()}
    for o in a.outgroup.split(","):
        tips.pop(base(o), None)
    load = pd.read_csv(a.load, sep="\t")
    load["key"] = load["Genome"].map(base)
    missing = [k for k in load["key"] if k not in tips]
    print(f"{len(tips)} ingroup tips in the tree, {len(load)} genomes in the load table"
          + (f"; NOT in the tree: {', '.join(missing[:8])}" if missing else ""))

    keys = [k for k in load["key"] if k in tips]
    rows = []
    for k in keys:
        others = [j for j in tips if j != k]
        d = [tree.distance(tips[k], tips[j]) for j in others]
        rows.append({"key": k, "terminal_branch": tips[k].branch_length or 0.0, "nearest_dist": min(d)})
    iso = pd.DataFrame(rows).merge(load, on="key")
    iso["load"] = iso["HGT_per_1000_CDS"]
    iso.drop(columns=["key"]).to_csv(a.out, sep="\t", index=False)

    print("\nIsolation per cluster (median):")
    print(iso.groupby("Cluster")[["terminal_branch", "nearest_dist", "load"]].median().round(4).to_string())

    print("\nSpearman correlation of HGT load with isolation:")
    for lab, d in [("all genomes", iso)] + [(c, g) for c, g in iso.groupby("Cluster") if len(g) >= 8]:
        for col in ("terminal_branch", "nearest_dist"):
            if d[col].nunique() < 3 or d["load"].nunique() < 3:
                print(f"  {lab:18s} n={len(d):3d}  {col:16s} too little variation")
                continue
            r, p = spearmanr(d[col], d["load"])
            print(f"  {lab:18s} n={len(d):3d}  {col:16s} rho = {r:+.2f}  p = {p:.2g}")

    iso["y"] = np.log10(iso["load"] + 1)
    iso["lsize"] = np.log10(iso["CDS"])
    iso["liso"] = np.log10(iso["nearest_dist"] + 1e-4)
    m0 = smf.ols("y ~ C(Cluster) + lsize", iso).fit()
    m1 = smf.ols("y ~ C(Cluster) + lsize + liso", iso).fit()
    print("\nOLS on log10(load + 1)  (descriptive; genomes are not independent):")
    print("  cluster coefficients without isolation:")
    print(m0.params.filter(like="Cluster").round(3).to_string())
    print(f"  cluster coefficients with log10 nearest distance (coef {m1.params['liso']:+.2f}, p = {m1.pvalues['liso']:.2g}):")
    print(m1.params.filter(like="Cluster").round(3).to_string())
    print("\nIf the cluster coefficients shrink toward 0 once isolation is included, the cluster ranking "
          "partly reflects sampling density rather than biology.")
    print(f"Written: {a.out}")


if __name__ == "__main__":
    main()
