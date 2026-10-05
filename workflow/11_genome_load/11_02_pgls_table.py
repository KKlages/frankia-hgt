#!/usr/bin/env python3
"""
build_pgls_table.py
--------------------
Matches the genomes in checkm2_vs_hgt_count.csv to the tips of a species tree,
prunes the tree to the matched genomes, renames tips to the canonical genome
names, and writes a table in tree-tip order for pgls_hgt_load.R.

Outputs
  pgls_table.csv            analysis table (one row per tree tip)
  pgls_tree.nwk             pruned tree, tips = Genome column of the table
  pgls_dropped_genomes.tsv  genomes without a tree tip (not in the analysis)

Optional --tip-map: two-column TSV (tip_label <TAB> genome), no header, for tips
that cannot be matched automatically.
"""
import argparse
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import Phylo

BASE = Path("/data/kilian/stockholm_internship/paper_run")


def norm(g):
    return str(g).strip().rstrip("_").split(".")[0]


def tip_candidates(label):
    """Spellings of a tip label to try: raw, first/last '|' field."""
    lab = str(label).strip().strip("'\"")
    c = [lab, lab.split("|")[0], lab.split("|")[-1]]
    return list(dict.fromkeys(x.strip().rstrip("_") for x in c if x.strip()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", required=True, help="species tree (Newick)")
    ap.add_argument("--counts", default=str(BASE / "phylogeny_part/category_tables/checkm2_vs_hgt_count.csv"))
    ap.add_argument("--tip-map", default=None)
    ap.add_argument("--out-table", default="pgls_table.csv")
    ap.add_argument("--out-tree", default="pgls_tree.nwk")
    ap.add_argument("--out-dropped", default="pgls_dropped_genomes.tsv")
    a = ap.parse_args()

    df = pd.read_csv(a.counts)
    genomes = df["Genome"].astype(str).tolist()
    gset = set(genomes)
    by_norm, clash = {}, set()
    for g in genomes:
        k = norm(g)
        if k in by_norm:
            clash.add(k)
        by_norm[k] = g

    tipmap = {}
    if a.tip_map:
        for line in open(a.tip_map):
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                tipmap[parts[0].strip()] = parts[1].strip()

    tree = Phylo.read(a.tree, "newick")
    tips = tree.get_terminals()
    print(f"Tree: {len(tips)} tips; table: {len(genomes)} genomes")

    # --- match tips to genomes: manual map, exact, then version-stripped ---
    tip_to_genome, unmatched = {}, []
    for tip in tips:
        lab = tip.name
        g = tipmap.get(lab)
        if g is None:
            for c in tip_candidates(lab):
                if c in gset:
                    g = c
                    break
        if g is None:
            for c in tip_candidates(lab):
                k = norm(c)
                if k in by_norm and k not in clash:
                    g = by_norm[k]
                    break
        if g is None:
            unmatched.append(lab)
        else:
            tip_to_genome[lab] = g

    dup = [g for g, n in Counter(tip_to_genome.values()).items() if n > 1]
    if dup:
        sys.exit(f"❌ Several tips map to the same genome (resolve with --tip-map): {dup}")

    print(f"  matched tips   : {len(tip_to_genome)}")
    print(f"  unmatched tips : {len(unmatched)} (removed from the tree)"
          + (f"; first 20: {unmatched[:20]}" if unmatched else ""))

    no_tip = [g for g in genomes if g not in set(tip_to_genome.values())]
    pd.DataFrame({"Genome": no_tip}).to_csv(a.out_dropped, sep="\t", index=False)
    print(f"  genomes without a tip: {len(no_tip)} (excluded from PGLS, listed in {a.out_dropped})"
          + (f": {no_tip}" if no_tip else ""))
    if not tip_to_genome:
        sys.exit("❌ No tip matched any genome. Inspect the tip labels and use --tip-map.")

    # --- prune, rename, clean ---
    orig_label = {}
    for tip in list(tree.get_terminals()):
        if tip.name not in tip_to_genome:
            tree.prune(tip)
    for c in tree.find_clades():
        if c.is_terminal():
            g = tip_to_genome[c.name]
            orig_label[g] = c.name
            c.name = g
        else:
            c.name, c.confidence = None, None   # drop support values / node labels

    # --- branch-length check ---
    bl = [c.branch_length for c in tree.find_clades() if c is not tree.root]
    n_none = sum(b is None for b in bl)
    if n_none == len(bl):
        print("⚠️  Tree has NO branch lengths; the R script will fall back to Grafen branch lengths.")
    elif n_none:
        sys.exit(f"❌ {n_none} of {len(bl)} branches lack a length; fix the tree first.")
    else:
        n_zero = sum(1 for c in tree.get_terminals() if c.branch_length <= 0)
        if n_zero:
            print(f"⚠️  {n_zero} terminal branches have length <= 0 (the R script adds a tiny epsilon).")

    Phylo.write(tree, a.out_tree, "newick", format_branch_length="%.10g")

    order = [c.name for c in tree.get_terminals()]
    out = df.set_index("Genome").loc[order].reset_index()
    out.insert(1, "Tip_Label_Original", [orig_label[g] for g in out["Genome"]])
    out.to_csv(a.out_table, index=False)
    print(f"\n✅ {len(out)} genomes in {a.out_table}; pruned tree in {a.out_tree}")
    print(f"   HGT genes in this table: {int(out['HGT_Count'].sum()):,}  "
          f"(NaN CDS counts: {int(out['N_CDS'].isna().sum())}, NaN completeness: {int(out['Completeness'].isna().sum())})")


if __name__ == "__main__":
    main()
