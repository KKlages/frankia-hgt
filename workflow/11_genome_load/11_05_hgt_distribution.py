#!/usr/bin/env python3
"""
hgt_where.py

Addresses two questions (K. Pawlowski):
  1. Where did HGT take place preferentially, and where particularly rarely?
  2. HGT per genome and, in parallel, per gene in the genome: does cluster 2 (Ca. Protofrankia)
     carry relatively more HGT per gene than the other clusters?

Part A - distribution (always)
  * concentration of foreign HGT genes over the 109 genomes (top 10% share, genomes holding half,
    Gini coefficient), hotspot and coldspot genomes
  * per cluster: foreign HGT genes per genome, per 1,000 genes (pooled and median) and per Mb;
    intra-genus transfers donated and received per genome and per 1,000 genes
Part B - contig check (with --bakta-dir and --hgt)
  Genomes assembled from nodule metagenomes can contain misbinned contigs of co-occurring bacteria,
  whose genes would look like HGT. Per genome: share of HGT genes on HGT-dominated contigs
  (>= 50% of the contig's genes are HGT genes) and on short contigs (< 10 kb), compared between
  clusters and between Candidatus (uncultured) and cultured genomes.

Inputs
  --load      hgt_load_per_genome.tsv from cluster_hgt_summary.py
  --matrix    cluster_transfer_matrix.csv from the cluster-transfer script (corrected clusters!)
  --names     genome_name_list_updated.txt (optional, for names and the Candidatus flag)
  --hgt       category_tables/final_hgt_table.csv (Genome, Protein)          [Part B]
  --bakta-dir bakta_output with <genome>/<genome>.tsv and <genome>.fna       [Part B]
Outputs
  hgt_where_clusters.tsv, hgt_where_genomes.tsv, hgt_where_contigs.tsv (Part B)
"""

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu

ORDER = ["Frankia s. str.", "Ca. Protofrankia", "Parafrankia", "Pseudofrankia"]


def base(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


def cluster_key(label):
    """Maps matrix labels such as 'Frankia', 'Frankia s.str.' or 'Protofrankia' to the names used here."""
    s = str(label).lower()
    if "proto" in s:
        return "Ca. Protofrankia"
    if "para" in s:
        return "Parafrankia"
    if "pseudo" in s:
        return "Pseudofrankia"
    if "frankia" in s:
        return "Frankia s. str."
    return label


def gini(x):
    x = np.sort(np.asarray(x, float))
    n = len(x)
    return float((2 * np.arange(1, n + 1) - n - 1).dot(x) / (n * x.sum())) if x.sum() else 0.0


def part_a(load, matrix_path, names):
    g = load.copy()
    g["Name"] = g["Genome"].map(lambda x: names.get(base(x), x))
    g = g.sort_values("Foreign_HGT", ascending=False).reset_index(drop=True)
    total = g["Foreign_HGT"].sum()
    cum = g["Foreign_HGT"].cumsum() / total
    top10 = int(np.ceil(0.1 * len(g)))
    print("=== Where is foreign HGT concentrated? ===")
    print(f"{len(g)} genomes, {int(total):,} foreign HGT genes")
    print(f"  top 10% of genomes ({top10}) carry {100 * cum.iloc[top10 - 1]:.1f}% of all foreign HGT genes")
    print(f"  half of all foreign HGT genes lie in {int((cum < 0.5).sum()) + 1} genomes")
    print(f"  genomes without any foreign HGT gene: {int((g['Foreign_HGT'] == 0).sum())}")
    print(f"  Gini coefficient (0 = even, 1 = all in one genome): {gini(g['Foreign_HGT']):.2f}")
    print("\nHotspots (highest foreign HGT genes per 1,000 genes):")
    print(g.sort_values("HGT_per_1000_CDS", ascending=False).head(10)[
        ["Name", "Cluster", "CDS", "Foreign_HGT", "HGT_per_1000_CDS", "HGT_per_Mb"]].to_string(index=False))
    print("\nGenomes without foreign HGT genes, per cluster:")
    print(g[g["Foreign_HGT"] == 0].groupby("Cluster").size().reindex(ORDER, fill_value=0).to_string())

    rows = []
    mat = pd.read_csv(matrix_path, index_col=0) if matrix_path else None
    if mat is not None:
        mat.index = [cluster_key(i) for i in mat.index]
        mat.columns = [cluster_key(c) for c in mat.columns]
    for c in ORDER:
        sub = g[g["Cluster"] == c]
        n, genes, mb = len(sub), sub["CDS"].sum(), sub["Size_Mb"].sum()
        r = {"Cluster": c, "Genomes": n, "Genes_total": int(genes),
             "Foreign_HGT": int(sub["Foreign_HGT"].sum()),
             "Foreign_per_genome": round(sub["Foreign_HGT"].sum() / n, 1),
             "Foreign_per_1000_genes_pooled": round(1000 * sub["Foreign_HGT"].sum() / genes, 2),
             "Foreign_per_1000_genes_median": round(sub["HGT_per_1000_CDS"].median(), 2),
             "Foreign_per_Mb_median": round(sub["HGT_per_Mb"].median(), 2)}
        if mat is not None and c in mat.index:
            don, rec = mat.loc[c].sum(), mat[c].sum()
            r.update({"Intra_donated": int(don), "Intra_received": int(rec),
                      "Intra_donated_per_genome": round(don / n, 1), "Intra_received_per_genome": round(rec / n, 1),
                      "Intra_donated_per_1000_genes": round(1000 * don / genes, 3),
                      "Intra_received_per_1000_genes": round(1000 * rec / genes, 3)})
        rows.append(r)
    t = pd.DataFrame(rows)
    print("\n=== Per cluster: per genome vs per 1,000 genes ===")
    print(t.T.to_string(header=False))
    groups = [g.loc[g["Cluster"] == c, "HGT_per_1000_CDS"].dropna() for c in ORDER]
    H, p = kruskal(*groups)
    print(f"\nForeign HGT genes per 1,000 genes across clusters: Kruskal-Wallis H = {H:.2f}, p = {p:.2g}")
    proto, others = groups[1], pd.concat([groups[0], groups[2], groups[3]])
    u, p2 = mannwhitneyu(proto, others, alternative="two-sided")
    print(f"Ca. Protofrankia vs. all other genomes, per 1,000 genes: median {proto.median():.2f} vs "
          f"{others.median():.2f}, Mann-Whitney p = {p2:.2g}")
    print("(Genomes of a cluster share ancestry; treat these p-values as descriptive.)")
    t.to_csv("hgt_where_clusters.tsv", sep="\t", index=False)
    g.to_csv("hgt_where_genomes.tsv", sep="\t", index=False)
    return g


def part_b(g, hgt_path, bakta_dir, names):
    hgt = pd.read_csv(hgt_path, low_memory=False, usecols=["Genome", "Protein"])
    hgt_set = set(zip(hgt["Genome"].map(base), hgt["Protein"].astype(str)))
    rows, flagged = [], []
    for gen in g["Genome"]:
        d = Path(bakta_dir) / gen
        if not d.is_dir():
            d = next((p for p in Path(bakta_dir).iterdir() if p.is_dir() and base(p.name) == base(gen)), None)
        tsv = next(d.glob("*.tsv"), None) if d else None
        tsv = next((p for p in d.glob("*.tsv") if not p.name.endswith(("hypotheticals.tsv", "inference.tsv"))), tsv) if d else None
        if tsv is None:
            continue
        cds = []
        for line in open(tsv):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) > 5 and f[1].lower() == "cds":
                cds.append((f[0], f[5]))
        if not cds:
            continue
        lens = {}
        fna = next(d.glob("*.fna"), None)
        if fna:
            cur = None
            for line in open(fna):
                if line.startswith(">"):
                    cur = line[1:].split()[0]
                    lens[cur] = 0
                elif cur:
                    lens[cur] += len(line.strip())
        c = pd.DataFrame(cds, columns=["contig", "locus"])
        c["hgt"] = [(base(gen), l) in hgt_set for l in c["locus"]]
        per = c.groupby("contig")["hgt"].agg(["sum", "size"])
        per["share"] = per["sum"] / per["size"]
        n_hgt = int(c["hgt"].sum())
        if n_hgt == 0:
            continue
        dominated = per.index[per["share"] >= 0.5]
        short = [k for k in per.index if lens.get(k, 1e9) < 10_000]
        on_dom = c[c["contig"].isin(dominated) & c["hgt"]]
        for _, r in on_dom.iterrows():
            flagged.append({"Genome": gen, "Protein": r["locus"], "Contig": r["contig"],
                            "Contig_length": lens.get(r["contig"]), "Contig_genes": int(per.at[r["contig"], "size"]),
                            "Contig_HGT_share": round(per.at[r["contig"], "share"], 2)})
        rows.append({"Genome": gen, "Cluster": g.set_index("Genome").at[gen, "Cluster"],
                     "Candidatus": "candidatus" in names.get(base(gen), "").lower(),
                     "HGT_genes": n_hgt, "Contigs": len(per),
                     "HGT_on_dominated_contigs_%": round(100 * c[c["contig"].isin(dominated)]["hgt"].sum() / n_hgt, 1),
                     "HGT_on_short_contigs_%": round(100 * c[c["contig"].isin(short)]["hgt"].sum() / n_hgt, 1),
                     "All_genes_on_short_contigs_%": round(100 * c["contig"].isin(short).mean(), 1),
                     "HGT_on_dominated_contigs_n": len(on_dom)})
    b = pd.DataFrame(rows)
    b.to_csv("hgt_where_contigs.tsv", sep="\t", index=False)
    pd.DataFrame(flagged).to_csv("hgt_on_dominated_contigs.tsv", sep="\t", index=False)
    print("\n=== Contig check (possible misbinned contigs) ===")
    print(f"{len(b)} genomes with HGT genes checked")
    print(b.groupby("Cluster")[["HGT_on_dominated_contigs_%", "HGT_on_short_contigs_%",
                                "All_genes_on_short_contigs_%"]].median().reindex(ORDER).round(1).to_string())
    print("(compare HGT_on_short_contigs_% with All_genes_on_short_contigs_%: fragmented assemblies put many genes "
          "on short contigs anyway)")
    if b["Candidatus"].any():
        print("\nCandidatus (uncultured) vs. cultured genomes, medians:")
        print(b.groupby("Candidatus")[["HGT_on_dominated_contigs_%", "HGT_on_short_contigs_%"]].median().round(1)
              .rename(index={True: "Candidatus", False: "cultured"}).to_string())
    print("\nGenomes with the most HGT genes on HGT-dominated contigs:")
    print(b.sort_values("HGT_on_dominated_contigs_n", ascending=False).head(10)[
        ["Genome", "Cluster", "Candidatus", "HGT_genes", "HGT_on_dominated_contigs_n", "HGT_on_dominated_contigs_%",
         "HGT_on_short_contigs_%", "All_genes_on_short_contigs_%"]].to_string(index=False))

    # sensitivity: drop HGT genes on HGT-dominated contigs and recompute the per-gene load
    drop = b.set_index("Genome")["HGT_on_dominated_contigs_n"]
    h = g.set_index("Genome").copy()
    h["Foreign_sens"] = h["Foreign_HGT"] - drop.reindex(h.index).fillna(0)
    h["per1000_sens"] = 1000 * h["Foreign_sens"] / h["CDS"]
    tot = int(drop.sum())
    print(f"\n=== Sensitivity: without the {tot} HGT genes on HGT-dominated contigs "
          f"({100 * tot / h['Foreign_HGT'].sum():.1f}% of all) ===")
    sens = pd.DataFrame({
        "Removed": drop.groupby(b.set_index("Genome")["Cluster"]).sum().reindex(ORDER).fillna(0).astype(int),
        "Median_per_1000_before": h.groupby("Cluster")["HGT_per_1000_CDS"].median().reindex(ORDER).round(2),
        "Median_per_1000_after": h.groupby("Cluster")["per1000_sens"].median().reindex(ORDER).round(2),
        "Pooled_per_1000_after": (1000 * h.groupby("Cluster")["Foreign_sens"].sum()
                                  / h.groupby("Cluster")["CDS"].sum()).reindex(ORDER).round(2)})
    print(sens.to_string())
    sens.to_csv("hgt_where_sensitivity.tsv", sep="\t")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--load", default="hgt_load_per_genome.tsv")
    ap.add_argument("--matrix", help="cluster_transfer_matrix.csv (made with the corrected cluster file)")
    ap.add_argument("--names")
    ap.add_argument("--hgt", help="category_tables/final_hgt_table.csv")
    ap.add_argument("--bakta-dir")
    a = ap.parse_args()
    names = {}
    if a.names:
        for line in open(a.names):
            p = re.split(r"\t|,", line.strip(), maxsplit=1)
            if len(p) == 2 and p[0].lower() not in {"genome", "id"}:
                names[base(p[0])] = p[1].strip()
    g = part_a(pd.read_csv(a.load, sep="\t"), a.matrix, names)
    if a.hgt and a.bakta_dir:
        part_b(g, a.hgt, a.bakta_dir, names)
    print("\nWritten: hgt_where_clusters.tsv, hgt_where_genomes.tsv" + (
        ", hgt_where_contigs.tsv, hgt_on_dominated_contigs.tsv, hgt_where_sensitivity.tsv" if a.hgt and a.bakta_dir else ""))


if __name__ == "__main__":
    main()
