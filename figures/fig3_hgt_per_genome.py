#!/usr/bin/env python3
"""
fig3_hgt_per_genome.py

Horizontal bar chart of AI-positive candidates and foreign HGT genes per genome
(Fig. 3). Both counts come from the same table, category_tables/hgt_classified.csv,
so they always match the gene sets used in the rest of the paper.

Each genome has one bar: the full grey bar is the number of AI-positive candidates,
the orange part the foreign HGT genes among them. All Frankia genomes are shown,
including those without candidates (bar of length zero).

Inputs
  --table      category_tables/hgt_classified.csv (Genome, Norm_Alien_Index, foreign_hgt)
  --faa-dir    one <genome>.faa per Frankia genome (genome list and number of CDS)
  --names      optional: genome ID and display name, tab- or comma-separated
  --clusters   optional: genome ID and cluster name, adds a coloured cluster strip
  --tree       optional: rooted species tree; genomes are then shown in tree order
               (default: sorted by the number of candidates)
Outputs (in --outdir)
  hgt_per_genome.png / .pdf / .svg
  hgt_per_genome_counts.tsv   per genome: CDS, candidates, foreign HGT genes and their
                              share of all CDS, and the number of genes per HGT class

Usage
  python fig3_hgt_per_genome.py --names genome_name_list.txt --clusters clusters.txt \
      --tree frankia_paper_tree.treefile
"""

import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pandas as pd

BASE = Path("/data/kilian/stockholm_internship/paper_run")
GREY, ORANGE = "#C8C8C8", "#E66101"
CLUSTER_COLOURS = {"frankia": "#C0392B", "protofrankia": "#2E86C1",
                   "parafrankia": "#28B463", "pseudofrankia": "#8E44AD"}


def base(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


def italic(name):
    """Italicises the genus (and species epithet) of a display name with mathtext."""
    t = str(name).split()
    if not t or not re.fullmatch(r"[A-Z][a-z]+", t[0]):
        return str(name)
    k = 2 if len(t) > 1 and re.fullmatch(r"[a-z]+", t[1]) else 1
    return "$\\it{" + "\\ ".join(t[:k]) + "}$" + ("" if len(t) == k else " " + " ".join(t[k:]))


def read_pairs(path):
    """Two-column file (ID, value), tab- or comma-separated; a header line is skipped."""
    out = {}
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = re.split(r"\t|,", line, maxsplit=1)
        if len(parts) == 2 and parts[0].strip().lower() not in {"genome", "genome_id", "accession", "id"}:
            out[base(parts[0])] = parts[1].strip()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default=str(BASE / "phylogeny_part/category_tables/hgt_classified.csv"))
    ap.add_argument("--faa-dir", default=str(BASE / "database/frankia_faas"))
    ap.add_argument("--names", default=str(BASE / "visualization/genome_name_list.txt"))
    ap.add_argument("--clusters", default=None)
    ap.add_argument("--tree", default=None)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()
    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # genomes and CDS counts
    faas = sorted(Path(a.faa_dir).glob("*.faa"))
    cds = {base(p.stem): sum(1 for line in open(p) if line.startswith(">")) for p in faas}
    file_id = {base(p.stem): p.stem for p in faas}
    print(f"Frankia genomes: {len(cds)}")

    # candidates and foreign HGT genes
    d = pd.read_csv(a.table, low_memory=False)
    d["g"] = d["Genome"].map(base)
    d["Norm_Alien_Index"] = pd.to_numeric(d["Norm_Alien_Index"], errors="coerce")
    flag = "foreign_hgt" if "foreign_hgt" in d.columns else "HGT_gene"
    d["is_hgt"] = d[flag].astype(str).str.strip().str.lower().isin(["true", "1", "1.0"])
    cand = d[d["Norm_Alien_Index"] > 0]
    unknown = sorted(set(cand["g"]) - set(cds))
    if unknown:
        print(f"WARNING: {len(unknown)} genomes in the table have no proteome in --faa-dir: {unknown}")

    t = pd.DataFrame({"Genome": list(cds), "CDS": list(cds.values())}).set_index("Genome")
    t["candidates"] = cand.groupby("g").size()
    t["foreign_hgt"] = cand[cand["is_hgt"]].groupby("g").size()
    if "hgt_class" in cand.columns:
        t = t.join(cand.pivot_table(index="g", columns="hgt_class", values="Protein",
                                    aggfunc="count"))
    t = t.fillna(0).astype({c: int for c in t.columns if c != "CDS"})
    t["foreign_hgt_pct_of_CDS"] = (100 * t["foreign_hgt"] / t["CDS"]).round(2)

    names = read_pairs(a.names) if a.names and Path(a.names).is_file() else {}
    clusters = read_pairs(a.clusters) if a.clusters else {}
    t["name"] = [names.get(g, g) for g in t.index]
    t["cluster"] = [clusters.get(g, "") for g in t.index]

    # order: species tree (top to bottom) or number of candidates
    if a.tree:
        from Bio import Phylo
        tips = [base(c.name) for c in Phylo.read(a.tree, "newick").get_terminals() if c.name]
        order = [g for g in tips if g in t.index] + [g for g in t.index if g not in tips]
        t = t.loc[order]
    else:
        t = t.sort_values(["candidates", "foreign_hgt"], ascending=False)
    t.rename(index=file_id).to_csv(outdir / "hgt_per_genome_counts.tsv", sep="\t", index_label="Genome")

    # figure
    n = len(t)
    y = range(n)
    height = max(4, 0.105 * n + 1.2)
    widths = [0.035, 1] if clusters else [1]
    fig, axes = plt.subplots(1, len(widths), figsize=(7, height), sharey=True,
                             gridspec_kw={"width_ratios": widths, "wspace": 0.02})
    ax = axes[-1] if clusters else axes
    ax.barh(list(y), t["candidates"], color=GREY, height=0.8, label="AI-positive candidates")
    ax.barh(list(y), t["foreign_hgt"], color=ORANGE, height=0.8, label="Foreign HGT genes")
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_yticks(list(y))
    labels = [italic(x) for x in t["name"]]
    ax.set_yticklabels(labels, fontsize=5.5)
    ax.set_xlabel("Number of genes", fontsize=8)
    ax.tick_params(axis="x", labelsize=7)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    handles = [Patch(color=GREY, label="AI-positive candidates"), Patch(color=ORANGE, label="Foreign HGT genes")]

    if clusters:
        strip = axes[0]
        names_c = [c for c in dict.fromkeys(t["cluster"]) if c]
        palette = ["#7F7F7F", "#BCBD22", "#17BECF", "#8C564B"]
        colour = {c: CLUSTER_COLOURS.get(c.lower().replace(" s. str.", ""), palette[i % len(palette)])
                  for i, c in enumerate(names_c)}
        for i, c in enumerate(t["cluster"]):
            if c:
                strip.add_patch(plt.Rectangle((0, i - 0.5), 1, 1, color=colour[c], linewidth=0))
        strip.set_xlim(0, 1)
        strip.set_xticks([])
        strip.tick_params(axis="y", length=0)
        strip.set_yticklabels(labels, fontsize=5.5)
        for s in strip.spines.values():
            s.set_visible(False)
        ax.tick_params(axis="y", labelleft=False)
        handles += [Patch(color=colour[c], label=italic(c)) for c in names_c]

    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3,
              fontsize=7, frameon=False, borderaxespad=0.3)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(outdir / f"hgt_per_genome.{ext}", dpi=300, bbox_inches="tight")

    # summary for the text
    tot_c, tot_h = int(t["candidates"].sum()), int(t["foreign_hgt"].sum())
    top = t["foreign_hgt"].idxmax()
    top_pct = t["foreign_hgt_pct_of_CDS"].idxmax()
    print(f"\nGenomes shown                      : {n}")
    print(f"  with >= 1 candidate              : {int((t['candidates'] > 0).sum())}")
    print(f"  with >= 1 foreign HGT gene       : {int((t['foreign_hgt'] > 0).sum())}")
    print(f"AI-positive candidates             : {tot_c:,}")
    print(f"Foreign HGT genes                  : {tot_h:,} ({100 * tot_h / max(tot_c, 1):.1f}% of candidates)")
    print(f"Coding sequences in all genomes    : {int(t['CDS'].sum()):,} "
          f"(foreign HGT genes = {100 * tot_h / t['CDS'].sum():.2f}%)")
    print(f"Foreign HGT genes per genome       : median {t['foreign_hgt'].median():.0f}, "
          f"range {t['foreign_hgt'].min()}-{t['foreign_hgt'].max()}")
    print(f"Most foreign HGT genes             : {t.at[top, 'foreign_hgt']} ({t.at[top, 'name']})")
    print(f"Highest share of CDS               : {t.at[top_pct, 'foreign_hgt_pct_of_CDS']}% ({t.at[top_pct, 'name']})")
    print(f"\nWritten: {outdir / 'hgt_per_genome.png'} (.pdf, .svg) and {outdir / 'hgt_per_genome_counts.tsv'}")


if __name__ == "__main__":
    main()
