#!/usr/bin/env python3
"""
fig_bgc_cog_panels.py

One multi-panel figure from existing results (nothing is recomputed):
  a  BGCs per genome, stacked by antiSMASH category, with a cluster strip
  b  number of BGCs per category across all genomes
  c  fold enrichment of COG categories among foreign HGT genes
Panels a and b share one colour per BGC category.

Inputs
  --bgc-tsv    all_bgcs_mapped.tsv from bigscape_summary.py (columns genome_id, category)
  --cog        cog_enrichment_all_hgt.csv from cog_enrichment.py
  --clusters   clusters.txt (accession, colour, cluster): restricts panel a to the analysed
               genomes, orders them by cluster and draws the cluster strip
  --names      genome_name_list_updated.txt (accession -> strain name)
Output
  <out>.png (300 dpi), <out>.pdf, <out>.svg

Usage
  python fig_bgc_cog_panels.py --bgc-tsv all_bgcs_mapped.tsv \
      --cog ../phylogeny_part/cog_enrichment_all_hgt.csv \
      --clusters ../phylogeny_part/clusters.txt --names genome_name_list_updated.txt
"""

import argparse
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import pandas as pd

COG_SHORT = {
    "J": "Translation", "A": "RNA processing", "K": "Transcription", "L": "Replication and repair",
    "B": "Chromatin structure", "D": "Cell cycle control", "Y": "Nuclear structure", "V": "Defense mechanisms",
    "T": "Signal transduction", "M": "Cell wall/membrane", "N": "Cell motility", "Z": "Cytoskeleton",
    "W": "Extracellular structures", "U": "Intracellular trafficking", "O": "Protein turnover, chaperones",
    "X": "Mobilome", "C": "Energy production", "G": "Carbohydrate metabolism", "E": "Amino acid metabolism",
    "F": "Nucleotide metabolism", "H": "Coenzyme metabolism", "I": "Lipid metabolism",
    "P": "Inorganic ion transport", "Q": "Secondary metabolites", "R": "General function prediction",
    "S": "Function unknown",
}
SUPERCAT_COLOURS = {"Information Storage": "#4C72B0", "Cellular Processes": "#55A868",
                    "Metabolism": "#C44E52", "Poorly Characterized": "#8172B2"}
CLUSTER_ORDER = ["Frankia", "Protofrankia", "Parafrankia", "Pseudofrankia"]
CLUSTER_LABEL = {"Frankia": "Frankia s. str."}


def base(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


def italic(name):
    """Italicises genus (and species epithet) with mathtext; 'Candidatus' alone is italic."""
    t = str(name).split()
    if not t or not re.fullmatch(r"[A-Z][a-z]+", t[0]):
        return str(name)
    k = 2 if len(t) > 1 and re.fullmatch(r"[a-z]+", t[1]) else 1
    return "$\\it{" + "\\ ".join(t[:k]) + "}$" + ("" if len(t) == k else " " + " ".join(t[k:]))


LETTER_FORMAT = "({})"          # panel labels "(a)", "(b)", "(c)"; set with --letter-format


def panel_letter(ax, letter, x=-0.02):
    ax.text(x, 1.01, LETTER_FORMAT.format(letter), transform=ax.transAxes, fontsize=10, fontweight="bold",
            va="bottom", ha="right")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bgc-tsv", default="all_bgcs_mapped.tsv")
    ap.add_argument("--cog", default="../phylogeny_part/cog_enrichment_all_hgt.csv")
    ap.add_argument("--clusters", default="../phylogeny_part/clusters.txt")
    ap.add_argument("--names", default="genome_name_list_updated.txt")
    ap.add_argument("--out", default="Figure_bgc_cog")
    ap.add_argument("--letters", default="abc", help="panel letters, e.g. ABC")
    ap.add_argument("--letter-format", default="({})", help='panel label format, e.g. "({})" -> (a), "{}" -> a')
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--keep-hybrids", action="store_true",
                    help="keep hybrid categories (e.g. NRPS.PKS) separate instead of grouping them as 'Hybrid'")
    ap.add_argument("--min-bgcs", type=int, default=20,
                    help="categories with fewer BGCs are grouped into 'Other' (default 20)")
    a = ap.parse_args()
    global LETTER_FORMAT
    LETTER_FORMAT = a.letter_format

    # ── data ──────────────────────────────────────────────────────────────────
    bgc = pd.read_csv(a.bgc_tsv, sep="\t")
    bgc["g"] = bgc["genome_id"].map(base)
    clusters = {base(l.split()[0]): l.split()[-1] for l in open(a.clusters) if l.strip()}
    names = {}
    for line in open(a.names):
        parts = re.split(r"\t|,", line.strip(), maxsplit=1)
        if len(parts) == 2 and parts[0].lower() not in {"genome", "genome_id", "id"}:
            names[base(parts[0])] = parts[1].strip()

    print(f"{a.clusters}: {len(clusters)} genomes; {a.bgc_tsv}: {bgc['g'].nunique()} genomes with BGCs")
    if len(clusters) != 109:
        print(f"WARNING: {a.clusters} lists {len(clusters)} genomes, not the 109 analysed ones. "
              "Use the 109-genome cluster file.")
    dropped = sorted(set(bgc["g"]) - set(clusters))
    if dropped:
        print(f"Genomes with BGCs but missing from {a.clusters} (left out): {', '.join(dropped)}")
    bgc = bgc[bgc["g"].isin(clusters)].copy()
    no_bgc = sorted(set(clusters) - set(bgc["g"]))
    if no_bgc:
        print(f"Genomes in {a.clusters} without any BGC: {len(no_bgc)}"
              + ("" if len(no_bgc) > 5 else ": " + ", ".join(no_bgc)))

    # group hybrid and rare categories so that the colours stay distinguishable
    raw = bgc["category"].astype(str)
    grouped = raw.where(a.keep_hybrids | ~raw.str.contains(r"\."), "Hybrid")
    grouped = grouped.replace({"other": "Other"})
    counts = grouped.value_counts()
    rare = [c for c in counts.index if counts[c] < a.min_bgcs and c not in ("Other", "Hybrid")]
    grouped = grouped.where(~grouped.isin(rare), "Other")
    bgc["category"] = grouped
    mapping = (pd.DataFrame({"antiSMASH category": raw, "shown as": grouped})
               .value_counts().rename("BGCs").reset_index().sort_values(["shown as", "BGCs"], ascending=[True, False]))
    print("\nCategory grouping (check against the BGC numbers in the text):")
    print(mapping.to_string(index=False))
    print("\nBGCs per shown category:")
    print(bgc["category"].value_counts().to_string())

    per = bgc.groupby(["g", "category"]).size().unstack(fill_value=0)
    cats = per.sum().sort_values(ascending=False).index.tolist()           # most frequent first
    cats = [c for c in cats if c not in ("Hybrid", "Other")] + [c for c in ("Hybrid", "Other") if c in cats]
    per = per[cats]
    per["cluster"] = [clusters[g] for g in per.index]
    per["rank"] = per["cluster"].map({c: i for i, c in enumerate(CLUSTER_ORDER)}).fillna(9)
    per["total"] = per[cats].sum(axis=1)
    per = per.sort_values(["rank", "total"], ascending=[True, False])
    totals = bgc["category"].value_counts()
    palette = plt.get_cmap("tab20").colors
    cat_colour = {c: palette[i % len(palette)] for i, c in enumerate(cats)}
    cat_colour.update({c: col for c, col in (("Hybrid", "#8C8C8C"), ("Other", "#D0D0D0")) if c in cat_colour})
    if len(cats) > len(palette):
        print(f"WARNING: {len(cats)} categories but only {len(palette)} distinct colours; raise --min-bgcs")

    cog = pd.read_csv(a.cog)
    cog = cog.sort_values("Fold_Enrichment").reset_index(drop=True)
    print(f"Panels a/b: {len(bgc):,} BGCs in {len(per)} genomes, {len(cats)} categories; "
          f"panel c: {len(cog)} COG categories")

    # ── layout ────────────────────────────────────────────────────────────────
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 7})
    fig = plt.figure(figsize=(7.2, 9.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, width_ratios=[0.035, 1.0, 1.05], height_ratios=[0.8, 1.2])
    ax_strip = fig.add_subplot(gs[:, 0])
    ax_a = fig.add_subplot(gs[:, 1], sharey=ax_strip)
    ax_b = fig.add_subplot(gs[0, 2])
    ax_c = fig.add_subplot(gs[1, 2])

    # a: stacked BGCs per genome
    y = list(range(len(per)))
    left = [0] * len(per)
    for c in cats:
        ax_a.barh(y, per[c], left=left, color=cat_colour[c], height=0.85, linewidth=0)
        left = [l + v for l, v in zip(left, per[c])]
    ax_a.set_ylim(len(per) - 0.5, -0.5)
    ax_a.set_xlabel("BGCs per genome")
    ax_a.tick_params(axis="y", left=False, labelleft=False)
    for s in ("top", "right", "left"):
        ax_a.spines[s].set_visible(False)
    ax_a.grid(axis="x", color="#E5E5E5", linewidth=0.5)
    ax_a.set_axisbelow(True)

    # cluster strip with genome names
    clus_col = {"Frankia": "#E41A1C", "Protofrankia": "#984EA3", "Parafrankia": "#4DAF4A", "Pseudofrankia": "#377EB8"}
    for i, c in enumerate(per["cluster"]):
        ax_strip.add_patch(plt.Rectangle((0, i - 0.5), 1, 1, color=clus_col.get(c, "#999999"), linewidth=0))
    ax_strip.set_xlim(0, 1)
    ax_strip.set_xticks([])
    ax_strip.set_yticks(y)
    ax_strip.set_yticklabels([italic(names.get(g, g)) for g in per.index], fontsize=4.2)
    ax_strip.tick_params(axis="y", length=0, pad=1.5)
    for s in ax_strip.spines.values():
        s.set_visible(False)
    ax_a.legend(handles=[Patch(color=clus_col[c], label=italic(CLUSTER_LABEL.get(c, c))) for c in CLUSTER_ORDER],
                loc="upper center", bbox_to_anchor=(0.5, -0.045), ncol=2, fontsize=6, frameon=False,
                handlelength=1.2, columnspacing=1.0)

    # b: BGC categories
    order_b = totals.sort_values().index
    ax_b.barh(range(len(order_b)), totals[order_b], color=[cat_colour[c] for c in order_b], height=0.75)
    ax_b.set_yticks(range(len(order_b)))
    ax_b.set_yticklabels(order_b)
    for i, v in enumerate(totals[order_b]):
        ax_b.text(v + totals.max() * 0.01, i, f"{v:,}", va="center", fontsize=6)
    ax_b.set_xlabel(f"BGCs (total {len(bgc):,})")
    ax_b.set_xlim(0, totals.max() * 1.15)
    for s in ("top", "right"):
        ax_b.spines[s].set_visible(False)

    # c: COG enrichment
    labels = [f"{r.COG_Code}  {COG_SHORT.get(r.COG_Code, r.Description)}" for r in cog.itertuples()]
    ax_c.barh(range(len(cog)), cog["Fold_Enrichment"], height=0.75,
              color=[SUPERCAT_COLOURS.get(s, "#7F7F7F") for s in cog["Supercategory"]])
    ax_c.axvline(1, color="black", linestyle="--", linewidth=0.8)
    for i, r in enumerate(cog.itertuples()):
        mark = "*" if r.FDR_enrichment <= a.fdr else ("†" if r.FDR_depletion <= a.fdr else "")
        if mark:
            ax_c.text(r.Fold_Enrichment + 0.04, i, mark, va="center", fontsize=8, fontweight="bold")
    ax_c.set_yticks(range(len(cog)))
    ax_c.set_yticklabels(labels)
    ax_c.set_ylim(-0.6, len(cog) - 0.4)
    ax_c.set_xlabel("Fold enrichment\n(foreign HGT genes vs. other genes)")
    for s in ("top", "right"):
        ax_c.spines[s].set_visible(False)
    ax_c.legend(handles=[Patch(color=v, label=k.replace("Information Storage", "Information storage")
                               .replace("Cellular Processes", "Cellular processes")
                               .replace("Poorly Characterized", "Poorly characterized"))
                         for k, v in SUPERCAT_COLOURS.items()]
                + [Line2D([0], [0], color="black", linestyle="--", linewidth=0.8, label="No enrichment")],
                loc="upper center", bbox_to_anchor=(0.3, -0.09), ncol=2, fontsize=6, frameon=False,
                handlelength=1.2, columnspacing=1.0)

    # panel letters: placed after the layout is final, (a) and (b) on the same line
    fig.canvas.draw()
    fig.set_layout_engine("none")
    pa, pb, pc = ax_strip.get_tightbbox(), ax_b.get_position(), ax_c.get_position()
    inv = fig.transFigure.inverted()
    xa = inv.transform((pa.x0, 0))[0]
    xb = inv.transform((ax_b.get_tightbbox().x0, 0))[0]
    xc = inv.transform((ax_c.get_tightbbox().x0, 0))[0]
    top = max(pb.y1, ax_strip.get_position().y1) + 0.012
    for x, y, letter in ((xa, top, a.letters[0]), (xb, top, a.letters[1]), (xc, pc.y1 + 0.012, a.letters[2])):
        fig.text(x, y, LETTER_FORMAT.format(letter), fontsize=10, fontweight="bold", ha="left", va="bottom")

    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{a.out}.{ext}", dpi=300, bbox_inches="tight")
    print(f"Written: {a.out}.png / .pdf / .svg")


if __name__ == "__main__":
    main()
