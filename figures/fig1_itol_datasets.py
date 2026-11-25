#!/usr/bin/env python3
"""
make_itol_datasets.py

Writes iTOL annotation files for Fig. 1 (species tree with HGT load per genome).
Drag the files onto the tree in iTOL; the bars are aligned with the tips automatically.

  itol_clusters.txt   DATASET_COLORSTRIP  cluster of each genome (Okabe-Ito colours, colour-blind safe),
                                          with the cluster number (1-4) written once into each block
                                          and a numbered legend
  itol_hgt_bars.txt   DATASET_MULTIBAR    stacked bar per genome: foreign HGT genes (orange)
                                          + remaining AI-positive candidates (grey); total = candidates
  itol_labels.txt     LABELS              strain names instead of accessions as tip labels

Inputs
  --counts    hgt_per_genome_counts.tsv from fig3_hgt_per_genome.py (Genome, candidates, foreign_hgt)
  --clusters  clusters.txt (accession, colour, cluster) for the 109 genomes
  --names     genome_name_list_updated.txt (accession -> strain name)
  --tree      the tree file loaded in iTOL (recommended): IDs are written exactly as the tip
              labels in the tree (version suffixes such as .1 may differ between files); also needed
              to place the cluster number in the middle of each block

Usage
  python make_itol_datasets.py --counts hgt_per_genome_counts.tsv --clusters clusters.txt \
      --names genome_name_list_updated.txt --tree frankia_paper_tree.treefile
"""

import argparse
import re

# Okabe-Ito colours, the same as in fig_bgc_cog_panels.py (Fig. 4)
COLOURS = {"Frankia": "#0072B2", "Protofrankia": "#CC79A7", "Parafrankia": "#009E73", "Pseudofrankia": "#000000"}
NUMBER = {"Frankia": 1, "Protofrankia": 2, "Parafrankia": 3, "Pseudofrankia": 4}
LEGEND = {"Frankia": "1 Frankia", "Protofrankia": "2 Ca. Protofrankia/Protofrankia",
          "Parafrankia": "3 Parafrankia", "Pseudofrankia": "4 Pseudofrankia"}
FOREIGN, OTHER = "#E66101", "#C8C8C8"
OUTGROUP = {"GCF_000585375": "Cryptosporangium arvum"}


def base(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


def tree_tips(path):
    nwk = open(path).read()
    tips = re.findall(r"[(,]\s*'?([^():,;'\[\]]+?)'?\s*(?=[:,)])", nwk)
    return [t.strip() for t in tips if t.strip()]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--names", required=True)
    ap.add_argument("--tree")
    ap.add_argument("--bar-width", type=int, default=300, help="maximum bar length in iTOL pixels")
    a = ap.parse_args()

    counts = {}
    with open(a.counts) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ig, ic, ih = head.index("Genome"), head.index("candidates"), head.index("foreign_hgt")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            counts[base(p[ig])] = (int(float(p[ic])), int(float(p[ih])))
    clusters = {base(l.split()[0]): l.split()[-1] for l in open(a.clusters) if l.strip()}
    names = {}
    for line in open(a.names):
        parts = re.split(r"\t|,", line.strip(), maxsplit=1)
        if len(parts) == 2 and parts[0].lower() not in {"genome", "genome_id", "id"}:
            names[base(parts[0])] = parts[1].strip()
    names.update({k: v for k, v in OUTGROUP.items() if k not in names})

    # IDs exactly as written in the tree
    ids = {g: g for g in clusters}
    if a.tree:
        tips = tree_tips(a.tree)
        by_base = {base(t): t for t in tips}
        ids = {g: by_base[g] for g in clusters if g in by_base}
        missing = sorted(set(clusters) - set(ids))
        extra = sorted(base(t) for t in tips if base(t) not in clusters and base(t) not in OUTGROUP)
        print(f"Tree: {len(tips)} tips; {len(ids)} of {len(clusters)} genomes found")
        if missing:
            print(f"  NOT in the tree: {', '.join(missing)}")
        if extra:
            print(f"  tips without cluster/count data: {', '.join(extra)}")
        for k in OUTGROUP:
            if k in by_base:
                ids[k] = by_base[k]

    order = ["Frankia", "Protofrankia", "Parafrankia", "Pseudofrankia"]
    # the cluster number is written only for the middle genome of each cluster's block (tree order),
    # so that it appears once per block
    label_at = {}
    if a.tree:
        seq = [base(t) for t in tree_tips(a.tree) if base(t) in clusters]
        for c in order:
            members = [g for g in seq if clusters[g] == c]
            if members:
                idx = [seq.index(g) for g in members]
                if max(idx) - min(idx) + 1 != len(idx):
                    print(f"  note: cluster {c} is not one contiguous block in the tree; number placed at its middle genome")
                label_at[members[len(members) // 2]] = str(NUMBER[c])
    else:
        print("  no --tree given: cluster numbers are not written into the strip")
    with open("itol_clusters.txt", "w") as fh:
        fh.write("DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tCluster\nCOLOR\t#000000\n"
                 "STRIP_WIDTH\t25\nMARGIN\t5\nBORDER_WIDTH\t0\nSHOW_INTERNAL\t0\n"
                 "SHOW_STRIP_LABELS\t1\nSTRIP_LABEL_POSITION\tcenter\nSTRIP_LABEL_SIZE_FACTOR\t1\n"
                 "STRIP_LABEL_ROTATION\t0\nSTRIP_LABEL_COLOR\t#FFFFFF\nSTRIP_LABEL_OUTLINE\t0\n"
                 "LEGEND_TITLE\tCluster\n"
                 "LEGEND_SHAPES\t" + "\t".join("1" for _ in order) + "\n"
                 "LEGEND_COLORS\t" + "\t".join(COLOURS[c] for c in order) + "\n"
                 "LEGEND_LABELS\t" + "\t".join(LEGEND.get(c, c) for c in order) + "\nDATA\n")
        for g, c in clusters.items():
            if g in ids:
                fh.write(f"{ids[g]}\t{COLOURS.get(c, '#999999')}\t{label_at.get(g, '')}\n")

    vmax = max((c for c, _ in counts.values()), default=1)
    step = 100 if vmax > 300 else 50
    scale = "\t".join(str(v) for v in range(step, vmax + 1, step))
    with open("itol_hgt_bars.txt", "w") as fh:
        fh.write("DATASET_MULTIBAR\nSEPARATOR TAB\nDATASET_LABEL\tHGT per genome\nCOLOR\t#E66101\n"
                 f"FIELD_COLORS\t{FOREIGN}\t{OTHER}\n"
                 "FIELD_LABELS\tForeign HGT genes\tOther AI-positive candidates\n"
                 "LEGEND_TITLE\tGenes per genome\nLEGEND_SHAPES\t1\t1\n"
                 f"LEGEND_COLORS\t{FOREIGN}\t{OTHER}\n"
                 "LEGEND_LABELS\tForeign HGT genes\tOther AI-positive candidates\n"
                 f"ALIGN_FIELDS\t0\nWIDTH\t{a.bar_width}\nMARGIN\t10\nBAR_SHIFT\t0\n"
                 f"DATASET_SCALE\t{scale}\nDATA\n")
        n_written = 0
        for g in clusters:
            if g in ids:
                cand, hgt = counts.get(g, (0, 0))
                fh.write(f"{ids[g]}\t{hgt}\t{max(cand - hgt, 0)}\n")
                n_written += 1

    with open("itol_labels.txt", "w") as fh:
        fh.write("LABELS\nSEPARATOR TAB\nDATA\n")
        for g, tip in ids.items():
            fh.write(f"{tip}\t{names.get(g, tip)}\n")

    no_counts = sorted(g for g in clusters if g not in counts)
    print(f"Written: itol_clusters.txt, itol_hgt_bars.txt ({n_written} genomes), itol_labels.txt")
    if no_counts:
        print(f"  genomes without counts (bar = 0): {', '.join(no_counts)}")
    print(f"  largest bar: {vmax} candidates; scale lines every {step}")


if __name__ == "__main__":
    main()
