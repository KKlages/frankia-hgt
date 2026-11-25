#!/usr/bin/env python3
"""
plot_tanglegram_clear.py

Legible tanglegram of a species tree (left) and a gene tree (right) for Suppl. Fig. S1.

Why the old figure was illegible: a full per-genome species tree and gene family have one to
three hundred tips, so labels end up at 2-3 pt and the connecting lines are hair-thin. This
script makes the comparison readable without hiding the point of the figure:
  1. the species tree is pruned to the genomes that occur in the gene tree
  2. in both trees, every clade whose tips all belong to one group (a Frankiaceae genus, or a
     donor genus) is collapsed into one triangle labelled "group (n)", except clades that
     contain a highlighted tip (e.g. the KB5 gene and its sister donor), which stay resolved
  3. the gene tree is rotated to minimise crossing lines
  4. lines are thick (default 1.2 pt, highlighted 2.6 pt), text is black on white at 10-12 pt,
     colours are colour-blind safe (Okabe-Ito) and every colour is repeated by a text label,
     as the OUP figure-accessibility guide asks

Inputs
  --species    rooted species tree (Newick), tips = genome IDs (accessions or lab names)
  --gene       rooted gene tree (Newick), tips = "<genome>|<protein>" (--sep sets the separator)
  --clusters   clusters_final_109.txt (accession, colour, cluster) for the Frankiaceae groups
  --names      genome_name_list_updated.txt (accession -> strain name), Frankiaceae labels
  --donors     global_donor_species_summary_filtered.csv (exact_donor, GCF_Accession), donor labels
  --labels     optional TSV "tip_id<TAB>display name" overriding everything else
  --highlight  comma-separated substrings of tip IDs or labels kept resolved and drawn bold,
               e.g. "IAGKLI_002397,GCF_002099325,Streptacidiphilus albus"
Output: <out>.pdf (vector) and <out>.png (600 dpi)

Usage
  python3 plot_tanglegram_clear.py --species species_tree_rooted.nwk --gene gene_tree_rooted.nwk \\
      --clusters clusters_final_109.txt --names genome_name_list_updated.txt \\
      --donors global_donor_species_summary_filtered.csv \\
      --highlight "IAGKLI_002397,GCF_002099325,Streptacidiphilus albus" --out FigS1_tanglegram
"""

import argparse
import csv
import math
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon
from Bio import Phylo

CLUSTER_COLOURS = {"Frankia": "#0072B2", "Protofrankia": "#CC79A7", "Parafrankia": "#009E73",
                   "Pseudofrankia": "#000000"}
CLUSTER_NAME = {"Frankia": "Frankia (cluster 1)", "Protofrankia": "Ca. Protofrankia/Protofrankia (cluster 2)",
                "Parafrankia": "Parafrankia (cluster 3)", "Pseudofrankia": "Pseudofrankia (cluster 4)"}
CLUSTER_SHORT = {"Frankia": "Frankia", "Protofrankia": "Ca. Protofrankia/Protofrankia",
                 "Parafrankia": "Parafrankia", "Pseudofrankia": "Pseudofrankia"}
DONOR_COLOURS = ["#E69F00", "#56B4E9", "#999933", "#8C6D31", "#767676"]   # last = all other genera
HIGHLIGHT = "#D55E00"
OTHER = "#767676"          # 4.5:1 contrast on white


def key(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


def italic(name):
    t = str(name).split()
    if not t:
        return str(name)
    if t[0] in ("Ca.", "Candidatus"):
        return "$\\it{Ca.}$ " + " ".join(t[1:])
    if not re.fullmatch(r"[A-Z][a-z]+", t[0]):
        return str(name)
    k = 2 if len(t) > 1 and re.fullmatch(r"[a-z]+", t[1]) and t[1] not in ("sp", "sp.", "bacterium") else 1
    return "$\\it{" + "\\ ".join(t[:k]) + "}$" + ("" if len(t) == k else " " + " ".join(t[k:]))


class N:
    def __init__(self, name=None, bl=0.0, conf=None):
        self.name, self.bl, self.conf, self.ch = name, bl or 0.0, conf, []
        self.n, self.span, self.collapsed, self.keys = 1, 0.0, False, set()

    def leaves(self):
        return [self] if not self.ch else [l for c in self.ch for l in c.leaves()]


def from_bio(clade):
    conf = clade.confidence
    if conf is None and clade.name and not clade.is_terminal():
        m = re.findall(r"[\d.]+", clade.name)
        conf = float(m[-1]) if m else None          # "SH-aLRT/UFBoot": take UFBoot
    node = N(clade.name if clade.is_terminal() else None, clade.branch_length, conf)
    node.ch = [from_bio(c) for c in clade.clades]
    return node


def prune(node, keep):
    """Remove leaves whose genome key is not in keep; remove unary nodes."""
    if not node.ch:
        return node if key(node.name) in keep else None
    kids = [k for k in (prune(c, keep) for c in node.ch) if k]
    if not kids:
        return None
    if len(kids) == 1:
        kids[0].bl += node.bl
        return kids[0]
    node.ch = kids
    return node


def depth_below(node):
    return 0.0 if not node.ch else max(c.bl + depth_below(c) for c in node.ch)


def collapse(node, group_of, is_kept, root=True):
    leaves = node.leaves()
    groups = {group_of(l) for l in leaves}
    if not root and node.ch and len(groups) == 1 and not any(is_kept(l) for l in leaves):
        node.n, node.span, node.collapsed = len(leaves), depth_below(node), True
        node.name, node.keys = groups.pop(), set().union(*[l.keys for l in leaves])
        node.ch = []
        return
    for c in node.ch:
        collapse(c, group_of, is_kept, root=False)


def layout(node, x0=0.0, order=None, ys=None):
    """x = distance from root; leaves get consecutive y in the given child order."""
    ys = ys if ys is not None else {"next": 0}
    node.x = x0 + node.bl
    if not node.ch:
        node.y = ys["next"]
        ys["next"] += 1
    else:
        for c in node.ch:
            layout(c, node.x, order, ys)
        node.y = (node.ch[0].y + node.ch[-1].y) / 2
    return node


def max_x(node):
    return max([node.x + (node.span if node.collapsed else 0)] + [max_x(c) for c in node.ch])


def untangle(node, target_y):
    """Order children by the mean y of the species leaves they connect to."""
    for c in node.ch:
        untangle(c, target_y)

    def mean_y(n):
        ys = [target_y[k] for l in n.leaves() for k in l.keys if k in target_y]
        return sum(ys) / len(ys) if ys else 1e9
    node.ch.sort(key=mean_y)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", required=True)
    ap.add_argument("--gene", required=True)
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--names")
    ap.add_argument("--donors")
    ap.add_argument("--labels")
    ap.add_argument("--sep", default="|")
    ap.add_argument("--highlight", default="", help="(old) tokens used for both trees")
    ap.add_argument("--highlight-genes", default="", help="gene-tree tips to highlight, e.g. IAGKLI_002397,WP_034088327")
    ap.add_argument("--highlight-genomes", default="", help="species-tree tips to highlight, e.g. GCF_002099325,GCF_000744705")
    ap.add_argument("--focus", help="show only the part of the gene tree around this gene (tip substring)")
    ap.add_argument("--levels", type=int, default=3, help="with --focus: how many nodes above the gene (default 3)")
    ap.add_argument("--full-labels", action="store_true", help="keep strain designations of donor genomes")
    ap.add_argument("--no-collapse", action="store_true")
    ap.add_argument("--font", type=float, default=10.5, help="label font size in pt at print size (default 10.5)")
    ap.add_argument("--width", type=float, default=9.0,
                    help="figure width in inches (default 9.0, a landscape page; 7.2 = portrait full width)")
    ap.add_argument("--show-protein", action="store_true", help="add the protein ID to highlighted gene labels")
    ap.add_argument("--label-ids", default="",
                    help="gene-tree tips whose protein ID is added to the label, highlighted or not "
                         "(e.g. both KB5 copies: IAGKLI_002397,IAGKLI_004167)")
    ap.add_argument("--line", type=float, default=1.2, help="tree and connection line width in pt")
    ap.add_argument("--min-support", type=float, default=70, help="show gene-tree support >= this value")
    ap.add_argument("--out", default="FigS1_tanglegram")
    a = ap.parse_args()

    # ── labels and groups ────────────────────────────────────────────────────
    cluster = {key(l.split()[0]): l.split()[-1] for l in open(a.clusters) if l.strip()}
    label = {}
    if a.names:
        for line in open(a.names):
            p = re.split(r"\t|,", line.strip(), maxsplit=1)
            if len(p) == 2:
                label[key(p[0])] = p[1].strip()
    if a.donors:
        with open(a.donors) as fh:
            for r in csv.DictReader(fh):
                if r.get("GCF_Accession") and r.get("exact_donor"):
                    label.setdefault(key(r["GCF_Accession"]), r["exact_donor"].strip())
    if a.labels:
        for line in open(a.labels):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                label[key(p[0])] = p[1]

    def genome_of(tip):
        return key(str(tip).split(a.sep)[0])

    def group_of_key(k):
        if k in cluster:
            return cluster[k]
        t = label.get(k, k).split()
        if t and t[0] in ("Candidatus", "Ca.") and len(t) > 1:
            return t[1]
        return t[0] if t else k

    tok = lambda x: [h.strip() for h in x.split(",") if h.strip()]
    hl_gene = tok(a.highlight_genes) or tok(a.highlight)
    hl_genome = tok(a.highlight_genomes) or tok(a.highlight)

    def kept(leaf):
        if getattr(leaf, "side", "S") == "G":           # gene tree: match the tip itself (protein ID)
            return any(h in str(leaf.name) for h in hl_gene)
        txt = " ".join([str(leaf.name)] + [label.get(k, "") for k in leaf.keys])
        return any(h in txt for h in hl_genome)

    # ── trees ────────────────────────────────────────────────────────────────
    gt = from_bio(Phylo.read(a.gene, "newick").root)
    st = from_bio(Phylo.read(a.species, "newick").root)
    if a.focus:                                           # keep only the gene-tree region around one gene
        path = []

        def find(n):
            if not n.ch:
                return a.focus in str(n.name)
            for c in n.ch:
                if find(c):
                    path.append(c)
                    return True
            return False
        if not find(gt):
            raise SystemExit(f"--focus {a.focus}: no matching gene-tree tip")
        path.append(gt)                                   # path: tip ... root
        sub = path[min(a.levels, len(path) - 1)]
        sub.bl = 0.0
        print(f"focus: gene-tree region {a.levels} nodes above {a.focus}: {len(sub.leaves())} of {len(gt.leaves())} genes")
        gt = sub
    for l in gt.leaves():
        l.keys = {genome_of(l.name)}
        l.side = "G"
    for l in st.leaves():
        l.keys = {key(l.name)}
    gkeys = {k for l in gt.leaves() for k in l.keys}
    skeys = {key(l.name) for l in st.leaves()}
    missing = sorted(gkeys - skeys)
    print(f"gene tree: {len(gt.leaves())} tips from {len(gkeys)} genomes; species tree: {len(skeys)} tips")
    if missing:
        print(f"  {len(missing)} gene-tree genomes not in the species tree (not connected): {', '.join(missing[:6])}")
    st = prune(st, gkeys)
    print(f"species tree pruned to {len(st.leaves())} genomes present in the gene tree")
    hits = [l.name for l in gt.leaves() + st.leaves() if kept(l)]
    print(f"highlighted tips: {', '.join(map(str, hits)) if hits else 'none (check --highlight)'}")

    if not a.no_collapse:
        collapse(st, lambda l: group_of_key(next(iter(l.keys))), kept)
        collapse(gt, lambda l: group_of_key(next(iter(l.keys))),
                 lambda l: kept(l) or any(t in str(l.name) for t in tok(a.label_ids)))   # labelled genes stay visible
    sl, gl = st.leaves(), gt.leaves()
    print(f"after collapsing: {len(sl)} species-tree leaves, {len(gl)} gene-tree leaves")

    layout(st)
    sy = {}
    for l in sl:
        for k in l.keys:
            sy[k] = l.y
    untangle(gt, sy)
    layout(gt)
    nrow = max(len(sl), len(gl))
    # centre the shorter tree vertically
    for tree, leaves in ((st, sl), (gt, gl)):
        off = (nrow - len(leaves)) / 2

        def shift(n):
            n.y += off
            for c in n.ch:
                shift(c)
        shift(tree)

    # colours per group (Frankiaceae clusters fixed, donor genera in order of size)
    groups = {}
    for l in sl + gl:
        g = group_of_key(next(iter(l.keys))) if not l.collapsed else l.name
        groups[g] = groups.get(g, 0) + l.n
    donor_groups = [g for g, _ in sorted(groups.items(), key=lambda kv: -kv[1]) if g not in CLUSTER_COLOURS]
    colour = dict(CLUSTER_COLOURS)
    for i, g in enumerate(donor_groups):
        colour[g] = DONOR_COLOURS[i] if i < len(DONOR_COLOURS) - 1 else OTHER

    def leaf_group(l):
        return l.name if l.collapsed else group_of_key(next(iter(l.keys)))

    def leaf_label(l):
        if l.collapsed:
            g = l.name
            return f"{italic(CLUSTER_SHORT.get(g, g))}, n = {l.n}"
        k = next(iter(l.keys))
        name = label.get(k, k)
        if not a.full_labels and k not in cluster and not kept(l):
            t = name.split()
            name = " ".join(t[:2]) if len(t) > 1 and (t[1][0].islower() or t[1] == "sp.") else t[0]
        prot = str(l.name).split(a.sep)[1] if a.sep in str(l.name) else ""
        show_id = prot and ((a.show_protein and kept(l)) or any(t in str(l.name) for t in tok(a.label_ids)))
        return italic(name) + (f"  {prot}" if show_id else "")

    # ── draw (font shrinks if the labels would leave too little room for the lines) ──
    def render(fs):
        row_in = fs / 72 * 1.9
        fig_h = max(3.0, nrow * row_in + 1.4)
        fig, ax = plt.subplots(figsize=(a.width, fig_h))
        ax.set_xlim(0, 1)
        ax.set_ylim(nrow + 0.9, -1.6)
        ax.axis("off")
        plt.rcParams["font.family"] = "sans-serif"

        W_TREE, W_LAB = 0.14, 0.17
        L_TIP, R_TIP = W_TREE, 1 - W_TREE
        L_LINE, R_LINE = L_TIP + W_LAB + 0.01, R_TIP - W_LAB - 0.01

        def draw(tree, side):
            sc = W_TREE * 0.97 / max(max_x(tree), 1e-9)
            X = (lambda x: x * sc) if side == "L" else (lambda x: 1 - x * sc)

            def rec(n, parent_x):
                ax.plot([X(parent_x), X(n.x)], [n.y, n.y], color="black", lw=a.line, solid_capstyle="butt")
                if n.ch:
                    ax.plot([X(n.x)] * 2, [n.ch[0].y, n.ch[-1].y], color="black", lw=a.line)
                    if side == "R" and n.conf is not None and n.conf >= a.min_support and n is not tree:
                        ax.text(X(n.x) + 0.004, n.y - 0.18, f"{n.conf:.0f}", fontsize=fs - 2.5, ha="left", va="bottom")
                    for c in n.ch:
                        rec(c, n.x)
                elif n.collapsed:
                    x0, x1 = X(n.x), X(n.x + n.span)
                    ax.add_patch(Polygon([(x0, n.y), (x1, n.y - 0.38), (x1, n.y + 0.38)], closed=True,
                                         facecolor=colour.get(n.name, OTHER), alpha=0.55, edgecolor="black", lw=a.line * 0.6))
            rec(tree, tree.x - tree.bl)
            # scale bar
            unit = 10 ** math.floor(math.log10(max_x(tree) / 3 or 1e-3))
            x0 = 0.01 if side == "L" else 1 - 0.01 - unit * sc
            ax.plot([x0, x0 + unit * sc], [nrow + 0.25] * 2, color="black", lw=a.line)
            ax.text(x0 + unit * sc / 2, nrow + 0.75, f"{unit:g} substitutions/site", ha="center", va="bottom",
                    fontsize=fs - 1.5)
            return X

        draw(st, "L")
        draw(gt, "R")
        for l in sl:
            tip_x = (l.x + (l.span if l.collapsed else 0)) * W_TREE * 0.97 / max(max_x(st), 1e-9)
            ax.text(L_TIP + 0.008, l.y, leaf_label(l), ha="left", va="center", fontsize=fs,
                    fontweight="bold" if kept(l) else "normal")
            ax.plot([tip_x, L_TIP + 0.004], [l.y] * 2, color="#BBBBBB", lw=0.6, ls=":")
        for l in gl:
            tip_x = 1 - (l.x + (l.span if l.collapsed else 0)) * W_TREE * 0.97 / max(max_x(gt), 1e-9)
            ax.text(R_TIP - 0.008, l.y, leaf_label(l), ha="right", va="center", fontsize=fs,
                    fontweight="bold" if kept(l) else "normal")
            ax.plot([R_TIP - 0.004, tip_x], [l.y] * 2, color="#BBBBBB", lw=0.6, ls=":")

        # connections start and end where the labels actually end (measured after drawing)
        fig.canvas.draw()
        inv = ax.transData.inverted()
        left_end = max(inv.transform((t.get_window_extent().x1, 0))[0] for t in ax.texts if t.get_ha() == "left"
                       and t.get_position()[0] < 0.5 and t.get_position()[1] >= -0.5)
        right_start = min(inv.transform((t.get_window_extent().x0, 0))[0] for t in ax.texts if t.get_ha() == "right"
                          and t.get_position()[0] > 0.5)
        L_LINE, R_LINE = left_end + 0.012, right_start - 0.012
        for g in gl:
            for s in sl:
                if g.keys & s.keys:
                    both = kept(g) and kept(s)
                    ax.plot([L_LINE, R_LINE], [s.y, g.y], lw=a.line * (2.2 if both else 1.0),
                            color=HIGHLIGHT if both else colour.get(leaf_group(g), OTHER),
                            alpha=1.0 if both else 0.85, zorder=3 if both else 2)
        ax.text(W_TREE / 2, -1.2, "Species tree", ha="center", fontsize=fs + 1, fontweight="bold")
        ax.text(1 - W_TREE / 2, -1.2, "Gene tree", ha="center", fontsize=fs + 1, fontweight="bold")

        present = [g for g in CLUSTER_COLOURS if g in groups] + [g for g in donor_groups if colour[g] != OTHER]
        handles = [Patch(facecolor=colour.get(g, OTHER), alpha=0.7, edgecolor="black",
                         label=italic(CLUSTER_NAME.get(g, g))) for g in present]
        if any(colour[g] == OTHER for g in donor_groups):
            handles.append(Patch(facecolor=OTHER, alpha=0.7, edgecolor="black", label="other genera"))
        handles.append(Line2D([0], [0], color=HIGHLIGHT, lw=a.line * 2.2, label="highlighted transfer"))
        ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=3, frameon=False,
                  fontsize=fs - 1, handlelength=1.4, columnspacing=1.2)

        return fig, R_LINE - L_LINE

    fs = a.font
    for attempt in range(6):
        fig, gap = render(fs)
        if gap >= 0.14 or fs <= 6.5:
            break
        plt.close(fig)
        fs = max(6.5, fs * 0.9)
        print(f"  labels too wide for {a.width} in: font reduced to {fs:.1f} pt")
    if gap < 0.14:
        print("WARNING: labels still leave little room for the lines; use --focus or a larger --width")
    for ext, kw in (("pdf", {}), ("png", {"dpi": 600})):
        fig.savefig(f"{a.out}.{ext}", bbox_inches="tight", **kw)
    print(f"Written: {a.out}.pdf / .png ({a.width:.1f} in wide, labels {fs:.1f} pt)")


if __name__ == "__main__":
    main()
