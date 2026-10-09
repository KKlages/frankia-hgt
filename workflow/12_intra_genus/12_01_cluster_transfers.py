#!/usr/bin/env python3
"""
plot_cluster_transfer_network.py
----------------------------------
Visualizes HGT flow between Frankia lineage clusters (as defined in
clusters.txt), aggregating donor -> recipient gene counts at the cluster
level, including self-loops (within-cluster transfers).

Inputs:
  - CLUSTERS_FILE  : clusters.txt (genome_id, hex_color, cluster_name)
  - TRANSFERS_FILE : frankia_internal_transfers.csv (Donor, Genome columns)

Outputs:
  - cluster_transfer_matrix.csv   (donor x recipient count matrix)
  - cluster_transfer_edges.csv    (long-format edge list, for audit)
  - cluster_transfer_network.png/.pdf  (directed network diagram)
  - cluster_transfer_heatmap.png/.pdf  (companion heatmap)
"""

import os
import re
import sys
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle
import networkx as nx

# --- CONFIGURATION ---
CLUSTERS_FILE   = "/data/kilian/stockholm_internship/paper_run/phylogeny_part/clusters_final_109.txt"
TRANSFERS_FILE  = "/data/kilian/stockholm_internship/paper_run/phylogeny_part/category_tables/frankia_internal_transfers.csv"

OUT_MATRIX_CSV  = "cluster_transfer_matrix.csv"
OUT_EDGES_CSV   = "cluster_transfer_edges.csv"
OUT_NET_PNG     = "cluster_transfer_network.png"
OUT_NET_PDF     = "cluster_transfer_network.pdf"
OUT_HEAT_PNG    = "cluster_transfer_heatmap.png"
OUT_HEAT_PDF    = "cluster_transfer_heatmap.pdf"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "pdf.fonttype": 42,
    "figure.dpi": 150,
})

GCF_PATTERN = re.compile(r"GCF_\d+\.\d+")


def base_id(g):
    """Strip accession version and trailing underscores for fuzzy matching."""
    return str(g).strip().rstrip("_").split(".")[0]


def load_clusters(path):
    genome_to_cluster = {}
    genome_to_cluster_base = {}
    cluster_to_color = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 3:
                print(f"  ⚠️  Skipping malformed clusters.txt line: {line!r}")
                continue
            genome_id, color = parts[0], parts[1]
            cluster = " ".join(parts[2:])
            genome_to_cluster[genome_id] = cluster
            genome_to_cluster_base[base_id(genome_id)] = cluster
            if cluster in cluster_to_color and cluster_to_color[cluster] != color:
                print(f"  ⚠️  Cluster '{cluster}' has inconsistent colors "
                      f"({cluster_to_color[cluster]} vs {color}) — keeping first seen.")
            else:
                cluster_to_color.setdefault(cluster, color)
    return genome_to_cluster, genome_to_cluster_base, cluster_to_color


def resolve_recipient(genome_id, g2c, g2c_base):
    if genome_id in g2c:
        return g2c[genome_id]
    return g2c_base.get(base_id(genome_id))


def resolve_donor(donor_str, g2c, g2c_base, known_ids_sorted):
    """Returns (cluster_or_None, status) where status in {'exact','gcf','substring','mixed','unresolved'}."""
    if pd.isna(donor_str) or str(donor_str).strip() == "":
        return None, "empty"

    donor_str = str(donor_str).strip()

    # 1. Exact match
    if donor_str in g2c:
        return g2c[donor_str], "exact"
    if base_id(donor_str) in g2c_base:
        return g2c_base[base_id(donor_str)], "exact"

    matched_clusters = set()

    # 2. Embedded GCF accessions
    for acc in GCF_PATTERN.findall(donor_str):
        cl = g2c.get(acc) or g2c_base.get(base_id(acc))
        if cl:
            matched_clusters.add(cl)

    # 3. Substring match against known non-GCF genome IDs (longest first,
    #    underscore/start/end-bounded to reduce false positives)
    if not matched_clusters:
        for gid in known_ids_sorted:
            if GCF_PATTERN.match(gid):
                continue  # already handled above
            pattern = r"(?<![A-Za-z0-9])" + re.escape(gid) + r"(?![A-Za-z0-9])"
            if re.search(pattern, donor_str, flags=re.IGNORECASE):
                matched_clusters.add(g2c[gid])

    if len(matched_clusters) == 1:
        return matched_clusters.pop(), "substring"
    elif len(matched_clusters) > 1:
        return "+".join(sorted(matched_clusters)), "mixed"
    else:
        return None, "unresolved"


def main():
    print(f"Loading clusters from {CLUSTERS_FILE}...")
    if not os.path.exists(CLUSTERS_FILE):
        sys.exit(f"❌ {CLUSTERS_FILE} not found.")
    g2c, g2c_base, cluster_to_color = load_clusters(CLUSTERS_FILE)
    known_ids_sorted = sorted(g2c.keys(), key=len, reverse=True)
    print(f"  -> {len(g2c)} genomes across {len(cluster_to_color)} clusters: "
          f"{', '.join(cluster_to_color)}")

    print(f"\nLoading transfers from {TRANSFERS_FILE}...")
    if not os.path.exists(TRANSFERS_FILE):
        sys.exit(f"❌ {TRANSFERS_FILE} not found.")
    df = pd.read_csv(TRANSFERS_FILE, low_memory=False)
    print(f"  -> {len(df)} rows loaded.")

    if "Frankia_Donor" in df.columns:
        bad = df[df["Frankia_Donor"] != 1]
        if len(bad) > 0:
            print(f"  ⚠️  {len(bad)} row(s) have Frankia_Donor != 1 in a file "
                  f"expected to be pre-filtered — excluding them defensively.")
            df = df[df["Frankia_Donor"] == 1]

    # --- Resolve recipient clusters ---
    df["_Recipient_Cluster"] = df["Genome"].apply(lambda g: resolve_recipient(g, g2c, g2c_base))
    unmapped_recipients = df[df["_Recipient_Cluster"].isna()]
    if len(unmapped_recipients) > 0:
        print(f"\n⚠️  {len(unmapped_recipients)} row(s) have a recipient genome "
              f"not found in clusters.txt — excluded from the network:")
        for g in sorted(unmapped_recipients["Genome"].unique()):
            print(f"    {g}")

    # --- Resolve donor clusters ---
    donor_results = df["Donor"].apply(lambda d: resolve_donor(d, g2c, g2c_base, known_ids_sorted))
    df["_Donor_Cluster"] = [r[0] for r in donor_results]
    df["_Donor_Status"]  = [r[1] for r in donor_results]

    print(f"\nDonor resolution breakdown:")
    print(df["_Donor_Status"].value_counts().to_string())

    unresolved = df[df["_Donor_Status"] == "unresolved"]
    if len(unresolved) > 0:
        print(f"\n⚠️  {len(unresolved)} row(s) had an UNRESOLVED donor (sample, up to 10):")
        print(unresolved[["Genome", "Protein", "Donor"]].head(10).to_string(index=False))

    mixed = df[df["_Donor_Status"] == "mixed"]
    if len(mixed) > 0:
        print(f"\n⚠️  {len(mixed)} row(s) had a donor spanning MULTIPLE clusters (sample, up to 10):")
        print(mixed[["Genome", "Protein", "Donor", "_Donor_Cluster"]].head(10).to_string(index=False))

    # --- Build edge list: only rows with a single resolved donor cluster AND resolved recipient ---
    usable = df[
        df["_Donor_Cluster"].notna()
        & (df["_Donor_Status"] != "mixed")
        & df["_Recipient_Cluster"].notna()
    ]
    print(f"\n✅ {len(usable)} of {len(df)} rows usable for the cluster network "
          f"({len(df) - len(usable)} excluded: unresolved donor, mixed donor, or unmapped recipient).")

    edge_counts = defaultdict(int)
    for _, row in usable.iterrows():
        edge_counts[(row["_Donor_Cluster"], row["_Recipient_Cluster"])] += 1

    clusters = sorted(cluster_to_color.keys())
    matrix = pd.DataFrame(0, index=clusters, columns=clusters)
    for (donor, recip), count in edge_counts.items():
        if donor in matrix.index and recip in matrix.columns:
            matrix.loc[donor, recip] = count

    matrix.to_csv(OUT_MATRIX_CSV)
    print(f"\n✅ Cluster transfer matrix saved to: {OUT_MATRIX_CSV}")
    print(matrix.to_string())

    edge_df = pd.DataFrame(
        [{"Donor_Cluster": d, "Recipient_Cluster": r, "Count": c} for (d, r), c in edge_counts.items()]
    ).sort_values("Count", ascending=False)
    edge_df.to_csv(OUT_EDGES_CSV, index=False)
    print(f"✅ Edge list saved to: {OUT_EDGES_CSV}")

    # ── NETWORK DIAGRAM ──────────────────────────────────────────────────────
    G = nx.DiGraph()
    for c in clusters:
        G.add_node(c)
    for (donor, recip), count in edge_counts.items():
        if donor != recip:
            G.add_edge(donor, recip, weight=count)

    pos = nx.circular_layout(G)
    fig, ax = plt.subplots(figsize=(10, 10), facecolor="white")
    ax.set_facecolor("white")

    node_colors = [cluster_to_color.get(c, "#999999") for c in G.nodes()]
    node_sizes = [2200 + 40 * sum(v for (d, r), v in edge_counts.items() if d == c or r == c)
                  for c in G.nodes()]

    nx.draw_networkx_nodes(G, pos, node_color=node_colors, node_size=node_sizes,
                            edgecolors="#333333", linewidths=1.2, ax=ax)
    nx.draw_networkx_labels(G, pos, font_size=11, font_weight="bold", ax=ax)

    max_w = max([d["weight"] for _, _, d in G.edges(data=True)], default=1)
    for u, v, d in G.edges(data=True):
        w = d["weight"]
        reciprocal = (v, u) in G.edges()
        rad_mag = 0.15 if not reciprocal else 0.25
        # Deterministic sign so A->B and B->A always bow to opposite,
        # predictable sides (rather than depending on edge iteration order).
        rad = rad_mag if u < v else -rad_mag

        arrow = FancyArrowPatch(
            pos[u], pos[v],
            connectionstyle=f"arc3,rad={rad}",
            arrowstyle="-|>", mutation_scale=24,          # bigger arrowhead for visible direction
            linewidth=1 + 4 * (w / max_w),
            color=cluster_to_color.get(u, "#555555"),      # arrow color = DONOR (source) cluster
            alpha=0.85, zorder=1,
            shrinkA=22, shrinkB=24,
        )
        ax.add_patch(arrow)

        # Label placed on the ACTUAL curve midpoint (quadratic Bezier at t=0.5),
        # not the straight-line midpoint - otherwise diametrically opposite
        # edges (e.g. top<->bottom and left<->right) all collide at the
        # layout's center regardless of which way their arcs actually bow.
        x1, y1 = pos[u]
        x2, y2 = pos[v]
        mx = (x1 + x2) / 2 + 0.5 * rad * (y2 - y1)
        my = (y1 + y2) / 2 - 0.5 * rad * (x2 - x1)
        ax.text(mx, my, str(w), fontsize=8.5, color="#222222", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white",
                          edgecolor=cluster_to_color.get(u, "#555555"), linewidth=1.0, alpha=0.9))

    # --- Self-loops ---
    for c in clusters:
        w = matrix.loc[c, c]
        if w == 0:
            continue
        x, y = pos[c]
        norm = np.hypot(x, y) or 1
        dx, dy = x / norm, y / norm
        loop_center = (x + dx * 0.22, y + dy * 0.22)
        loop_radius = 0.09 + 0.01 * min(w, 10)
        loop = Circle(loop_center, loop_radius, fill=False,
                       edgecolor=cluster_to_color.get(c, "#555555"),
                       linewidth=1 + 3 * (w / max(matrix.values.max(), 1)),
                       alpha=0.85, zorder=1)
        ax.add_patch(loop)
        ax.text(loop_center[0] + dx * loop_radius, loop_center[1] + dy * loop_radius,
                str(w), fontsize=8.5, color="#222222", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white",
                          edgecolor=cluster_to_color.get(c, "#555555"), linewidth=1.0, alpha=0.9))

    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.5, 1.5)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Intra-genus HGT flow between Frankia lineage clusters\n"
                 "(self-loops = within-cluster transfers)",
                 fontsize=14, fontweight="bold", pad=16)
    ax.text(0.5, -0.06,
            "Arrow color = donor (source) cluster  •  arrowhead = recipient (target) cluster",
            transform=ax.transAxes, ha="center", va="top",
            fontsize=9, color="#444444", style="italic")

    plt.tight_layout()
    plt.savefig(OUT_NET_PNG, dpi=300, bbox_inches="tight")
    plt.savefig(OUT_NET_PDF, bbox_inches="tight")
    print(f"\n✅ Network diagram saved: {OUT_NET_PNG} | {OUT_NET_PDF}")
    plt.close()

    # ── HEATMAP (companion view) ────────────────────────────────────────────
    fig2, ax2 = plt.subplots(figsize=(7, 6), facecolor="white")
    im = ax2.imshow(matrix.values, cmap="YlOrRd")

    # Display labels only: the data keeps the cluster names from clusters.txt
    DISPLAY = {"Frankia": "Frankia s.str."}
    display_labels = [DISPLAY.get(c, c) for c in clusters]

    ax2.set_xticks(range(len(clusters)))
    ax2.set_yticks(range(len(clusters)))
    ax2.set_xticklabels(display_labels, rotation=45, ha="right")
    ax2.set_yticklabels(display_labels)
    ax2.set_xlabel("Recipient cluster")
    ax2.set_ylabel("Donor cluster")
    for i in range(len(clusters)):
        for j in range(len(clusters)):
            val = matrix.values[i, j]
            ax2.text(j, i, str(val), ha="center", va="center",
                     color="white" if val > matrix.values.max() / 2 else "black",
                     fontsize=10)
    plt.colorbar(im, ax=ax2, label="Gene count")
    plt.tight_layout()
    plt.savefig(OUT_HEAT_PNG, dpi=300, bbox_inches="tight")
    plt.savefig(OUT_HEAT_PDF, bbox_inches="tight")
    print(f"✅ Heatmap saved: {OUT_HEAT_PNG} | {OUT_HEAT_PDF}")


if __name__ == "__main__":
    main()
