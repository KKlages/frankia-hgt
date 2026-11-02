#!/usr/bin/env python3
"""
plot_tanglegram.py
------------------
Generates a publication-ready tanglegram aligning a species tree (left)
with a gene tree (right).

- Cladogram mode: branch lengths are ignored so all tips align evenly.
- Selective highlight in RED: ONLY Frankia casuarinae KB5 and Streptacidiphilus albus NPDC005438.
- All other Frankia casuarinae strains are colored standard Frankia Amber (#C17B2F).
- Leaves matched using NCBI accessions resolved from mapping files.
- Bézier curves connect matched leaves across the central gap.
- Outputs: high-res PNG (300 DPI), PDF, and SVG.
"""

import os
import sys
import re
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")  # Headless mode for cluster
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch
from matplotlib.path import Path
from collections import defaultdict
from Bio import Phylo

# ── GLOBAL FONT SETTINGS ──────────────────────────────────────────────────────
plt.rcParams.update({
    "font.family":      "DejaVu Sans",
    "pdf.fonttype":     42,   # Embed fonts as TrueType in PDF (journal requirement)
    "ps.fonttype":      42,
    "figure.dpi":       150,
    "axes.linewidth":   0.6,
})

# --- CONFIGURATION ---
SPECIES_TREE_FILE = "species_tree_rooted.nwk"
GENE_TREE_FILE    = "gene_tree_rooted.nwk"
TAX_CSV           = "/data/kilian/stockholm_internship/paper_run/results/all_frankia_with_taxid.csv"
LINEAGE_CSV       = "/data/kilian/stockholm_internship/paper_run/results/assembly_taxonomy_lineage.csv"

OUTPUT_PNG = "tanglegram.png"
OUTPUT_PDF = "tanglegram.pdf"
OUTPUT_SVG = "tanglegram.svg"

# Cladogram mode (ignoring branch lengths)
IGNORE_BRANCH_LENGTHS = True

# Color Scheme
COL_FRANKIA     = "#C17B2F"  # Warm Amber
COL_NON_FRANKIA = "#7B9DB4"  # Muted Slate Blue
COL_MIXED       = "#BDC3C7"  # Muted Grey
COL_HIGHLIGHT   = "#D62728"  # Vivid Red for KB5 & NPDC005438


# ── 1. LOAD TAXONOMY MAPPINGS ─────────────────────────────────────────────────
print("Loading taxonomic mappings...")
if not os.path.exists(TAX_CSV) or not os.path.exists(LINEAGE_CSV):
    sys.exit(f"❌ Error: Mapping files '{TAX_CSV}' or '{LINEAGE_CSV}' not found.")

frankia_df = pd.read_csv(TAX_CSV)
lineage_df = pd.read_csv(LINEAGE_CSV)

# Map GCF/Strains for Frankia
frankia_map = {}
for _, row in frankia_df.iterrows():
    genome  = str(row.iloc[0]).strip()
    species = str(row.iloc[1]).strip()
    strain  = str(row.iloc[2]).strip()

    if strain in ["nan", "None", "", "NaN"] or strain in species:
        display_name = species
    else:
        display_name = f"{species} {strain}"

    data = {
        'accession':    genome,
        'species_name': display_name,
        'strain':       strain if strain not in ["nan", "None", "NaN"] else "",
        'is_frankia':   True
    }
    frankia_map[genome] = data
    if strain and strain != "nan":
        frankia_map[strain] = data

# Map GCA for non-Frankia
non_frankia_map = {}
for _, row in lineage_df.iterrows():
    acc      = str(row['Assembly_Accession']).strip()
    sci_name = str(row['Scientific_Name']).strip()

    non_frankia_map[acc] = {
        'accession':    acc,
        'species_name': sci_name,
        'strain':       '',
        'is_frankia':   False
    }

def get_base_id(accession_str):
    """Parses 'GCA_002057455.1' -> '002057455'"""
    parts = str(accession_str).strip().split("_")
    if len(parts) > 1:
        return parts[1].split(".")[0]
    return accession_str.split(".")[0]

def check_highlight(label, meta=None):
    """
    Identifies ONLY:
      - Frankia casuarinae KB5 (specifically strain KB5)
      - Streptacidiphilus albus NPDC005438 (specifically strain NPDC005438)
    """
    tokens = [str(label)]
    if meta:
        tokens.extend([
            str(meta.get('accession', '')),
            str(meta.get('species_name', '')),
            str(meta.get('strain', ''))
        ])
    combined = " ".join(tokens)

    # Require distinct strain token match so other F. casuarinae strains are excluded
    is_kb5 = bool(re.search(r'(?i)(?:^|[\s_|\-.,/])kb5(?:$|[\s_|\-.,/])', combined))
    is_npdc005438 = bool(re.search(r'(?i)(?:^|[\s_|\-.,/])npdc005438(?:$|[\s_|\-.,/])', combined))

    # Also check normalized raw string in case delimiters are missing
    norm = combined.lower().replace("_", "").replace(" ", "").replace("-", "")
    if "kb5" in norm and ("frankia" in norm or "casuarinae" in norm):
        is_kb5 = True
    if "npdc005438" in norm and ("streptacidiphilus" in norm or "albus" in norm):
        is_npdc005438 = True

    if is_kb5:
        return "kb5"
    if is_npdc005438:
        return "npdc005438"
    return None

def resolve_tip(label):
    """Resolves a tree tip label to accession, display name, group, and highlight state."""
    clean_label = str(label).strip()
    base_id = clean_label.split('|')[0] if '|' in clean_label else clean_label

    res = None
    if base_id in frankia_map:
        res = dict(frankia_map[base_id])
    elif base_id in non_frankia_map:
        res = dict(non_frankia_map[base_id])
    else:
        # Fuzzy versionless matching
        base_id_no_ver = get_base_id(base_id)
        for k, v in frankia_map.items():
            if get_base_id(k) == base_id_no_ver:
                res = dict(v)
                break
        if res is None:
            for k, v in non_frankia_map.items():
                if get_base_id(k) == base_id_no_ver:
                    res = dict(v)
                    break

    if res is None:
        res = {
            'accession':    base_id,
            'species_name': base_id,
            'strain':       '',
            'is_frankia':   False
        }

    hl_target = check_highlight(clean_label, res)
    res['highlight_target'] = hl_target
    res['is_highlight']     = hl_target is not None
    return res

def format_scientific_name(name):
    """Applies correct italicization using LaTeX mathtext."""
    s = str(name).strip()
    # Normalize concatenated genus-species epithets (e.g., Frankiacasuarinae -> Frankia casuarinae)
    for prefix in ["Frankia", "Streptacidiphilus"]:
        if s.lower().startswith(prefix.lower()) and len(s) > len(prefix):
            remainder = s[len(prefix):]
            if remainder and remainder[0].isalpha() and remainder[0].islower():
                s = prefix + " " + remainder

    parts = s.split()
    if not parts or len(parts) == 1:
        return s
    genus, species = parts[0], parts[1]
    if species.lower() in ["sp.", "spp.", "sp", "spp"]:
        return f"$\\mathit{{{genus}}}$ " + " ".join(parts[1:])
    else:
        rest = " ".join(parts[2:])
        return (
            f"$\\mathit{{{genus}\\ {species}}}$ {rest}"
            if rest
            else f"$\\mathit{{{genus}\\ {species}}}$"
        )


# ── 2. PRE-COMPUTE BRANCH COLOR STATUS ────────────────────────────────────────
def precompute_color_status(tree):
    """
    Computes branch colors bottom-up:
    - Only KB5 and NPDC005438 terminal branches (and duplicate clades of them) are 'highlight' (RED).
    - Ancestral branches containing other Frankia remain 'frankia' (Amber).
    """
    status_cache = {}

    def _compute(clade):
        if clade.is_terminal():
            res = resolve_tip(clade.name)
            hl_group = res['highlight_target']
            tx_group = 'frankia' if res['is_frankia'] else 'non_frankia'

            status = 'highlight' if hl_group else tx_group
            status_cache[id(clade)] = status
            return hl_group, tx_group
        else:
            hl_children = set()
            tx_children = set()
            for child in clade.clades:
                c_hl, c_tx = _compute(child)
                hl_children.add(c_hl)
                tx_children.add(c_tx)

            tx_status = tx_children.pop() if len(tx_children) == 1 else 'mixed'

            # Clade is highlight only if ALL descendants belong exclusively to KB5 or NPDC005438
            if len(hl_children) == 1 and list(hl_children)[0] is not None:
                hl_status = list(hl_children)[0]
                status = 'highlight'
            else:
                hl_status = None
                status = tx_status

            status_cache[id(clade)] = status
            return hl_status, tx_status

    _compute(tree.root)
    return status_cache


# ── 3. TREE LAYOUT CALCULATOR (CLADOGRAM SUPPORT) ──────────────────────────────
def layout_tree(tree, x_min, x_max, direction="right", ignore_branch_lengths=IGNORE_BRANCH_LENGTHS):
    """Computes tree coordinates, scaling Y to [0, 1] and aligning tips evenly."""
    if ignore_branch_lengths:
        # Cladogram layout: compute depths by node height so all terminal tips line up at boundary
        heights = {}
        def calc_height(clade):
            if clade.is_terminal():
                heights[clade] = 0
            else:
                heights[clade] = max(calc_height(c) for c in clade.clades) + 1
            return heights[clade]

        calc_height(tree.root)
        max_h = heights[tree.root] if heights[tree.root] > 0 else 1.0
        depths = {clade: (max_h - h) for clade, h in heights.items()}
        max_depth = max_h
    else:
        # Phylogram layout: use branch lengths from tree
        depths = tree.depths()
        has_branch_lengths = any(
            clade.branch_length is not None for clade in tree.find_clades()
        )
        if not has_branch_lengths:
            for clade in tree.find_clades():
                if clade != tree.root:
                    clade.branch_length = 1.0
            depths = tree.depths()
        max_depth = max(depths.values()) if depths else 1.0

    # Scale X coordinates
    width = x_max - x_min
    scaled_x = {}
    for clade, depth in depths.items():
        fraction = depth / max_depth
        scaled_x[clade] = (
            x_min + fraction * width
            if direction == "right"
            else x_max - fraction * width
        )

    # Scale Y coordinates to [0.0, 1.0]
    terminals = tree.get_terminals()
    n_tips    = len(terminals)
    y_scale   = 1.0 / (n_tips - 1) if n_tips > 1 else 1.0
    tip_y     = {tip: i * y_scale for i, tip in enumerate(terminals)}

    node_y = {}
    def calculate_y(clade):
        if clade.is_terminal():
            node_y[clade] = tip_y[clade]
        else:
            child_ys = [calculate_y(child) for child in clade.clades]
            node_y[clade] = sum(child_ys) / len(child_ys)
        return node_y[clade]

    calculate_y(tree.root)
    return scaled_x, node_y, tip_y


# ── 4. TREE DRAWING FUNCTION ──────────────────────────────────────────────────
def draw_tree_branches(ax, clade, scaled_x, node_y, status_cache,
                       parent_clade=None, lw=1.5):
    """Draws vertical and horizontal branches recursively."""
    x_curr = scaled_x[clade]
    y_curr = node_y[clade]

    status = status_cache[id(clade)]
    color  = (
        COL_HIGHLIGHT   if status == 'highlight'   else
        COL_FRANKIA     if status == 'frankia'     else
        COL_NON_FRANKIA if status == 'non_frankia' else
        COL_MIXED
    )
    branch_width = lw * 1.35 if status == 'highlight' else lw
    branch_z     = 4 if status == 'highlight' else 2

    if parent_clade is not None:
        x_parent = scaled_x[parent_clade]
        ax.plot([x_parent, x_curr], [y_curr, y_curr],
                color=color, linewidth=branch_width, zorder=branch_z, solid_capstyle='round')

    if not clade.is_terminal():
        child_ys = [node_y[child] for child in clade.clades]
        ax.plot([x_curr, x_curr], [min(child_ys), max(child_ys)],
                color=color, linewidth=branch_width, zorder=branch_z, solid_capstyle='round')
        for child in clade.clades:
            draw_tree_branches(ax, child, scaled_x, node_y, status_cache,
                               clade, lw=lw)


# ── 5. BÉZIER CONNECTOR ───────────────────────────────────────────────────────
def draw_bezier_connector(ax, x_left, y_left, x_right, y_right,
                          color, alpha=0.40, lw=0.8, zorder=1):
    """Draws a smooth cubic Bézier curve between matched tips."""
    cx1 = x_left  + (x_right - x_left) / 3
    cx2 = x_right - (x_right - x_left) / 3

    verts = [
        (x_left,  y_left),
        (cx1,     y_left),
        (cx2,     y_right),
        (x_right, y_right),
    ]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]

    path  = Path(verts, codes)
    patch = PathPatch(path, facecolor='none', edgecolor=color,
                      linewidth=lw, alpha=alpha, zorder=zorder)
    ax.add_patch(patch)


# ── 6. MAIN PLOTTING PIPELINE ─────────────────────────────────────────────────
def main():
    print("Loading phylogenetic trees...")
    try:
        species_tree = Phylo.read(SPECIES_TREE_FILE, "newick")
        gene_tree    = Phylo.read(GENE_TREE_FILE,    "newick")
    except Exception as e:
        sys.exit(f"❌ Error reading trees: {e}")

    # ── Derive scaling parameters from tip count ──────────────────────────────
    n_tips_spec = len(species_tree.get_terminals())
    n_tips_gene = len(gene_tree.get_terminals())
    n_tips      = max(n_tips_spec, n_tips_gene)

    fig_height   = max(16, n_tips * 0.20)
    font_size    = max(4.5, 9.0 - n_tips * 0.04)
    branch_lw    = max(0.6, 1.8 - n_tips * 0.008)
    connector_lw = max(0.4, 1.0 - n_tips * 0.004)

    print(f"  Scaling: {n_tips} tips → height={fig_height:.1f}in, "
          f"font={font_size:.2f}pt, branch_lw={branch_lw:.2f}")

    # ── Canvas ────────────────────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(22, fig_height), facecolor="white")
    ax.set_facecolor("white")
    ax.set_xlim(-0.05, 1.05)
    ax.set_ylim(-0.03, 1.05)
    ax.axis("off")

    # ── Tree layout (Cladograms aligned at boundary) ──────────────────────────
    spec_x, spec_node_y, spec_tip_y = layout_tree(
        species_tree, 0.02, 0.24, direction="right", ignore_branch_lengths=IGNORE_BRANCH_LENGTHS
    )
    gene_x, gene_node_y, gene_tip_y = layout_tree(
        gene_tree,    0.76, 0.98, direction="left",  ignore_branch_lengths=IGNORE_BRANCH_LENGTHS
    )

    # ── Pre-compute branch colors ─────────────────────────────────────────────
    spec_status = precompute_color_status(species_tree)
    gene_status = precompute_color_status(gene_tree)

    # ── Draw branches ─────────────────────────────────────────────────────────
    print("Drawing species tree branches...")
    draw_tree_branches(ax, species_tree.root, spec_x, spec_node_y,
                       spec_status, lw=branch_lw)

    print("Drawing gene tree branches...")
    draw_tree_branches(ax, gene_tree.root, gene_x, gene_node_y,
                       gene_status, lw=branch_lw)

    # ── Tip labels: Species tree (Left) ───────────────────────────────────────
    spec_tip_coords = {}
    for tip, y in spec_tip_y.items():
        res = resolve_tip(tip.name)
        key = get_base_id(res['accession'])
        spec_tip_coords[key] = (0.24, y, res)

        is_hl = res['is_highlight']
        lbl_color = COL_HIGHLIGHT if is_hl else (COL_FRANKIA if res['is_frankia'] else COL_NON_FRANKIA)

        ax.text(
            0.245, y,
            format_scientific_name(res['species_name']),
            ha='left', va='center',
            fontsize=font_size,
            color=lbl_color,
            fontweight='bold' if (res['is_frankia'] or is_hl) else 'normal',
            linespacing=1.0,
        )

    # ── Tip labels: Gene tree (Right) ─────────────────────────────────────────
    gene_tip_coords = defaultdict(list)
    for tip, y in gene_tip_y.items():
        res = resolve_tip(tip.name)
        key = get_base_id(res['accession'])
        gene_tip_coords[key].append((0.76, y, res))

        is_hl = res['is_highlight']
        lbl_color = COL_HIGHLIGHT if is_hl else (COL_FRANKIA if res['is_frankia'] else COL_NON_FRANKIA)

        ax.text(
            0.755, y,
            format_scientific_name(res['species_name']),
            ha='right', va='center',
            fontsize=font_size,
            color=lbl_color,
            fontweight='bold' if (res['is_frankia'] or is_hl) else 'normal',
            linespacing=1.0,
        )

    # ── Bézier connectors ─────────────────────────────────────────────────────
    print("Connecting matching leaves with Bézier curves...")
    matches = set(spec_tip_coords.keys()).intersection(gene_tip_coords.keys())
    n_connectors = sum(len(gene_tip_coords[acc]) for acc in matches)
    print(f"  └─ {len(matches)} matched genomes → {n_connectors} connectors.")

    for acc in matches:
        _, y_left, meta = spec_tip_coords[acc]
        gene_copies = gene_tip_coords[acc]

        is_hl = meta['is_highlight'] or any(g_meta['is_highlight'] for (_, _, g_meta) in gene_copies)

        if is_hl:
            color = COL_HIGHLIGHT
            alpha = 0.90
            c_lw  = connector_lw * 1.6
            z_ord = 5
        else:
            color = COL_FRANKIA if meta['is_frankia'] else COL_NON_FRANKIA
            alpha = max(0.15, 0.38 / (len(gene_copies) ** 0.5))
            c_lw  = connector_lw
            z_ord = 1

        for (_, y_right, _) in gene_copies:
            draw_bezier_connector(
                ax,
                x_left=0.42, y_left=y_left,
                x_right=0.58, y_right=y_right,
                color=color,
                alpha=alpha,
                lw=c_lw,
                zorder=z_ord,
            )

    # ── Titles ────────────────────────────────────────────────────────────────
    ax.text(0.13, 1.025, "Species Tree",
            fontsize=13, fontweight="bold", ha="center", color="#2C2C2C",
            transform=ax.transData)
    ax.text(0.87, 1.025, "Gene Tree",
            fontsize=13, fontweight="bold", ha="center", color="#2C2C2C",
            transform=ax.transData)

    # ── Legend ────────────────────────────────────────────────────────────────
    legend_elements = [
        Line2D([0], [0], color=COL_FRANKIA,     lw=2.5,
               label="Frankia genomes / branches"),
        Line2D([0], [0], color=COL_NON_FRANKIA, lw=2.5,
               label="Non-Frankia outgroups"),
        Line2D([0], [0], color=COL_MIXED,       lw=2.0,
               label="Mixed ancestral lineages"),
        Line2D([0], [0], color=COL_HIGHLIGHT,   lw=2.5,
               label=r"Highlighted ($\it{F.\ casuarinae}$ KB5 & $\it{S.\ albus}$ NPDC005438)"),
    ]
    ax.legend(
        handles=legend_elements,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.035),
        ncol=4,
        frameon=False,
        fontsize=9.5,
        handlelength=2.2,
        columnspacing=1.8,
    )

    # ── Save ──────────────────────────────────────────────────────────────────
    print("Saving high-resolution tanglegram...")
    plt.tight_layout(pad=0.8)
    plt.savefig(OUTPUT_PNG, dpi=300, bbox_inches="tight")
    plt.savefig(OUTPUT_PDF,           bbox_inches="tight")
    plt.savefig(OUTPUT_SVG, format="svg", bbox_inches="tight")
    plt.close()
    print(
        f"✅ Success! Saved:\n"
        f"  - {OUTPUT_PNG}\n"
        f"  - {OUTPUT_PDF}\n"
        f"  - {OUTPUT_SVG}"
    )


if __name__ == "__main__":
    main()
