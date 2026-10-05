#!/usr/bin/env python3
"""
14_evaluate_terminal_support.py
--------------------------------
For each gene tree (.treefile), find the query (Frankia) leaf and evaluate
the support of its immediate sister clade, and whether that sister clade is
composed entirely of Frankia sequences.

Output columns:
    Protein_ID
    Terminal_Node_Support
    Terminal_Node_Supported_Above_95
    Frankia_Node

Notes:
- No rooting is performed; the tree is used exactly as printed by IQ-TREE.
- IQ-TREE unrooted trees always contain one basal multifurcation (usually a
  trifurcation). If the query happens to sit on that multifurcation, there
  is no single branch/support value covering "the rest of the tree" as one
  group, so Terminal_Node_Support is left as NA in that case.
- If a query gene has multiple matching leaves in the same tree (e.g.
  paralogs), all of them are evaluated as separate rows.
"""

import re
from pathlib import Path
import pandas as pd
from Bio import Phylo

BASE_DIR = Path("/data/kilian/stockholm_internship/paper_run/phylogeny_part")
GENOME_LIST = BASE_DIR / "complete_genomes.txt"
CLEANED_DIR = BASE_DIR / "cleaned_hgt_data"
FRANKIA_FAA_DIR = Path("/data/kilian/stockholm_internship/paper_run/database/frankia_faas")
OUT_CSV = BASE_DIR / "gene_tree_terminal_support.csv"

# ---------------------------------------------------------------
# 1. Build Frankia genome accession set directly from the .faa filenames
# ---------------------------------------------------------------
frankia_genomes = set()
for f in FRANKIA_FAA_DIR.glob("*.faa"):
    stem = f.stem  # filename without .faa, e.g. GCF_900634765.1
    frankia_genomes.add(stem)
    frankia_genomes.add(re.sub(r"\.\d+$", "", stem))  # also without version suffix

if not frankia_genomes:
    print(f"\u274c No .faa files found in {FRANKIA_FAA_DIR} \u2014 check the path.")
    raise SystemExit(1)

print(f"Loaded {len(frankia_genomes)} Frankia genome accessions from {FRANKIA_FAA_DIR}")

if GENOME_LIST.exists():
    with open(GENOME_LIST) as fh:
        genomes_to_scan = {line.strip() for line in fh if line.strip()}
else:
    genomes_to_scan = {p.name for p in CLEANED_DIR.iterdir() if p.is_dir()}


def genome_of(leaf_name: str) -> str:
    """Extract the genome/accession prefix from a leaf label (before | or __)."""
    return re.split(r"\||__", leaf_name)[0]


def is_frankia(leaf_name: str) -> bool:
    prefix = genome_of(leaf_name)
    prefix_base = re.sub(r"\.\d+$", "", prefix)
    return prefix in frankia_genomes or prefix_base in frankia_genomes


def get_support(node):
    """Numeric support for an internal node, or None if undefined."""
    if node.confidence is not None:
        return float(node.confidence)
    if node.name:
        name = node.name.strip()
        # IQ-TREE writes "SH-aLRT/UFBoot" (e.g. "95.4/88") when both -alrt and -bb are used
        val = name.split("/")[-1] if "/" in name else name
        try:
            return float(val)
        except ValueError:
            return None
    return None


# ---------------------------------------------------------------
# 2. Walk every gene tree, find the query leaf(ves), evaluate its sister clade
# ---------------------------------------------------------------
results = []

for genome in sorted(genomes_to_scan):
    tree_dir = CLEANED_DIR / genome / "Targeted_Gene_Trees"
    if not tree_dir.exists():
        continue

    for treefile_path in sorted(tree_dir.glob("*.treefile")):
        family = treefile_path.stem  # e.g. ANFHOJ_03935

        try:
            tree = Phylo.read(str(treefile_path), "newick")
        except Exception as e:
            print(f"\u26a0\ufe0f  Could not parse {treefile_path}: {e}")
            continue

        query_leaves = [
            leaf for leaf in tree.get_terminals()
            if genome in leaf.name and family in leaf.name
        ]
        if not query_leaves:
            query_leaves = [leaf for leaf in tree.get_terminals() if family in leaf.name]
        if not query_leaves:
            print(f"\u26a0\ufe0f  Query leaf not found in {treefile_path}")
            continue

        for query_leaf in query_leaves:
            path = tree.get_path(query_leaf)
            if len(path) < 2:
                print(f"\u26a0\ufe0f  {family}: tree too small to evaluate a sister clade, skipping")
                continue

            parent = path[-2]
            sister_clades = [c for c in parent.clades if c is not query_leaf]
            sister_leaves = [l for c in sister_clades for l in c.get_terminals()]

            if len(sister_clades) == 1:
                support = get_support(sister_clades[0])
            else:
                # query sits on a multifurcation -> no single defined support value
                support = None

            frankia_node = bool(sister_leaves) and all(is_frankia(l.name) for l in sister_leaves)

            results.append({
                "Protein_ID": family,
                "Terminal_Node_Support": support,
                "Terminal_Node_Supported_Above_95": (support is not None and support >= 95),
                "Frankia_Node": frankia_node,
            })

# ---------------------------------------------------------------
# 3. Save
# ---------------------------------------------------------------
df = pd.DataFrame(results)
df.to_csv(OUT_CSV, index=False)

print("\n" + "=" * 50)
print(f"\u2705 Evaluated {len(df):,} query leaves across gene trees.")
print(f"Saved to: {OUT_CSV}")
print("=" * 50)
print("\nFrankia_Node counts:")
print(df["Frankia_Node"].value_counts(dropna=False).to_string())
print("\nRows with undefined support (query on a multifurcation):")
print((df["Terminal_Node_Support"].isna()).sum())
