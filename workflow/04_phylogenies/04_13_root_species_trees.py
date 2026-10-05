#!/usr/bin/env python3
"""
root_species_trees_only.py
Roots ONLY the species trees on the fixed outgroup (GCF_000585375.1).
Gene trees do NOT need to be rooted because AleRax handles gene tree rooting via --gene-tree-rooting UNIFORM.
"""

import os
from pathlib import Path
from Bio import Phylo

BASE_DIR    = "/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part"
GENOME_LIST = os.path.join(BASE_DIR, "complete_genomes.txt")
SP_OUTGROUP = "GCF_000585375.1"

def process_species_tree(genome):
    sp_tree_path = Path(BASE_DIR) / "species_trees" / genome / "ML_Species_Tree_Fast" / f"{genome}_species_tree.treefile"
    out_path     = sp_tree_path.with_name(f"{genome}_species_tree.rooted.treefile")

    if not sp_tree_path.exists():
        print(f"  ⚠️  Species tree not found: {sp_tree_path}")
        return False

    tree = Phylo.read(str(sp_tree_path), "newick")
    terminals = [t.name for t in tree.get_terminals() if t.name]
    matches = [t for t in terminals if SP_OUTGROUP in t]

    if not matches:
        print(f"  ❌ {genome}: Outgroup '{SP_OUTGROUP}' not found in species tree.")
        return False

    tree.root_with_outgroup(matches[0])
    Phylo.write(tree, str(out_path), "newick")
    print(f"  ✅ {genome} species tree rooted → {out_path.name}")
    return True

def main():
    with open(GENOME_LIST) as f:
        genomes = [l.strip() for l in f if l.strip()]
    print(f"Rooting species trees for {len(genomes)} genomes...")
    for g in genomes:
        process_species_tree(g)

if __name__ == "__main__":
    main()
