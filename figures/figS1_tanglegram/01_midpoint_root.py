#!/usr/bin/env python3
"""
midpoint_root_trees.py
-----------------------
Loads your species tree and gene tree, reroots them at their calculated 
midpoints, and saves the newly rooted trees as standard Newick files.
"""

import sys
import os
from Bio import Phylo

# --- FILE CONFIGURATION ---
SPECIES_TREE_IN = "GCF_002099325.1_species_tree.rooted.treefile"
GENE_TREE_IN    = "IAGKLI_002397.treefile"

SPECIES_TREE_OUT = "species_tree_rooted.nwk"
GENE_TREE_OUT    = "gene_tree_rooted.nwk"


def midpoint_root(input_file, output_file):
    print(f"Loading '{input_file}'...")
    if not os.path.exists(input_file):
        print(f"❌ Error: '{input_file}' not found.")
        return False
        
    try:
        # Read the tree file (format is "newick" for standard IQ-TREE/Phylip treefiles)
        tree = Phylo.read(input_file, "newick")
        
        print("  Rerooting at midpoint...")
        # Biopython reroots the tree in-place
        tree.root_at_midpoint()
        
        # Save the rooted tree
        Phylo.write(tree, output_file, "newick")
        print(f"  ✅ Saved rooted tree to: '{output_file}'")
        return True
    except Exception as e:
        print(f"  ❌ Error processing tree: {e}")
        return False


def main():
    print("=" * 60)
    print("MIDPOINT ROOTING MOLECULAR PHYLOGENIES")
    print("=" * 60)
    
    success_species = midpoint_root(SPECIES_TREE_IN, SPECIES_TREE_OUT)
    success_gene    = midpoint_root(GENE_TREE_IN, GENE_TREE_OUT)
    
    print("=" * 60)
    if success_species and success_gene:
        print("🎉 Both trees successfully midpoint rooted!")
        print("\nTo generate your tanglegram with these rooted trees, update your configuration in 'plot_tanglegram.py' to point to:")
        print(f"  SPECIES_TREE_FILE = \"{SPECIES_TREE_OUT}\"")
        print(f"  GENE_TREE_FILE    = \"{GENE_TREE_OUT}\"")
    else:
        print("⚠️  Warning: One or both trees could not be processed. Please check file paths.")
    print("=" * 60)


if __name__ == "__main__":
    main()
