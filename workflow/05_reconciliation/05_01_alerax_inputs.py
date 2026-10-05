#!/usr/bin/env python3
"""
generate_alerax_inputs.py

Prepares AleRax input (alerax_families.txt, per-family mapping files,
and relabeled gene trees) using STRICTLY completed IQ-TREE runs.
Supports Bakta, NCBI/RefSeq, and multi-pipe header formats.
"""

import os
import re
import sys
import argparse
from pathlib import Path

# --- DEFAULT CONFIGURATION ---
BASE_DIR    = Path("/data/kilian/stockholm_internship/paper_run/phylogeny_part")
GENOME_LIST = BASE_DIR / "complete_genomes.txt"
MIN_SPECIES = 4

def strip_version(acc: str) -> str:
    """Strip .1, .2 version suffixes for robust matching."""
    return re.sub(r'\.\d+$', '', str(acc).strip())

def is_numeric(token: str) -> bool:
    """Checks if a Newick token is a branch length or bootstrap value."""
    try:
        float(token)
        return True
    except ValueError:
        # Handle cases like scientific notation or special IQ-TREE numbers
        return False

def get_species_tree_taxa(genome: str) -> dict:
    """Reads species tree leaves and returns lookup mapping {exact/base/prefix: exact_tree_label}."""
    sp_tree_candidates = [
        BASE_DIR / "species_trees" / genome / "ML_Species_Tree_Fast" / f"{genome}_species_tree.rooted.treefile",
        BASE_DIR / "species_trees" / genome / "ML_Species_Tree_Fast" / f"{genome}_species_tree.treefile",
        BASE_DIR / "species_trees" / genome / f"{genome}_species_tree.rooted.treefile",
        BASE_DIR / "species_trees" / genome / f"{genome}_species_tree.treefile",
    ]

    sp_tree = next((c for c in sp_tree_candidates if c.exists()), None)
    if not sp_tree:
        print(f"  ⚠️  No species tree found for {genome}", file=sys.stderr)
        return {}

    with open(sp_tree) as f:
        content = f.read().strip()

    clean = re.sub(r':[0-9eE+\-.]+', '', content)
    clean = re.sub(r'\)[^,()]*', ')', clean)
    tokens = re.split(r'[(),;]', clean)
    taxa = [t.strip() for t in tokens if t.strip()]

    taxa_map = {}
    for leaf in taxa:
        exact = leaf.strip()
        base  = strip_version(exact)
        taxa_map[exact] = exact
        taxa_map[base]  = exact
        m = re.match(r'^(GC[AF]_\d+\.\d+)', exact)
        if m:
            taxa_map[m.group(1)] = exact
            taxa_map[strip_version(m.group(1))] = exact

    return taxa_map

def match_species(raw_species: str, valid_species_map: dict) -> str:
    """Matches a species ID to the corresponding leaf label in the species tree."""
    if not raw_species:
        return None
        
    raw_species = raw_species.strip()
    base_species = strip_version(raw_species)

    # 1. Exact or base match
    if raw_species in valid_species_map:
        return valid_species_map[raw_species]
    if base_species in valid_species_map:
        return valid_species_map[base_species]

    # 2. Prefix / Substring matching against species tree taxa
    for tree_taxon, exact_label in valid_species_map.items():
        if tree_taxon.startswith(raw_species) or raw_species.startswith(tree_taxon):
            return exact_label
        if tree_taxon.startswith(base_species) or base_species.startswith(strip_version(tree_taxon)):
            return exact_label

    return None

def normalize_gene_name(label: str) -> str:
    """
    Normalizes complex FASTA/Tree headers into `Genome_Accession|Protein_ID`.
    Handles Bakta, RefSeq, and multi-pipe formats.
    """
    delim = '|' if '|' in label else ('__' if '__' in label else None)
    if not delim:
        return label

    parts = [p for p in label.split(delim) if p]
    if len(parts) <= 2:
        return label

    genome_id = parts[0]

    # Bakta: ...|Bakta|CLNPED_01557|gi|...
    if 'Bakta' in parts:
        bakta_idx = parts.index('Bakta')
        if bakta_idx + 1 < len(parts):
            protein_id = parts[bakta_idx + 1]
            return f"{genome_id}|{protein_id}"

    # NCBI/RefSeq: ...|ref|WP_012345.1|...
    for tag in ['ref', 'gb', 'emb', 'dbj', 'gnl']:
        if tag in parts:
            tag_idx = parts.index(tag)
            if tag_idx + 1 < len(parts) and not parts[tag_idx + 1].startswith('NZ_'):
                protein_id = parts[tag_idx + 1]
                return f"{genome_id}|{protein_id}"

    # Default: genome + last token (avoiding coordinate ranges if possible)
    protein_id = parts[-1]
    if '..' in protein_id and len(parts) >= 2:
        protein_id = parts[-2]

    return f"{genome_id}|{protein_id}"

def find_alignment_file(cleaned_genome_dir: Path, family_name: str) -> Path:
    """Finds alignment/FASTA file across multiple possible extensions/locations."""
    candidates = [
        cleaned_genome_dir / "Targeted_Gene_Families" / f"{family_name}.fa",
        cleaned_genome_dir / "Targeted_Gene_Families" / f"{family_name}.fasta",
        cleaned_genome_dir / "Targeted_Gene_Families" / f"{family_name}.aln",
        cleaned_genome_dir / "Targeted_Gene_Trees" / f"{family_name}.aln",
    ]
    for c in candidates:
        if c.exists():
            return c
    return None

def process_family(ufboot_path: Path, fa_path: Path, mapping_dir: Path, relabeled_dir: Path, valid_species_map: dict):
    family_name = ufboot_path.stem
    mapping_path = mapping_dir / f"{family_name}.link"
    tree_out_path = relabeled_dir / ufboot_path.name

    # 1. Parse FASTA to get headers and species mappings
    raw_headers = []
    with open(fa_path) as f:
        for line in f:
            if line.startswith(">"):
                raw_headers.append(line[1:].split()[0])

    if not raw_headers:
        return None

    leaf_rename_map = {}
    name_counts = {}
    mapping_lines = []
    species_covered = set()

    for raw in raw_headers:
        if '|' not in raw and '__' not in raw:
            continue

        gene_name    = normalize_gene_name(raw)
        raw_species  = re.split(r'\||__', gene_name)[0]
        matched_species = match_species(raw_species, valid_species_map)

        if matched_species:
            count = name_counts.get(gene_name, 0) + 1
            name_counts[gene_name] = count

            unique_gene_name = f"{gene_name}_{count}" if count > 1 else gene_name
            leaf_rename_map[raw] = unique_gene_name
            leaf_rename_map[gene_name] = unique_gene_name

            mapping_lines.append(f"{unique_gene_name} {matched_species}")
            species_covered.add(matched_species)

    if len(mapping_lines) < 3 or len(species_covered) < MIN_SPECIES:
        return None

    # 2. Relabel Newick tree lines
    with open(ufboot_path) as f:
        lines = f.readlines()

    new_tree_lines = []
    unmapped_tree_leaves = set()

    for line in lines:
        line_str = line.strip()
        if not line_str:
            continue

        def replace_label(m):
            token = m.group(0)
            # Ignore branch lengths and numeric supports
            if is_numeric(token):
                return token

            norm = normalize_gene_name(token)
            if token in leaf_rename_map:
                return leaf_rename_map[token]
            if norm in leaf_rename_map:
                return leaf_rename_map[norm]
            
            # Record non-numeric leaf names that failed to map
            unmapped_tree_leaves.add(token)
            return token

        relabeled = re.sub(r'[^\s,;:()\[\]]+', replace_label, line_str)
        new_tree_lines.append(relabeled)

    # Skip family only if genuine gene leaves failed to map
    if unmapped_tree_leaves:
        return None

    # 3. Write output files
    relabeled_dir.mkdir(parents=True, exist_ok=True)
    mapping_dir.mkdir(parents=True, exist_ok=True)

    with open(tree_out_path, "w") as f:
        f.write("\n".join(new_tree_lines) + "\n")

    with open(mapping_path, "w") as f:
        f.write("\n".join(mapping_lines) + "\n")

    return mapping_path, tree_out_path

def generate_families_file(genome: str, data_dir: Path):
    genome = genome.strip()
    cleaned_genome_dir = data_dir / genome
    tree_dir           = cleaned_genome_dir / "Targeted_Gene_Trees"
    mapping_dir        = cleaned_genome_dir / "AleRax_Mappings"
    relabeled_dir      = cleaned_genome_dir / "AleRax_Gene_Trees"
    out_file           = cleaned_genome_dir / "alerax_families.txt"

    if not cleaned_genome_dir.exists():
        print(f"  ⚠️  Directory {cleaned_genome_dir} not found.")
        return

    valid_species_map = get_species_tree_taxa(genome)
    if not valid_species_map:
        return

    ufboot_files = sorted(tree_dir.glob("*.ufboot"))
    if not ufboot_files:
        print(f"  ⚠️  No .ufboot files found in {tree_dir}")
        return

    families = []
    for ufboot_path in ufboot_files:
        family_name = ufboot_path.stem
        
        # Check for completed run (.contree)
        if not (tree_dir / f"{family_name}.contree").exists():
            continue

        fa_path = find_alignment_file(cleaned_genome_dir, family_name)
        if not fa_path:
            continue

        res = process_family(ufboot_path, fa_path, mapping_dir, relabeled_dir, valid_species_map)
        if res is None:
            continue

        mapping_path, tree_path = res
        families.append((family_name, tree_path, mapping_path))

    if not families:
        print(f"  ⚠️  No valid families generated for {genome} (either < {MIN_SPECIES} species or unmapped leaves)")
        return

    with open(out_file, "w") as f:
        f.write("[FAMILIES]\n")
        for family_name, tree_path, mapping_path in families:
            f.write(f"- {family_name}\n")
            f.write(f"gene_tree = {tree_path}\n")
            f.write(f"mapping = {mapping_path}\n")

    print(f"  ✅ {len(families)} families written → {out_file}")

def main():
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--genome", help="Process a single genome")
    group.add_argument("--all", action="store_true", help="Process all genomes")
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=BASE_DIR / "cleaned_bgc_control_data",
        help="Path to cleaned data directory (default: cleaned_bgc_control_data)"
    )
    args = parser.parse_args()

    if args.all:
        if not GENOME_LIST.exists():
            sys.exit(f"Error: {GENOME_LIST} not found.")
        with open(GENOME_LIST) as f:
            genomes = [l.strip() for l in f if l.strip()]
        for g in genomes:
            print(f"\n{'='*50}\n{g}")
            generate_families_file(g, args.data_dir)
    else:
        generate_families_file(args.genome, args.data_dir)

if __name__ == "__main__":
    main()
