#!/usr/bin/env python3
"""
classify_hgt_sets.py  (replaces hgt_filter_steps.py)

Assigns every Alien-Index-positive candidate to exactly one class and writes the
gene sets used throughout the paper. All later scripts should read these sets
instead of re-deriving them.

Rules (threshold t, default 0.30)
  candidate        Norm_Alien_Index > 0
  foreign          Norm_Alien_Index_Family > 0
  native           Norm_Alien_Index_Family <= 0 (missing values are counted as native,
                   as in the previous script, and reported)
  supported        Total_Transfer_Probability >= t
  donor class      only if Donor_Transfer_Probability >= t:
                     'frankia'   donor is a Frankia genome, or an internal node whose
                                 descendants in the recipient's species tree are all Frankia
                     'external'  donor is a non-Frankia genome, or an internal node
                                 without Frankia descendants
                     'mixed'     internal node with Frankia and non-Frankia descendants
                     'unplaced'  internal node that could not be found in the species tree
                   'mixed' and 'unplaced' donors are treated as unresolved.

Classes (each candidate gets exactly one)
  foreign_external, foreign_frankia, foreign_unresolved, foreign_not_supported,
  native_external,  native_frankia,  native_unresolved,  native_not_supported
  ('not_supported' = P_total < t or no gene tree)

Sets
  foreign HGT genes       foreign_external + foreign_unresolved   (flag: foreign_hgt, HGT_gene)
  intra-genus transfers   foreign_frankia + native_frankia        (flag: intra_genus_transfer)

Inputs
  --table       merged table with Genome, Protein, Norm_Alien_Index, Norm_Alien_Index_Family,
                Total_Transfer_Probability, Donor, Donor_Transfer_Probability
  --frankia-dir folder with one <genome>.faa per Frankia genome (defines the Frankia set)
  --tree-dir    species_trees/<genome>/ML_Species_Tree_Fast/<genome>_species_tree.rooted.treefile

Outputs (in --outdir)
  hgt_classified.csv              all rows with donor_class, hgt_class and flags
  final_hgt_table.csv             foreign HGT genes
  frankia_internal_transfers.csv  intra-genus transfers (Frankia_Donor = 1)
  1_*.csv ... 12_*.csv            numbered subsets read by hgt_figure.py (Fig. 2)
  hgt_class_counts.tsv            number of genes per class
  Numbered CSVs from earlier runs are moved to <outdir>/previous/ first.

Usage
  python classify_hgt_sets.py --table alerax_donor_transfer_summary_with_pangenome_bgc_family_ai.csv
"""

import argparse
import re
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo

BASE = Path("/data/kilian/stockholm_internship/paper_run")


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default="alerax_donor_transfer_summary_with_pangenome_bgc_family_ai.csv")
    ap.add_argument("--outdir", default="category_tables")
    ap.add_argument("--frankia-dir", default=str(BASE / "database/frankia_faas"))
    ap.add_argument("--tree-dir", default=str(BASE / "phylogeny_part/species_trees"))
    ap.add_argument("--threshold", type=float, default=0.30)
    return ap.parse_args()


def base(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


class NodeClassifier:
    """Classifies internal-node donors by the genomes descending from the node."""

    def __init__(self, tree_dir, frankia):
        self.tree_dir, self.frankia, self.cache = Path(tree_dir), frankia, {}

    def _tree(self, genome):
        if genome not in self.cache:
            p = self.tree_dir / genome / "ML_Species_Tree_Fast" / f"{genome}_species_tree.rooted.treefile"
            tree = Phylo.read(str(p), "newick") if p.exists() else None
            leaves = sorted((t for t in tree.get_terminals() if t.name), key=lambda t: -len(t.name)) if tree else []
            self.cache[genome] = (tree, leaves)
        return self.cache[genome]

    def classify(self, genome, label):
        tree, leaves = self._tree(genome)
        if tree is None:
            return "unplaced", np.nan, np.nan
        hits, rest = [], label
        for t in leaves:  # genome names in the label, longest first
            pat = r"(?<![A-Za-z0-9.])" + re.escape(t.name) + r"(?![A-Za-z0-9])"
            if re.search(pat, rest):
                hits.append(t)
                rest = re.sub(pat, " ", rest)
        if len(hits) < 2:
            return "unplaced", np.nan, np.nan
        desc = [base(t.name) for t in tree.common_ancestor(hits).get_terminals()]
        n_fr = sum(x in self.frankia for x in desc)
        cls = "frankia" if n_fr == len(desc) else "external" if n_fr == 0 else "mixed"
        return cls, len(desc), n_fr


def main():
    a = parse_args()
    t = a.threshold
    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    frankia = {base(p.stem) for p in Path(a.frankia_dir).glob("*.faa")}
    if not frankia:
        raise SystemExit(f"No .faa files found in {a.frankia_dir}")
    print(f"Frankia genomes: {len(frankia)}")

    d = pd.read_csv(a.table, low_memory=False)
    for c in ["Norm_Alien_Index", "Norm_Alien_Index_Family",
              "Total_Transfer_Probability", "Donor_Transfer_Probability"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    print(f"Rows in {a.table}: {len(d):,}")

    # ── donor classes ────────────────────────────────────────────────────────
    nodes = NodeClassifier(a.tree_dir, frankia)
    d["donor_class"] = "none"
    d["donor_node_descendants"] = np.nan
    d["donor_node_frankia"] = np.nan
    has_donor = (d["Donor_Transfer_Probability"] >= t) & d["Donor"].notna() & (d["Donor"].astype(str).str.strip() != "")
    for i in d.index[has_donor]:
        genome, label = str(d.at[i, "Genome"]).strip(), str(d.at[i, "Donor"]).strip()
        if label.startswith("Node"):
            cls, n_desc, n_fr = nodes.classify(genome, label)
            d.at[i, "donor_node_descendants"], d.at[i, "donor_node_frankia"] = n_desc, n_fr
        else:
            cls = "frankia" if base(label) in frankia else "external"
        d.at[i, "donor_class"] = cls

    if "Frankia_Donor" in d.columns:
        print("\nPrevious Frankia_Donor flag vs new donor class (donor-resolved rows):")
        print(pd.crosstab(d.loc[has_donor, "Frankia_Donor"], d.loc[has_donor, "donor_class"]).to_string())
        d = d.rename(columns={"Frankia_Donor": "Frankia_Donor_previous"})
    d["Frankia_Donor"] = (d["donor_class"] == "frankia").astype(int)

    # ── classes ──────────────────────────────────────────────────────────────
    cand = d["Norm_Alien_Index"] > 0
    foreign = cand & (d["Norm_Alien_Index_Family"] > 0)
    native = cand & ~(d["Norm_Alien_Index_Family"] > 0)
    supported = d["Total_Transfer_Probability"] >= t
    fr, ext = d["donor_class"] == "frankia", d["donor_class"] == "external"

    n_nan = int((cand & d["Norm_Alien_Index_Family"].isna()).sum())
    if n_nan:
        print(f"\nWARNING: {n_nan} candidates have no family-level AI and are counted as native.")

    d["hgt_class"] = np.select(
        [~cand,
         foreign & supported & ext, foreign & supported & fr, foreign & supported, foreign,
         native & supported & ext, native & supported & fr, native & supported, native],
        ["not_candidate",
         "foreign_external", "foreign_frankia", "foreign_unresolved", "foreign_not_supported",
         "native_external", "native_frankia", "native_unresolved", "native_not_supported"],
        default="unclassified")
    cls = d["hgt_class"]
    d["foreign_hgt"] = cls.isin(["foreign_external", "foreign_unresolved"])
    d["intra_genus_transfer"] = cls.isin(["foreign_frankia", "native_frankia"])
    d["donor_resolved"] = cls.isin(["foreign_external", "foreign_frankia", "native_external", "native_frankia"])
    d["HGT_gene"] = d["foreign_hgt"].astype(int)          # kept for older scripts
    d = d.drop(columns=[c for c in ["foreign_hgt_gene"] if c in d.columns])

    # ── outputs ──────────────────────────────────────────────────────────────
    old = [f for f in outdir.glob("*.csv") if re.match(r"^\d+_", f.name)]
    if old:
        (outdir / "previous").mkdir(exist_ok=True)
        for f in old:
            shutil.move(str(f), str(outdir / "previous" / f.name))
        print(f"\nMoved {len(old)} numbered CSVs from an earlier run to {outdir / 'previous'}")

    d.to_csv(outdir / "hgt_classified.csv", index=False)
    d[d["foreign_hgt"]].to_csv(outdir / "final_hgt_table.csv", index=False)
    d[d["intra_genus_transfer"]].to_csv(outdir / "frankia_internal_transfers.csv", index=False)

    subsets = [  # numbering expected by hgt_figure.py
        (1, "candidates_ai_positive", cand),
        (2, "foreign_family_ai_positive", foreign),
        (3, "foreign_transfer_supported", foreign & supported),
        (4, "all_donor_resolved", d["donor_resolved"]),
        (5, "foreign_donor_resolved", cls.isin(["foreign_external", "foreign_frankia"])),
        (6, "foreign_frankia_donor", cls == "foreign_frankia"),
        (7, "foreign_external_donor", cls == "foreign_external"),
        (8, "native_frankia_donor", cls == "native_frankia"),
        (9, "native_external_donor", cls == "native_external"),
        (10, "foreign_donor_unresolved", cls == "foreign_unresolved"),
        (11, "foreign_not_supported", cls == "foreign_not_supported"),
        (12, "native_donor_unresolved", cls == "native_unresolved"),
    ]
    for i, name, mask in subsets:
        d[mask].to_csv(outdir / f"{i}_{name}.csv", index=False)

    counts = cls.value_counts().rename_axis("hgt_class").reset_index(name="genes")
    counts.to_csv(outdir / "hgt_class_counts.tsv", sep="\t", index=False)

    # ── report and consistency checks ────────────────────────────────────────
    n = lambda m: int(m.sum())
    print("\nDonor classes among donor-resolved rows:")
    print(d.loc[has_donor, "donor_class"].value_counts().to_string())
    print("\nGenes per class:")
    print(counts.to_string(index=False))
    print(f"\nForeign HGT genes:        {n(d['foreign_hgt']):,}")
    print(f"  donor outside Frankia:  {n(cls == 'foreign_external'):,}")
    print(f"  donor unresolved:       {n(cls == 'foreign_unresolved'):,}")
    print(f"Intra-genus transfers:    {n(d['intra_genus_transfer']):,} "
          f"({n(cls == 'foreign_frankia')} foreign + {n(cls == 'native_frankia')} native)")

    assert n(foreign) + n(native) == n(cand)
    assert n(foreign & supported) == n(cls.isin(["foreign_external", "foreign_frankia", "foreign_unresolved"]))
    assert n(native & supported) == n(cls.isin(["native_external", "native_frankia", "native_unresolved"]))
    print("\nConsistency checks passed. Outputs written to", outdir)


if __name__ == "__main__":
    main()
