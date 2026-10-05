#!/usr/bin/env python3
"""
extract_donor_genus.py
------------------------
Extracts the donor genus for each confirmed foreign HGT gene, using
best_blast_hit_species as the taxonomic source column. (donor_species is
NOT used here - it was found to contain internal proxy-assembly labels
and raw tree-node strings rather than clean donor taxonomy; see inline
examples in the accompanying conversation.)

Outputs:
  - donor_genus_per_gene.csv    : one row per gene, with parsed genus + status
  - donor_genus_counts.csv      : aggregated genus counts, for the NCBI step
"""

import re
import pandas as pd

INPUT_TABLE = "final_hgt_table.csv"
SPECIES_COL = "best_blast_hit_species"
MIN_PROB    = 0.30

OUT_PER_GENE = "donor_genus_per_gene.csv"
OUT_COUNTS   = "donor_genus_counts.csv"


def extract_genus(raw):
    """Returns (genus, status). status in {'ok','candidatus','unparseable','missing'}."""
    if pd.isna(raw) or str(raw).strip() == "":
        return None, "missing"

    s = str(raw).strip()

    # Defensive check: this column should hold clean species names, not
    # internal tree-node labels (e.g. "Node_X_Y_0"). Flag rather than guess.
    if s.startswith("Node_") or (s.count("_") >= 2 and " " not in s):
        return None, "unparseable"

    # Strip bracketed genus uncertainty markers, e.g. "[Eubacterium] rectale"
    s = re.sub(r"^\[([^\]]+)\]", r"\1", s).strip()

    tokens = s.split()
    if not tokens:
        return None, "unparseable"

    # Candidatus taxa: genus is conventionally "Candidatus <Name>"
    if tokens[0].lower() == "candidatus" and len(tokens) >= 2:
        return f"Candidatus {tokens[1]}", "candidatus"

    genus = tokens[0]
    if not genus[0].isupper() or not genus.isalpha():
        return None, "unparseable"

    return genus, "ok"


def main():
    print(f"Loading {INPUT_TABLE}...")
    df = pd.read_csv(INPUT_TABLE, low_memory=False)
    df["Total_Transfer_Probability"] = pd.to_numeric(df["Total_Transfer_Probability"], errors="coerce")
    df["Norm_Alien_Index_Family"] = pd.to_numeric(df["Norm_Alien_Index_Family"], errors="coerce")

    mask = (df["Total_Transfer_Probability"] >= MIN_PROB) & (df["Norm_Alien_Index_Family"] > 0)
    conf = df[mask].copy()
    print(f"  -> {len(conf):,} confirmed foreign HGT genes (Ptotal >= {MIN_PROB}, AIfamily > 0)")

    parsed = conf[SPECIES_COL].apply(extract_genus)
    conf["Donor_Genus"] = [p[0] for p in parsed]
    conf["Parse_Status"] = [p[1] for p in parsed]

    print("\nParse status breakdown:")
    print(conf["Parse_Status"].value_counts().to_string())

    bad = conf[conf["Parse_Status"] == "unparseable"]
    if len(bad) > 0:
        print(f"\n⚠️  {len(bad)} row(s) unparseable (sample, up to 10):")
        print(bad[["Genome", "Protein", SPECIES_COL]].head(10).to_string(index=False))

    per_gene_cols = ["Genome", "Protein", "Total_Transfer_Probability",
                      "Norm_Alien_Index_Family", SPECIES_COL, "Donor_Genus", "Parse_Status"]
    conf[per_gene_cols].to_csv(OUT_PER_GENE, index=False)
    print(f"\n✅ Per-gene table saved to: {OUT_PER_GENE}")

    resolved = conf[conf["Donor_Genus"].notna()]
    counts = (
        resolved.groupby("Donor_Genus")
        .agg(
            Gene_Count=("Donor_Genus", "count"),
            Example_Raw_Name=(SPECIES_COL, "first"),
        )
        .reset_index()
        .sort_values("Gene_Count", ascending=False)
    )
    counts["Percentage"] = (100 * counts["Gene_Count"] / counts["Gene_Count"].sum()).round(2)
    counts.to_csv(OUT_COUNTS, index=False)
    print(f"✅ Genus count table saved to: {OUT_COUNTS}")
    print(f"\n{len(counts)} unique donor genera found. Top 10:")
    print(counts.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
