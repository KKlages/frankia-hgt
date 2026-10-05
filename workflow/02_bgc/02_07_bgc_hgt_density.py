#!/usr/bin/env python3
"""
10_07_analyze_bgc_non_frankia_hgts_fixed.py
-------------------------------------------
Correctly identifies all non-Frankia HGTs inside BGCs using Total_Transfer_Probability >= 0.3,
computes cluster HGT density, and maps pan-genome compartments.
"""

import os
import sys
import argparse
import pandas as pd
from Bio import SeqIO
from pathlib import Path


def load_pangenome_occupancy(count_proj_dir: Path) -> dict:
    lookup = {}
    reconcile_tsv = count_proj_dir / "count_alerax_reconciliation.tsv"
    
    if reconcile_tsv.exists():
        print(f"Loading pan-genome compartment mapping from: {reconcile_tsv}...")
        df = pd.read_csv(reconcile_tsv, sep="\t")
        for _, r in df.iterrows():
            prot = str(r["family_id"]).strip()
            p_class = str(r.get("phyletic_class", "Unassigned")).strip()
            lookup[prot] = p_class
        print(f"  -> Loaded {len(lookup):,} gene compartment assignments.")
    return lookup


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--master-csv",
        default="/data/kilian/stockholm_internship/paper_run/phylogeny_part/master_bgc_hgt_report.csv",
    )
    parser.add_argument(
        "--bgc-tsv",
        default="/data/kilian/stockholm_internship/paper_run/bigscape_summary/all_bgcs_mapped.tsv",
    )
    parser.add_argument(
        "--count-proj-dir",
        default="/data/kilian/stockholm_internship/paper_run/count_proj",
    )
    parser.add_argument(
        "--output-prefix",
        default="bgc_non_frankia_hgt_fixed",
    )
    args = parser.parse_args()

    master_path = Path(args.master_csv)
    bgc_tsv_path = Path(args.bgc_tsv)
    count_proj_dir = Path(args.count_proj_dir)

    print(f"Loading master BGC report from: {master_path}...")
    master_df = pd.read_csv(master_path)

    # Convert columns to numeric safely
    master_df["Frankia_Donor_num"] = pd.to_numeric(master_df["Frankia_Donor"], errors="coerce").fillna(0)
    master_df["Total_T_Prob"] = pd.to_numeric(master_df["Total_Transfer_Probability"], errors="coerce").fillna(0.0)
    master_df["Donor_T_Prob"] = pd.to_numeric(master_df["Donor_Transfer_Probability"], errors="coerce").fillna(0.0)

    # 1. CORRECT HGT DEFINITIONS:
    # A. All Non-Frankia HGTs (Total transfer >= 0.3 and not intra-Frankia)
    master_df["is_non_frankia_hgt"] = (
        (master_df["Frankia_Donor_num"] != 1) & (master_df["Total_T_Prob"] >= 0.3)
    )

    # B. Confirmed Specific Donor HGTs (Subset where specific donor prob >= 0.3)
    master_df["has_confirmed_donor"] = (
        master_df["is_non_frankia_hgt"] & (master_df["Donor_T_Prob"] >= 0.3)
    )

    print(f"Total BGC gene rows in report:                   {len(master_df):,}")
    print(f"Total Non-Frankia HGT genes (Total_Prob >= 0.3): {master_df['is_non_frankia_hgt'].sum():,}")
    print(f"  └─ With Confirmed Specific Donor (Prob >= 0.3): {master_df['has_confirmed_donor'].sum():,}")
    print(f"Intra-Frankia Transfers (Frankia_Donor == 1):    {(master_df['Frankia_Donor_num'] == 1).sum():,}")

    compartment_lookup = load_pangenome_occupancy(count_proj_dir)

    # 2. Extract full CDS inventory from BGC GenBank files
    print("\nExtracting all CDS features from BGC GenBank files...")
    bgc_all_genes = []
    
    if bgc_tsv_path.exists():
        bgc_meta_df = pd.read_csv(bgc_tsv_path, sep="\t")
        gbk_cache = {}
        
        for _, row in bgc_meta_df.iterrows():
            gbk_path = str(row["gbk_path"])
            genome_id = str(row["genome_id"])
            bgc_id = str(row["bgc_id"])
            product = str(row["product"])
            category = str(row["category"])

            if not os.path.exists(gbk_path):
                continue

            region_id = os.path.basename(gbk_path).replace(".gbk", "")

            if gbk_path not in gbk_cache:
                try:
                    gbk_cache[gbk_path] = list(SeqIO.parse(gbk_path, "genbank"))
                except Exception:
                    gbk_cache[gbk_path] = []

            for record in gbk_cache[gbk_path]:
                for feat in record.features:
                    if feat.type == "CDS" and "locus_tag" in feat.qualifiers:
                        lt = feat.qualifiers["locus_tag"][0]
                        gene_kind = feat.qualifiers.get("gene_kind", ["other"])[0]
                        prod_desc = feat.qualifiers.get("product", ["hypothetical protein"])[0]

                        bgc_all_genes.append({
                            "Genome": genome_id,
                            "Region_ID": region_id,
                            "BGC_ID": bgc_id,
                            "Protein": lt,
                            "BGC_Product": product,
                            "BGC_Category": category,
                            "Gene_Kind": gene_kind,
                            "Annotation_Product": prod_desc,
                        })

    bgc_genes_df = pd.DataFrame(bgc_all_genes)
    if bgc_genes_df.empty:
        bgc_genes_df = master_df.copy()

    # Merge HGT flags
    hgt_info_cols = [
        "Genome", "Protein", "is_non_frankia_hgt", "has_confirmed_donor", 
        "Donor", "Total_T_Prob", "Donor_T_Prob", "Norm_Alien_Index"
    ]
    hgt_subset = master_df[hgt_info_cols].drop_duplicates(subset=["Genome", "Protein"])

    merged_genes = bgc_genes_df.merge(hgt_subset, on=["Genome", "Protein"], how="left")
    merged_genes["is_non_frankia_hgt"] = merged_genes["is_non_frankia_hgt"].fillna(False)
    merged_genes["has_confirmed_donor"] = merged_genes["has_confirmed_donor"].fillna(False)
    merged_genes["Donor"] = merged_genes["Donor"].fillna("None")

    # Map pan-genome compartment
    merged_genes["phyletic_class"] = merged_genes["Protein"].map(
        lambda p: compartment_lookup.get(str(p).strip(), "Cloud (Patchy/Rare)")
    )

    # 3. Aggregate per BGC
    print("Computing BGC-level HGT percentages and compartment distributions...")
    bgc_summaries = []

    for (genome, region_id), group in merged_genes.groupby(["Genome", "Region_ID"]):
        tot_genes = len(group)
        non_frankia_hgt_count = group["is_non_frankia_hgt"].sum()
        confirmed_donor_count = group["has_confirmed_donor"].sum()
        hgt_pct = (non_frankia_hgt_count / tot_genes) * 100.0 if tot_genes > 0 else 0.0

        n_cloud = (group["phyletic_class"].str.startswith("Cloud")).sum()
        n_shell = (group["phyletic_class"].str.startswith("Shell")).sum()
        n_core = (group["phyletic_class"].str.startswith("Core")).sum()

        pct_cloud = (n_cloud / tot_genes) * 100.0 if tot_genes > 0 else 0.0
        pct_shell = (n_shell / tot_genes) * 100.0 if tot_genes > 0 else 0.0
        pct_core = (n_core / tot_genes) * 100.0 if tot_genes > 0 else 0.0

        donors = group[group["has_confirmed_donor"]]["Donor"].unique()
        donors_str = "; ".join([d for d in donors if d != "None"])

        bgc_summaries.append({
            "Genome": genome,
            "Region_ID": region_id,
            "BGC_Product": group["BGC_Product"].iloc[0],
            "BGC_Category": group["BGC_Category"].iloc[0],
            "Total_BGC_Genes": tot_genes,
            "Non_Frankia_HGT_Genes": non_frankia_hgt_count,
            "Confirmed_Donor_HGT_Genes": confirmed_donor_count,
            "HGT_Percentage": round(hgt_pct, 2),
            "Cloud_Genes_Count": n_cloud,
            "Cloud_Genes_Pct": round(pct_cloud, 2),
            "Shell_Genes_Count": n_shell,
            "Shell_Genes_Pct": round(pct_shell, 2),
            "Core_Genes_Count": n_core,
            "Core_Genes_Pct": round(pct_core, 2),
            "Confirmed_Donors": donors_str if donors_str else "None",
            "Is_Predominantly_HGT": hgt_pct >= 50.0,
        })

    summary_df = pd.DataFrame(bgc_summaries)
    hgt_bgcs_df = summary_df[summary_df["Non_Frankia_HGT_Genes"] > 0].sort_values(
        by=["HGT_Percentage", "Non_Frankia_HGT_Genes"], ascending=False
    )

    # 4. Print Summary
    print("\n" + "=" * 80)
    print("🏆 CORRECTED NON-FRANKIA HGT BGC SUMMARY REPORT")
    print("=" * 80)
    print(f"Total BGCs in Frankia Pangenome:                  {len(summary_df):,}")
    print(f"BGCs containing ≥1 non-Frankia HGT:              {len(hgt_bgcs_df):,} ({len(hgt_bgcs_df)/len(summary_df)*100:.1f}%)")
    
    whole_bgc_count = (hgt_bgcs_df["HGT_Percentage"] >= 50.0).sum()
    print(f"🔥 Predominantly Transferred BGCs (≥50% HGT):    {whole_bgc_count:,} ({whole_bgc_count/len(hgt_bgcs_df)*100:.1f}%)")
    
    high_hgt_count = (hgt_bgcs_df["HGT_Percentage"] >= 80.0).sum()
    print(f"✨ Highly Transferred BGCs (≥80% HGT):            {high_hgt_count:,} ({high_hgt_count/len(hgt_bgcs_df)*100:.1f}%)")
    print("-" * 80)

    print("Average Pan-Genome Gene Distribution across HGT-harboring BGCs:")
    print(f"  • Cloud (Patchy/Rare):   {hgt_bgcs_df['Cloud_Genes_Pct'].mean():.1f}%")
    print(f"  • Shell (Intermediate): {hgt_bgcs_df['Shell_Genes_Pct'].mean():.1f}%")
    print(f"  • Core (Conserved):     {hgt_bgcs_df['Core_Genes_Pct'].mean():.1f}%")
    print("=" * 80)

    print("\nTop 15 BGCs with Highest Non-Frankia HGT Percentages:")
    display_cols = ["Genome", "Region_ID", "BGC_Product", "Total_BGC_Genes", "Non_Frankia_HGT_Genes", "HGT_Percentage", "Confirmed_Donors"]
    print(hgt_bgcs_df[display_cols].head(15).to_string(index=False))
    print("=" * 80)

    # 5. Export
    out_summary_csv = f"{args.output_prefix}_summary.csv"
    out_detail_csv = f"{args.output_prefix}_all_genes_detail.csv"

    hgt_bgcs_df.to_csv(out_summary_csv, index=False)
    merged_genes.to_csv(out_detail_csv, index=False)

    print(f"\nSaved summary list to: {out_summary_csv}")
    print(f"Saved gene detail table to: {out_detail_csv}")


if __name__ == "__main__":
    main()
