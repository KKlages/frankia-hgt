#!/usr/bin/env python3
"""
hallucination_check.py
-----------------------------------------
Tests whether AleRax's transfer-probability signal meaningfully tracks
independent compositional evidence (Norm_Alien_Index), or whether it
looks like a flat/noisy baseline regardless of AI - the latter would be
consistent with AleRax "hallucinating" transfers irrespective of
evidence.

Two analyses:
  1. Full-distribution comparison (Mann-Whitney U + common language
     effect size) between:
        - "confirmed HGT" set: master rows with Norm_Alien_Index > 0
        - verified negative control: control_ai_recalculated.csv rows
          with Norm_AI_recalc <= 0 (excludes the 9 contaminating
          AI-positive control genes found earlier)
  2. Threshold sweep: % of each group "supported" at thresholds
     0.1 .. 0.9, to see whether the AI+/AI- gap holds up (or grows)
     across cutoffs, rather than being an artifact of the 0.3 cutoff
     specifically.

Inputs:
    master_bgc_hgt_report.csv
    cleaned_bgc_control_data/control_ai_recalculated.csv
    cleaned_bgc_control_data/hgt_negative_control_per_family.csv
"""

import argparse
import pandas as pd
from scipy.stats import mannwhitneyu


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--master-csv", default="master_table_with_count_and_hgt.csv")
    ap.add_argument("--control-ai-csv", default="cleaned_bgc_control_data/control_ai_recalculated.csv")
    ap.add_argument("--control-alerax-csv", default="cleaned_bgc_control_data/hgt_negative_control_per_family.csv")
    args = ap.parse_args()

    master = pd.read_csv(args.master_csv)
    control_ai = pd.read_csv(args.control_ai_csv)
    control_alerax = pd.read_csv(args.control_alerax_csv)

    control_ai["genome_id"] = control_ai["genome_id"].astype(str).str.strip()
    control_ai["locus_tag"] = control_ai["locus_tag"].astype(str).str.strip()
    control_alerax["Genome"] = control_alerax["Genome"].astype(str).str.strip()
    control_alerax["Protein"] = control_alerax["Protein"].astype(str).str.strip()

    merged_control = control_ai.merge(
        control_alerax[["Genome", "Protein", "Total_Transfer_Probability"]],
        left_on=["genome_id", "locus_tag"], right_on=["Genome", "Protein"], how="inner",
    )

    # verified negative control: recalculated AI <= 0
    neg_clean = merged_control[merged_control["Norm_AI_recalc"] <= 0].dropna(
        subset=["Total_Transfer_Probability"]
    )
    pos = master[master["Norm_Alien_Index"] > 0].dropna(subset=["Total_Transfer_Probability"])

    print(f"AI-positive (master) n = {len(pos)}")
    print(f"Verified AI-negative control n = {len(neg_clean)}\n")

    # --- 1. full distribution comparison ---
    stat, p = mannwhitneyu(
        pos["Total_Transfer_Probability"], neg_clean["Total_Transfer_Probability"],
        alternative="greater"
    )
    cles = stat / (len(pos) * len(neg_clean))
    print("=== Distribution comparison (verified controls) ===")
    print(f"Mann-Whitney U = {stat:.1f}, p = {p:.4g}")
    print(f"Common language effect size = {cles:.3f}")
    print(f"  (probability a random AI+ gene outranks a random verified AI- gene)\n")

    print(f"Pos mean/median transfer prob: {pos['Total_Transfer_Probability'].mean():.3f} / "
          f"{pos['Total_Transfer_Probability'].median():.3f}")
    print(f"Neg mean/median transfer prob: {neg_clean['Total_Transfer_Probability'].mean():.3f} / "
          f"{neg_clean['Total_Transfer_Probability'].median():.3f}\n")

    # --- 2. threshold sweep ---
    print("=== Threshold sweep: % supported at each cutoff ===")
    print(f"{'Threshold':>10} {'AI+ % supported':>18} {'AI- % supported':>18} {'Ratio (pos/neg)':>18}")
    for t in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]:
        pos_rate = (pos["Total_Transfer_Probability"] > t).mean() * 100
        neg_rate = (neg_clean["Total_Transfer_Probability"] > t).mean() * 100
        ratio = (pos_rate / neg_rate) if neg_rate > 0 else float("inf")
        print(f"{t:>10.1f} {pos_rate:>17.1f}% {neg_rate:>17.1f}% {ratio:>17.2f}x")


if __name__ == "__main__":
    main()
