#!/usr/bin/env python3
"""
analyze_hgt_mge_proximity.py  (v2: gene-level, genome-stratified)

Tests whether HGT-acquired genes lie closer to MGEs (IS elements, prophages,
tRNAs) than expected by chance.

Changes relative to v1
----------------------
1. Unit of analysis is the GENE for HGT and background alike. v1 compared
   multi-gene HGT blocks with single-gene controls, so HGT "units" were longer
   and therefore more likely to touch an MGE (length bias).
2. For each tested feature class, genes that overlap a feature of that class
   (e.g. a transposase inside an IS element, any gene inside a geNomad plasmid
   region) are excluded from both groups, so the test is not circular.
   Switch off with --keep-mge-encoded. --exclude-all-mge-overlap is stricter: every
   category is tested only on genes lying outside ALL non-tRNA MGE features.
3. Background = every non-HGT CDS in the genome (default). To restrict it to
   genes that were in the HGT table but not called HGT, use --tested-background.
4. Categories are tested separately: 'is' (ISEScan), 'virus' (geNomad), 'trna'
   (tRNA/tmRNA), and 'mge' = everything except tRNA/tmRNA (IS + virus + plasmid
   + integron). v1 lumped tRNAs into 'any', which makes every gene look
   "close to an MGE".
   'plasmid' (geNomad) features span whole contigs in this dataset, so distance
   windows are meaningless (genes are either inside or on a contig without one).
   It is therefore tested as INSIDE a plasmid-classified region (window = 0),
   with no overlap exclusion.
5. Inference respects genome structure:
     - p-values: circular-shift permutation within each genome. HGT labels are
       rotated along the gene order, which keeps clusters of adjacent HGT genes
       intact but breaks their position relative to the MGEs. No pseudoreplication
       from thousands of controls, no assumption that genes are independent.
     - effect size: Mantel-Haenszel odds ratio stratified by genome, plus
       observed / expected (permutation mean) enrichment.
     - continuous distance: per-genome median(log10(dist+1)) HGT vs background,
       tested with a paired Wilcoxon signed-rank test across genomes.
6. Genes on a contig without any MGE of the tested category get NaN distance:
   they count as "not within window" and are ignored in the continuous test.
   --require-feature-on-contig drops them from the window tests as well, so the
   window tests and the continuous test use the same genes.
"""

import argparse
import sys
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import wilcoxon

# ==============================================================================
# CONFIGURATION
# ==============================================================================
DEFAULT_BASE_DIR = Path("/data/kilian/stockholm_internship/paper_run")

MIN_TRANSFER_PROB = 0.3
WINDOWS = [5000, 10000, 25000, 50000]
CATEGORIES = ["mge", "is", "virus", "plasmid", "trna"]
MIN_HGT_PER_GENOME = 5      # genomes with fewer HGT genes are skipped in the paired Wilcoxon
PERM_CHUNK = 200            # permutations processed at once (memory control)

# ==============================================================================
# VECTORIZED INTERVAL DISTANCE ENGINE (unchanged from v1; verified against brute force)
# ==============================================================================
def merge_intervals(starts: np.ndarray, ends: np.ndarray):
    """Merges overlapping/adjacent intervals for fast disjoint binary search."""
    if len(starts) == 0:
        return np.array([]), np.array([])
    order = np.argsort(starts)
    s = starts[order]
    e = ends[order]

    merged_s = [s[0]]
    merged_e = [e[0]]
    for cur_s, cur_e in zip(s[1:], e[1:]):
        if cur_s <= merged_e[-1]:
            merged_e[-1] = max(merged_e[-1], cur_e)
        else:
            merged_s.append(cur_s)
            merged_e.append(cur_e)
    return np.array(merged_s), np.array(merged_e)


def compute_distances_vectorized(q_starts, q_ends, mge_starts, mge_ends):
    """
    Exact minimum distance from query intervals to target intervals in O(N log M).
    0 = overlap. Returns NaN if no targets exist on the chromosome.
    """
    n_queries = len(q_starts)
    if len(mge_starts) == 0:
        return np.full(n_queries, np.nan)

    m_starts, m_ends = merge_intervals(mge_starts, mge_ends)
    m_len = len(m_starts)

    idx = np.searchsorted(m_ends, q_starts)   # first MGE whose end >= query start
    dists = np.full(n_queries, np.inf)

    valid_idx = idx < m_len
    overlap_mask = np.zeros(n_queries, dtype=bool)
    overlap_mask[valid_idx] = m_starts[idx[valid_idx]] <= q_ends[valid_idx]
    dists[overlap_mask] = 0.0

    non_overlap = ~overlap_mask
    right_idx = idx[non_overlap]
    right_valid = right_idx < m_len
    if np.any(right_valid):
        q_sub_idx = np.where(non_overlap)[0][right_valid]
        dists[q_sub_idx] = np.minimum(dists[q_sub_idx], m_starts[right_idx[right_valid]] - q_ends[q_sub_idx])

    left_idx = idx[non_overlap] - 1
    left_valid = left_idx >= 0
    if np.any(left_valid):
        q_sub_idx = np.where(non_overlap)[0][left_valid]
        dists[q_sub_idx] = np.minimum(dists[q_sub_idx], q_starts[q_sub_idx] - m_ends[left_idx[left_valid]])

    dists[np.isinf(dists)] = np.nan
    return dists

# ==============================================================================
# DATA LOADING
# ==============================================================================
def load_hgt_calls(hgt_table_path: Path):
    """Returns (hgt_set, tested_set) as sets of (genome, protein)."""
    print(f"Loading HGT table from: {hgt_table_path}")
    df = pd.read_csv(hgt_table_path, low_memory=False)
    df['Total_Transfer_Probability'] = pd.to_numeric(df['Total_Transfer_Probability'], errors='coerce').fillna(0.0)
    df['Norm_Alien_Index'] = pd.to_numeric(df['Norm_Alien_Index'], errors='coerce').fillna(0.0)

    genome = df['Genome'].astype(str)
    protein = df['Protein'].astype(str)
    tested_set = set(zip(genome, protein))

    hgt_mask = (df['Norm_Alien_Index'] > 0) & (df['Total_Transfer_Probability'] >= MIN_TRANSFER_PROB)
    hgt_set = set(zip(genome[hgt_mask], protein[hgt_mask]))
    print(f"  -> {len(tested_set):,} tested genes; {len(hgt_set):,} supported HGT calls "
          f"across {genome[hgt_mask].nunique()} genomes.")
    return hgt_set, tested_set


def load_genome_genes(genome: str, bakta_dir: Path, hgt_set: set, tested_set: set):
    tsv_path = bakta_dir / genome / f"{genome}.tsv"
    if not tsv_path.exists():
        return None

    chroms, starts, ends, locus_tags = [], [], [], []
    with open(tsv_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) >= 6 and parts[1] == "cds":
                chroms.append(parts[0].strip())
                starts.append(int(parts[2]))
                ends.append(int(parts[3]))
                locus_tags.append(parts[5].strip())

    if not chroms:
        return None

    df = pd.DataFrame({
        "genome": genome, "chrom": chroms, "start": starts,
        "end": ends, "locus_tag": locus_tags,
    })
    df["is_hgt"] = [(genome, l) in hgt_set for l in locus_tags]
    df["in_tested"] = [(genome, l) in tested_set for l in locus_tags]
    return df.sort_values(by=["chrom", "start"]).reset_index(drop=True)


def load_mges(genome: str, mge_bed_dir: Path):
    """Per chromosome and category: (starts, ends) arrays."""
    bed_path = mge_bed_dir / f"{genome}_mge_features.bed"
    if not bed_path.exists() or bed_path.stat().st_size == 0:
        return {}

    df = pd.read_csv(bed_path, sep="\t", header=None,
                     names=["chrom", "start", "end", "feature", "source"],
                     dtype={"chrom": str, "feature": str})
    feat = df["feature"].fillna("")
    is_trna = (feat.str.startswith("tRNA") | feat.str.startswith("tmRNA")).values
    masks = {
        "mge":   ~is_trna,                              # everything except tRNA/tmRNA
        "is":    feat.str.startswith("IS").values,
        "virus": feat.str.startswith("Virus").values,
        "plasmid": feat.str.startswith("Plasmid").values,
        "trna":  is_trna,
    }
    s_all, e_all = df["start"].values, df["end"].values

    mge_dict = {}
    for chrom, pos in df.groupby("chrom").indices.items():
        mge_dict[chrom] = {cat: (s_all[pos][m[pos]], e_all[pos][m[pos]]) for cat, m in masks.items()}
    return mge_dict


def annotate_distances(genes: pd.DataFrame, mge_data: dict):
    """Gene-level distance to nearest MGE per category (NaN = none on that contig)."""
    out = {c: np.full(len(genes), np.nan) for c in CATEGORIES}
    g_starts = genes["start"].values
    g_ends = genes["end"].values
    for chrom, pos in genes.groupby("chrom", sort=False).indices.items():
        if chrom not in mge_data:
            continue
        for c in CATEGORIES:
            out[c][pos] = compute_distances_vectorized(g_starts[pos], g_ends[pos], *mge_data[chrom][c])
    return out

# ==============================================================================
# STATISTICS
# ==============================================================================
def run_statistics(eval_df: pd.DataFrame, categories: list, windows: list, n_perm: int, seed: int,
                   paired_test: bool = True):
    rng = np.random.default_rng(seed)
    tests = [(cat, w) for cat in categories for w in windows]
    K = len(tests)

    T_obs = np.zeros(K)        # HGT genes within window (observed)
    C_near = np.zeros(K)       # background genes within window
    n_hgt = 0
    n_ctrl = 0
    mh_num = np.zeros(K)
    mh_den = np.zeros(K)
    T_perm = np.zeros((n_perm, K))
    paired = {c: {"hgt": [], "ctrl": [], "delta": []} for c in categories}
    n_genomes_used = 0

    for genome, g in eval_df.groupby("genome", sort=False):
        L = g["is_hgt"].values
        n = len(L)
        nH = int(L.sum())
        nC = n - nH
        if nH == 0 or nC == 0:
            continue
        n_genomes_used += 1

        # near[i, k] = 1 if gene i lies within window of test k (NaN distance -> 0)
        with np.errstate(invalid="ignore"):
            near = np.column_stack([g[f"dist_{c}"].values <= w for c, w in tests]).astype(np.float32)

        Lf = L.astype(np.float32)
        a = Lf @ near                      # HGT near
        cn = near.sum(axis=0) - a          # background near
        b = nH - a                         # HGT far
        d = nC - cn                        # background far
        T_obs += a
        C_near += cn
        n_hgt += nH
        n_ctrl += nC
        mh_num += a * d / n
        mh_den += b * cn / n

        # circular-shift permutation of HGT labels along this genome's gene order
        ar = np.arange(n)
        for c0 in range(0, n_perm, PERM_CHUNK):
            m = min(PERM_CHUNK, n_perm - c0)
            shifts = rng.integers(0, n, size=m)
            idx = (ar[None, :] - shifts[:, None]) % n
            T_perm[c0:c0 + m] += Lf[idx] @ near

        # genome-level continuous distances
        if paired_test and nH >= MIN_HGT_PER_GENOME:
            for c in categories:
                dist = g[f"dist_{c}"].values
                h, ctl = dist[L], dist[~L]
                h, ctl = h[np.isfinite(h)], ctl[np.isfinite(ctl)]
                if len(h) >= MIN_HGT_PER_GENOME and len(ctl) > 0:
                    paired[c]["hgt"].append(np.median(h))
                    paired[c]["ctrl"].append(np.median(ctl))
                    paired[c]["delta"].append(np.median(np.log10(h + 1)) - np.median(np.log10(ctl + 1)))

    with np.errstate(divide="ignore", invalid="ignore"):
        mh_or = np.where(mh_den > 0, mh_num / mh_den, np.where(mh_num > 0, np.inf, np.nan))
        expected = T_perm.mean(axis=0)
        enrichment = np.where(expected > 0, T_obs / expected, np.nan)
    p_greater = (1 + (T_perm >= T_obs).sum(axis=0)) / (n_perm + 1)
    p_less = (1 + (T_perm <= T_obs).sum(axis=0)) / (n_perm + 1)

    rows = []
    for k, (cat, w) in enumerate(tests):
        rows.append({
            "Category": cat, "Window_bp": w,
            "HGT_near": int(T_obs[k]), "HGT_total": n_hgt, "HGT_pct": 100 * T_obs[k] / n_hgt,
            "Ctrl_near": int(C_near[k]), "Ctrl_total": n_ctrl, "Ctrl_pct": 100 * C_near[k] / n_ctrl,
            "MH_odds_ratio": mh_or[k],
            "Expected_HGT_near_perm": expected[k], "Enrichment_obs_over_exp": enrichment[k],
            "p_perm_enriched": p_greater[k], "p_perm_depleted": p_less[k],
        })
    return pd.DataFrame(rows), paired, n_genomes_used

# ==============================================================================
# MAIN
# ==============================================================================
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base-dir", type=Path, default=DEFAULT_BASE_DIR)
    ap.add_argument("--n-perm", type=int, default=1000, help="permutations (min p = 1/(n_perm+1))")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--keep-mge-encoded", action="store_true",
                    help="do NOT exclude genes overlapping a feature of the tested class (sensitivity analysis)")
    ap.add_argument("--exclude-all-mge-overlap", action="store_true",
                    help="for EVERY category, also exclude genes lying inside any non-tRNA MGE feature "
                         "(IS, virus, plasmid, integron); tests proximity outside MGE regions")
    ap.add_argument("--require-feature-on-contig", action="store_true",
                    help="for each distance category, evaluate only genes on contigs that contain at least one "
                         "feature of that class (otherwise a gene on a contig without one counts as 'not near')")
    ap.add_argument("--tested-background", action="store_true",
                    help="restrict background to genes present in the HGT table (sensitivity analysis); "
                         "default is every non-HGT CDS")
    args = ap.parse_args()

    base = args.base_dir
    hgt_table = base / "phylogeny_part" / "category_tables" / "final_hgt_table.csv"
    bakta_dir = base / "database" / "bakta_output"
    mge_bed_dir = base / "database" / "mge_output" / "mge_beds"
    out_dir = base / "analysis" / "hgt_mge_proximity_results"
    out_dir.mkdir(parents=True, exist_ok=True)

    tag = ("_incl_mge_encoded" if args.keep_mge_encoded else "") + \
          ("_tested_bg" if args.tested_background else "") + \
          ("_excl_all_mge" if args.exclude_all_mge_overlap else "") + \
          ("_contig_feat" if args.require_feature_on_contig else "")

    hgt_set, tested_set = load_hgt_calls(hgt_table)
    genome_dirs = sorted(d.name for d in bakta_dir.iterdir() if d.is_dir())
    print(f"Processing {len(genome_dirs)} genomes...")

    parts = []
    for i, genome in enumerate(genome_dirs, 1):
        genes = load_genome_genes(genome, bakta_dir, hgt_set, tested_set)
        if genes is None or genes.empty:
            continue
        dists = annotate_distances(genes, load_mges(genome, mge_bed_dir))
        for c in CATEGORIES:
            genes[f"dist_{c}"] = dists[c]
        parts.append(genes)
        if i % 20 == 0 or i == len(genome_dirs):
            print(f"   [{i}/{len(genome_dirs)}] genomes completed")

    if not parts:
        sys.exit("ERROR: no genes loaded from any genome.")
    all_genes = pd.concat(parts, ignore_index=True)

    # --- eligibility -----------------------------------------------------------
    base_ok = all_genes["in_tested"].values if args.tested_background else np.ones(len(all_genes), dtype=bool)
    all_genes["eligible"] = base_ok
    all_genes["overlaps_any_mge"] = (all_genes["dist_mge"] == 0)

    master_out = out_dir / f"gene_mge_distances{tag}.tsv.gz"
    all_genes.to_csv(master_out, sep="\t", index=False, compression="gzip")
    print(f"\nGene-level master table saved to: {master_out}")

    is_hgt_all = all_genes["is_hgt"].values

    print("\n" + "=" * 78)
    print("                 MGE PROXIMITY STATISTICAL ANALYSIS (gene level)")
    print("=" * 78)
    print(f"HGT genes matched in Bakta CDS : {int(is_hgt_all.sum()):,} (of {len(hgt_set):,} HGT calls in table)")
    print(f"Background definition          : "
          f"{'non-HGT genes present in the HGT table' if args.tested_background else 'every non-HGT CDS'}")
    print(f"Excluding overlap with tested feature class: {'no (--keep-mge-encoded)' if args.keep_mge_encoded else 'yes'}")
    print(f"Only contigs with >= 1 feature of the class : {'yes' if args.require_feature_on_contig else 'no'}")

    # overlap audit: which feature classes do genes sit inside of?
    print("\nGenes overlapping a feature of each class (distance = 0):")
    print(f"{'class':<9}| {'HGT genes':<18}| {'background genes':<20}")
    n_h, n_b = int((is_hgt_all & base_ok).sum()), int((~is_hgt_all & base_ok).sum())
    for cat in CATEGORIES:
        ov = (all_genes[f"dist_{cat}"] == 0).values
        oh, ob = int((ov & is_hgt_all & base_ok).sum()), int((ov & ~is_hgt_all & base_ok).sum())
        print(f"{cat:<9}| {oh:>6,} ({100*oh/max(n_h,1):>5.1f}%)   | {ob:>8,} ({100*ob/max(n_b,1):>5.1f}%)")

    # --- per-category analysis ---------------------------------------------------
    pmin = 1 / (args.n_perm + 1)
    res_frames, paired_rows = [], []
    for cat in CATEGORIES:
        inside_test = (cat == "plasmid")          # tested as inside/outside, window = 0
        overlap = (all_genes[f"dist_{cat}"] == 0).values
        if args.exclude_all_mge_overlap:
            overlap = overlap | all_genes["overlaps_any_mge"].values
        if inside_test:
            overlap = np.zeros(len(all_genes), dtype=bool)   # never exclude what is being tested
        keep = base_ok if args.keep_mge_encoded else (base_ok & ~overlap)
        if args.require_feature_on_contig and not inside_test:
            keep = keep & all_genes[f"dist_{cat}"].notna().values
        df_c = all_genes[keep].reset_index(drop=True)
        L = df_c["is_hgt"].values

        print("\n" + "-" * 78)
        if L.sum() == 0 or L.all():
            print(f"Category: {cat}  -> skipped (no HGT or no background genes left)")
            continue

        contig = (df_c["genome"] + "|" + df_c["chrom"]).values
        new_contig = np.r_[True, contig[1:] != contig[:-1]]
        n_runs = int((L & (~np.r_[False, L[:-1]] | new_contig)).sum())
        excl_h = 0 if args.keep_mge_encoded else int((overlap & is_hgt_all & base_ok).sum())
        excl_b = 0 if args.keep_mge_encoded else int((overlap & ~is_hgt_all & base_ok).sum())

        res, paired, n_gen = run_statistics(df_c, [cat], [0] if inside_test else WINDOWS, args.n_perm, args.seed,
                                            paired_test=not inside_test)
        res_frames.append(res)

        print(f"Category: {cat}" + ("   (tested as INSIDE a plasmid-classified region)" if inside_test else ""))
        print(f"  evaluated HGT genes {int(L.sum()):,} ({n_runs:,} adjacent-gene runs) | "
              f"background {int((~L).sum()):,} | excluded as overlapping: HGT {excl_h:,}, background {excl_b:,} | "
              f"genomes {n_gen}")
        print(f"{'Window':<9}| {'HGT near':<17}| {'Bkg near':<17}| {'MH OR':<8}| {'Obs/Exp':<8}| p (perm, enriched)")
        for _, r in res.iterrows():
            p_txt = f"<= {pmin:.1e}" if r.p_perm_enriched <= pmin * 1.0000001 else f"{r.p_perm_enriched:.3e}"
            wlab = "inside   " if r.Window_bp == 0 else f"<= {int(r.Window_bp)//1000:>2} kb"
            print(f"{wlab} | {int(r.HGT_near):>6,} ({r.HGT_pct:>5.1f}%) | "
                  f"{int(r.Ctrl_near):>7,} ({r.Ctrl_pct:>5.1f}%) | {r.MH_odds_ratio:>6.2f} | "
                  f"{r.Enrichment_obs_over_exp:>6.2f} | {p_txt}")

        if inside_test:
            print("  genome-level distance test not applicable (inside/outside test)")
            continue
        d = np.array(paired[cat]["delta"])
        if len(d) >= 6:
            try:
                pw = wilcoxon(d, alternative="less").pvalue
            except ValueError:
                pw = np.nan
            med_h, med_c = np.median(paired[cat]["hgt"]), np.median(paired[cat]["ctrl"])
            n_closer = int((d < 0).sum())
            print(f"  genome-level: n_genomes={len(d)} | median dist HGT {med_h:,.0f} bp vs background {med_c:,.0f} bp | "
                  f"HGT closer in {n_closer}/{len(d)} genomes | paired Wilcoxon p = {pw:.3e}")
            paired_rows.append({"Category": cat, "n_genomes": len(d),
                                "median_of_genome_medians_HGT_bp": med_h,
                                "median_of_genome_medians_bkg_bp": med_c,
                                "n_genomes_HGT_closer": n_closer, "wilcoxon_p_HGT_closer": pw})
        else:
            print(f"  genome-level: too few genomes ({len(d)}) with >= {MIN_HGT_PER_GENOME} HGT genes")
    print("=" * 78)

    res_out = out_dir / f"mge_proximity_enrichment_statistics{tag}.tsv"
    pd.concat(res_frames, ignore_index=True).to_csv(res_out, sep="\t", index=False)
    pd.DataFrame(paired_rows).to_csv(out_dir / f"mge_proximity_genome_level_distance{tag}.tsv", sep="\t", index=False)
    print(f"Summary stats saved to: {res_out}")


if __name__ == "__main__":
    main()
