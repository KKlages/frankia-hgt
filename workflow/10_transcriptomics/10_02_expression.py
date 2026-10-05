import os
import numpy as np
import pandas as pd
from Bio import SeqIO

# ----------------- CONFIGURATION -----------------
GENOME_ID = "GCF_000166135.1"
BASE_DIR = "/data/kilian/stockholm_internship/paper_run"
BGC_MAPPING_FILE = f"{BASE_DIR}/bigscape_summary/all_bgcs_mapped.tsv"
TPM_FILE = f"{BASE_DIR}/rna_quantification/results/PRJNA271168_inefficax_GCF_000166135.1/star_salmon/salmon.merged.gene_tpm.tsv"
OUTPUT_DIR = f"{BASE_DIR}/rna_quantification/results/PRJNA271168_inefficax_GCF_000166135.1/bgc_expression"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# --- HGT settings ---
HGT_TABLE = f"{BASE_DIR}/phylogeny_part/category_tables/final_hgt_table.csv"
# Values in the 'Genome' column of the HGT table that correspond to this genome.
# The table uses strain-style names (e.g. "CeCAU1"), so add the name used for
# GCF_000166135.1 here if it is not the accession itself.
HGT_GENOME_ALIASES = [GENOME_ID]
# Column that flags a gene as HGT (1 = HGT). Set to None to keep every row of the genome.
HGT_FLAG_COLUMN = "HGT_gene"
# Optional: GenBank (.gbff) of the genome. Needed if 'Protein' in the HGT table is
# a protein accession (WP_...) but the TPM table uses locus tags. Set to None to skip.
GENOME_ANNOTATION = None  # e.g. "/data/.../GCF_000166135.1/genomic.gbff"

# --- Activity thresholds ---
TPM_THRESHOLD = 1.0       # a gene counts as "active in a sample" if TPM > this
MIN_SAMPLES_ACTIVE = 1    # ...and as "active" if active in at least this many samples
# --------------------------------------------------


def norm_id(x):
    """Strip common prefixes added by GFF -> GTF conversions."""
    s = str(x).strip()
    for prefix in ("gene-", "cds-", "rna-"):
        if s.startswith(prefix):
            s = s[len(prefix):]
    return s


# ----------------- LOAD TPM -----------------
print(f"Loading TPM data from: {TPM_FILE}")
df_tpm = pd.read_csv(TPM_FILE, sep="\t")

sample_cols = [c for c in df_tpm.columns if c not in ["gene_id", "gene_name"]]
df_tpm["mean_tpm"] = df_tpm[sample_cols].mean(axis=1)
df_tpm["max_tpm"] = df_tpm[sample_cols].max(axis=1)
df_tpm["n_samples_active"] = (df_tpm[sample_cols] > TPM_THRESHOLD).sum(axis=1)
print(f"  {len(df_tpm)} genes, {len(sample_cols)} samples")

# ----------------- BGC PART (unchanged logic) -----------------
print(f"Loading BGC mapping from: {BGC_MAPPING_FILE}")
df_bgc_map = pd.read_csv(BGC_MAPPING_FILE, sep="\t")
genome_bgcs = df_bgc_map[df_bgc_map["genome_id"] == GENOME_ID]

if genome_bgcs.empty:
    print(f"Warning: No BGCs found for genome {GENOME_ID} in {BGC_MAPPING_FILE}")
else:
    print(f"Found {len(genome_bgcs)} BGC region(s) for {GENOME_ID}.")

bgc_gene_records = []

for _, row in genome_bgcs.iterrows():
    bgc_id = row.get("bgc_id")
    bgc_prod = row.get("product")
    bgc_cat = row.get("category")
    gbk_path = row.get("gbk_path")

    if not os.path.exists(gbk_path):
        print(f"GBK path not found: {gbk_path}")
        continue

    for record in SeqIO.parse(gbk_path, "genbank"):
        for feature in record.features:
            if feature.type == "CDS":
                qual = feature.qualifiers
                locus_tag = qual.get("locus_tag", [None])[0] or qual.get("ID", [None])[0]
                gene_name = qual.get("gene", ["-"])[0]
                product = qual.get("product", ["-"])[0]
                gene_kind = qual.get("gene_kind", ["other"])[0]
                gene_functions = qual.get("gene_functions", [])

                if locus_tag:
                    bgc_gene_records.append({
                        "bgc_id": bgc_id,
                        "bgc_product": bgc_prod,
                        "bgc_category": bgc_cat,
                        "gene_id": locus_tag,
                        "gene_name_gbk": gene_name,
                        "gene_kind": gene_kind,
                        "product_annotation": product,
                        "gene_functions": "; ".join(gene_functions) if gene_functions else "-",
                        "gbk_file": os.path.basename(gbk_path)
                    })

df_bgc_genes = pd.DataFrame(bgc_gene_records)
# BGC gene (normalised locus tag) -> set of BGC region IDs it belongs to
bgc_key_to_region = {}
for _, r in df_bgc_genes.iterrows():
    bgc_key_to_region.setdefault(norm_id(r["gene_id"]), set()).add(r["bgc_id"])

# ----------------- HGT PART -----------------
print("\n" + "=" * 80)
print(f"HGT EXPRESSION ANALYSIS FOR {GENOME_ID}")
print("=" * 80)

print(f"Loading HGT table from: {HGT_TABLE}")
df_hgt_all = pd.read_csv(HGT_TABLE, low_memory=False)

# 1) Restrict to this genome
genome_mask = df_hgt_all["Genome"].astype(str).isin(HGT_GENOME_ALIASES)
df_hgt = df_hgt_all[genome_mask].copy()
if df_hgt.empty:
    print(f"ERROR: no rows with Genome in {HGT_GENOME_ALIASES}.")
    print("Example Genome values in the table:", df_hgt_all["Genome"].astype(str).unique()[:15].tolist())
    print("-> Add the right name to HGT_GENOME_ALIASES.")
    raise SystemExit(1)
print(f"  {len(df_hgt)} rows for this genome")

# 2) Keep only HGT genes
if HGT_FLAG_COLUMN:
    flag = pd.to_numeric(df_hgt[HGT_FLAG_COLUMN], errors="coerce") == 1
    df_hgt = df_hgt[flag].copy()
    print(f"  {len(df_hgt)} rows flagged {HGT_FLAG_COLUMN} == 1")

df_hgt = df_hgt.drop_duplicates(subset=["Protein"]).reset_index(drop=True)
print(f"  {len(df_hgt)} unique HGT proteins")

# 3) Optional alias map: protein accession / old locus tag / gene name -> locus tag
alias_map = {}
if GENOME_ANNOTATION and os.path.exists(GENOME_ANNOTATION):
    print(f"Building ID alias map from: {GENOME_ANNOTATION}")
    fmt = "genbank"
    for record in SeqIO.parse(GENOME_ANNOTATION, fmt):
        for feature in record.features:
            if feature.type != "CDS":
                continue
            q = feature.qualifiers
            locus_tags = q.get("locus_tag", [])
            if not locus_tags:
                continue
            for key in q.get("protein_id", []) + q.get("old_locus_tag", []) + q.get("gene", []) + locus_tags:
                alias_map.setdefault(norm_id(key), set()).update(locus_tags)
    print(f"  {len(alias_map)} aliases")
elif GENOME_ANNOTATION:
    print(f"Warning: GENOME_ANNOTATION not found: {GENOME_ANNOTATION}")

# 4) Match HGT proteins to TPM rows
tpm_lookup = {}
for col in ("gene_id", "gene_name"):  # gene_id has priority
    if col in df_tpm.columns:
        for idx, val in df_tpm[col].items():
            if pd.notna(val):
                tpm_lookup.setdefault(norm_id(val), idx)


def candidate_keys(row):
    """All IDs under which an HGT protein might appear (TPM table or BGC GenBank)."""
    candidates = []
    for field in ("Protein", "Protein_ID"):
        v = row.get(field)
        if pd.notna(v) and str(v).strip():
            candidates.append((norm_id(v), "direct"))
            for lt in alias_map.get(norm_id(v), []):
                candidates.append((norm_id(lt), "via_annotation"))
    return candidates


def resolve(row):
    for key, how in candidate_keys(row):
        if key in tpm_lookup:
            return pd.Series({"tpm_index": tpm_lookup[key], "matched_id": key, "matched_via": how})
    return pd.Series({"tpm_index": pd.NA, "matched_id": None, "matched_via": None})


df_hgt = pd.concat([df_hgt, df_hgt.apply(resolve, axis=1)], axis=1)
df_hgt["tpm_index"] = df_hgt["tpm_index"].astype("Int64")

n_matched = df_hgt["tpm_index"].notna().sum()
print(f"  Matched {n_matched}/{len(df_hgt)} HGT proteins to TPM rows")
if len(df_hgt) and n_matched / len(df_hgt) < 0.8:
    print("  WARNING: low match rate. The IDs in 'Protein' probably differ from the TPM 'gene_id'.")
    print(f"    Example HGT IDs: {df_hgt['Protein'].head(3).tolist()}")
    print(f"    Example TPM IDs: {df_tpm['gene_id'].head(3).tolist()}")
    print("    -> Set GENOME_ANNOTATION to the genome's .gbff to map protein accessions to locus tags.")

# 5) Merge expression values
tpm_cols = ["tpm_index", "gene_id"] + sample_cols + ["mean_tpm", "max_tpm", "n_samples_active"]
df_tpm_idx = df_tpm.assign(tpm_index=df_tpm.index.astype("Int64"))[tpm_cols].rename(columns={"gene_id": "tpm_gene_id"})
df_hgt_expr = df_hgt.merge(df_tpm_idx, on="tpm_index", how="left")

def bgc_regions_for(row):
    regions = set()
    for key, _ in candidate_keys(row):
        regions |= bgc_key_to_region.get(key, set())
    return "; ".join(sorted(map(str, regions)))


df_hgt_expr["bgc_region_id"] = df_hgt_expr.apply(bgc_regions_for, axis=1)
df_hgt_expr["in_BGC_region"] = df_hgt_expr["bgc_region_id"] != ""


def classify(r):
    if pd.isna(r["tpm_index"]):
        return "NO_TPM_MATCH"
    return "ACTIVE" if r["n_samples_active"] >= MIN_SAMPLES_ACTIVE else "NOT_EXPRESSED"


df_hgt_expr["expression_status"] = df_hgt_expr.apply(classify, axis=1)

# 6) Save
front = ["Genome", "Protein", "matched_id", "matched_via", "expression_status",
         "mean_tpm", "max_tpm", "n_samples_active", "in_BGC_region", "bgc_region_id"]
front = [c for c in front if c in df_hgt_expr.columns]
df_hgt_expr = df_hgt_expr[front + [c for c in df_hgt_expr.columns if c not in front]]

out_hgt_all = f"{OUTPUT_DIR}/hgt_gene_expression_detailed.tsv"
out_hgt_active = f"{OUTPUT_DIR}/hgt_genes_active.tsv"
df_hgt_expr.to_csv(out_hgt_all, sep="\t", index=False)
df_active = df_hgt_expr[df_hgt_expr["expression_status"] == "ACTIVE"].sort_values("max_tpm", ascending=False)
df_active.to_csv(out_hgt_active, sep="\t", index=False)

# 7) Console summary
print("\nExpression status of HGT genes:")
print(df_hgt_expr["expression_status"].value_counts().to_string())
print(f"\n(ACTIVE = TPM > {TPM_THRESHOLD} in >= {MIN_SAMPLES_ACTIVE} sample(s))")

for col in ("HGT_Category", "Pangenome_Category"):
    if col in df_hgt_expr.columns:
        print(f"\nExpression status by {col}:")
        print(pd.crosstab(df_hgt_expr[col].fillna("NA"), df_hgt_expr["expression_status"]).to_string())

n_bgc_hgt = int(df_hgt_expr["in_BGC_region"].sum())
n_bgc_active = int(((df_hgt_expr["in_BGC_region"]) & (df_hgt_expr["expression_status"] == "ACTIVE")).sum())
print(f"\nHGT genes inside BGC regions: {n_bgc_hgt} ({n_bgc_active} active)")

show_cols = [c for c in ["Protein", "matched_id", "mean_tpm", "max_tpm", "n_samples_active",
                         "Donor", "HGT_Category", "Pangenome_Category", "donor_species",
                         "Annotation_Product", "in_BGC_region"] if c in df_active.columns]
print("\nTop 20 active HGT genes (by max TPM):")
print(df_active[show_cols].head(20).round(2).to_string(index=False))

print(f"\nSaved all HGT genes with expression to: {out_hgt_all}")
print(f"Saved active HGT genes to:             {out_hgt_active}")


# ----------------- BGC OUTPUT (now with HGT columns) -----------------
# All IDs under which an HGT gene may occur, independent of whether it has a TPM match
hgt_key_set = set()
for _, r in df_hgt.iterrows():
    hgt_key_set.update(k for k, _ in candidate_keys(r))

if df_bgc_genes.empty:
    print("\nNo BGC genes extracted; skipping BGC expression tables.")
else:
    df_merged = pd.merge(df_bgc_genes, df_tpm, on="gene_id", how="left")
    df_merged["is_active (TPM>1)"] = df_merged["max_tpm"] > TPM_THRESHOLD
    df_merged["is_HGT"] = df_merged["gene_id"].map(norm_id).isin(hgt_key_set)
    # same activity definition as the HGT table above
    df_merged["is_HGT_active"] = df_merged["is_HGT"] & (df_merged["n_samples_active"] >= MIN_SAMPLES_ACTIVE)

    out_tsv = f"{OUTPUT_DIR}/bgc_gene_expression_detailed.tsv"
    df_merged.to_csv(out_tsv, sep="\t", index=False)
    print(f"\nSaved detailed BGC gene-level table to: {out_tsv}")

    print("\n" + "=" * 80)
    print(f"BGC ACTIVITY SUMMARY FOR {GENOME_ID}")
    print("=" * 80)

    summary_records = []
    for bgc_id, group in df_merged.groupby("bgc_id"):
        total_genes = len(group)
        active_genes = (group["max_tpm"] > TPM_THRESHOLD).sum()
        biosynth_genes = group[group["gene_kind"] == "biosynthetic"]
        active_biosynth = (biosynth_genes["max_tpm"] > TPM_THRESHOLD).sum() if len(biosynth_genes) > 0 else 0

        avg_tpm = group["mean_tpm"].mean()
        max_tpm = group["max_tpm"].max()
        status = "ACTIVE" if active_biosynth > 0 or active_genes / total_genes >= 0.5 else "SILENT / WEAK"

        hgt_in_bgc = group[group["is_HGT"]]
        summary_records.append({
            "BGC_ID": bgc_id,
            "Product": group["bgc_product"].iloc[0],
            "Category": group["bgc_category"].iloc[0],
            "Total_Genes": total_genes,
            "Active_Genes": active_genes,
            "Biosynthetic_Genes": len(biosynth_genes),
            "Active_Biosynthetic": active_biosynth,
            "Mean_BGC_TPM": round(avg_tpm, 2),
            "Max_Gene_TPM": round(max_tpm, 2),
            "Status": status,
            "HGT_Genes": len(hgt_in_bgc),
            "Active_HGT_Genes": int(group["is_HGT_active"].sum()),
            "HGT_Gene_IDs": "; ".join(hgt_in_bgc["gene_id"].astype(str)) if len(hgt_in_bgc) else "-",
        })

    df_summary = pd.DataFrame(summary_records)
    out_summary_tsv = f"{OUTPUT_DIR}/bgc_activity_summary.tsv"
    df_summary.to_csv(out_summary_tsv, sep="\t", index=False)
    print(df_summary.to_string(index=False))
    print("=" * 80)
    print(f"BGCs containing >=1 HGT gene: {(df_summary['HGT_Genes'] > 0).sum()}/{len(df_summary)}")
    print(f"Saved BGC summary to: {out_summary_tsv}\n")


# ----------------- EXPRESSION BY GENE GROUP: % ACTIVE + MEDIAN TPM -----------------
from scipy.stats import fisher_exact, mannwhitneyu

df_tpm["is_active"] = df_tpm["n_samples_active"] >= MIN_SAMPLES_ACTIVE

# Gene groups on the TPM table (HGT and BGC can overlap; background = neither)
hgt_idx = set(df_hgt["tpm_index"].dropna().astype(int))
bgc_idx = {tpm_lookup[k] for k in bgc_key_to_region if k in tpm_lookup}
df_tpm["is_HGT_gene"] = df_tpm.index.isin(hgt_idx)
df_tpm["is_BGC_gene"] = df_tpm.index.isin(bgc_idx)
df_tpm["is_background"] = ~(df_tpm["is_HGT_gene"] | df_tpm["is_BGC_gene"])

n_overlap = int((df_tpm["is_HGT_gene"] & df_tpm["is_BGC_gene"]).sum())
print("\n" + "=" * 100)
print(f"GENE ACTIVITY BY GROUP FOR {GENOME_ID}  (active = TPM > {TPM_THRESHOLD} in >= {MIN_SAMPLES_ACTIVE} sample(s))")
print("=" * 100)
print(f"HGT genes in TPM table: {int(df_tpm['is_HGT_gene'].sum())}/{len(df_hgt)} | "
      f"BGC genes in TPM table: {int(df_tpm['is_BGC_gene'].sum())}/{len(bgc_key_to_region)} | "
      f"HGT genes that are also BGC genes: {n_overlap}")

groups = [
    ("All genes",        pd.Series(True, index=df_tpm.index)),
    ("HGT genes",        df_tpm["is_HGT_gene"]),
    ("BGC genes",        df_tpm["is_BGC_gene"]),
    ("Background genes", df_tpm["is_background"]),
]
bg_mask = df_tpm["is_background"]
bg_active = int(df_tpm.loc[bg_mask, "is_active"].sum())
bg_inactive = int(bg_mask.sum()) - bg_active

group_rows = []
for name, mask in groups:
    sub = df_tpm[mask]
    n_g = len(sub)
    n_act = int(sub["is_active"].sum())
    row = {
        "Group": name,
        "Genes": n_g,
        "Active_Genes": n_act,
        "Percent_Active": round(100 * n_act / n_g, 2) if n_g else np.nan,
        "Median_Mean_TPM": round(sub["mean_tpm"].median(), 3) if n_g else np.nan,
        "Median_Mean_TPM_Active_Only": round(sub.loc[sub["is_active"], "mean_tpm"].median(), 3) if n_act else np.nan,
        "Fisher_p_vs_Background": np.nan,
        "MannWhitney_p_vs_Background": np.nan,
    }
    if name in ("HGT genes", "BGC genes") and n_g > 0 and bg_mask.sum() > 0:
        _, row["Fisher_p_vs_Background"] = fisher_exact([[n_act, n_g - n_act], [bg_active, bg_inactive]])
        _, row["MannWhitney_p_vs_Background"] = mannwhitneyu(sub["mean_tpm"], df_tpm.loc[bg_mask, "mean_tpm"],
                                                              alternative="two-sided")
    group_rows.append(row)

df_groups = pd.DataFrame(group_rows)
out_groups = f"{OUTPUT_DIR}/expression_group_summary.tsv"
df_groups.to_csv(out_groups, sep="\t", index=False)
print(df_groups.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print("=" * 100)
print("Median_Mean_TPM = median over genes of each gene's mean TPM across samples.")

out_gene_groups = f"{OUTPUT_DIR}/gene_expression_groups.tsv"
df_tpm[["gene_id", "mean_tpm", "max_tpm", "n_samples_active", "is_active",
        "is_HGT_gene", "is_BGC_gene", "is_background"]].to_csv(out_gene_groups, sep="\t", index=False)
print(f"Saved group summary to:   {out_groups}")
print(f"Saved per-gene groups to: {out_gene_groups}")


def p_stars(p):
    if pd.isna(p):
        return ""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


# Figure: (A) expression distribution with medians, (B) % active genes
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plot_groups = [("HGT genes", "is_HGT_gene", "#C44E52"),
                   ("BGC genes", "is_BGC_gene", "#55A868"),
                   ("Background genes", "is_background", "#8c8c8c")]
    stats_by_name = df_groups.set_index("Group")
    labels = [f"{n}\n(n = {int(df_tpm[c].sum()):,})" for n, c, _ in plot_groups]

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(11, 5), gridspec_kw={"width_ratios": [1.4, 1]})

    # Panel A: log10(mean TPM + 1); median of the log values = log of the median
    data = [np.log10(df_tpm.loc[df_tpm[c], "mean_tpm"] + 1) for _, c, _ in plot_groups]
    bp = axA.boxplot(data, patch_artist=True, showfliers=False, widths=0.6,
                     medianprops=dict(color="black", linewidth=2.2))
    for patch, (_, _, col) in zip(bp["boxes"], plot_groups):
        patch.set_facecolor(col)
        patch.set_alpha(0.85)
    ymax = max(cap.get_ydata()[0] for cap in bp["caps"])
    axA.set_ylim(0, ymax * 1.35)
    for i, (name, c, _) in enumerate(plot_groups, start=1):
        med = stats_by_name.loc[name, "Median_Mean_TPM"]
        star = p_stars(stats_by_name.loc[name, "MannWhitney_p_vs_Background"])
        axA.text(i, ymax * 1.30, f"median = {med:.1f} TPM" + (f"\n{star}" if star else ""),
                 ha="center", va="top", fontsize=10)
    axA.set_xticklabels(labels)
    axA.set_ylabel(r"Gene expression, $\log_{10}$(mean TPM + 1)", fontsize=12, fontweight="bold")
    axA.set_title("A", loc="left", fontweight="bold", fontsize=14)

    # Panel B: percentage of active genes
    pct = [stats_by_name.loc[n, "Percent_Active"] for n, _, _ in plot_groups]
    bars = axB.bar(range(3), pct, color=[col for _, _, col in plot_groups], edgecolor="black", alpha=0.85)
    for i, (name, _, _) in enumerate(plot_groups):
        star = p_stars(stats_by_name.loc[name, "Fisher_p_vs_Background"])
        axB.text(i, pct[i] + 1, f"{pct[i]:.1f}%" + (f"\n{star}" if star else ""), ha="center", va="bottom", fontsize=10)
    axB.set_xticks(range(3))
    axB.set_xticklabels(labels)
    axB.set_ylim(0, min(100, max(pct) * 1.25 + 5))
    axB.set_ylabel(f"Active genes (%)", fontsize=12, fontweight="bold")
    axB.set_title("B", loc="left", fontweight="bold", fontsize=14)

    plt.tight_layout()
    out_plot = f"{OUTPUT_DIR}/expression_by_gene_group.png"
    plt.savefig(out_plot, dpi=300, bbox_inches="tight")
    print(f"Saved figure to:          {out_plot}")
except Exception as e:
    print(f"Note: figure skipped ({e})")
