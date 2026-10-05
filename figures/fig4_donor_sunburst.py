#!/usr/bin/env python3
"""
plot_donor_taxonomy_sunburst.py
----------------------------------
Sunburst visualization of confirmed HGT donor taxonomy:
  phylum (innermost) -> family (middle) -> genus (outermost)
Wedge angular width = Gene_Count. Colors are shaded by phylum so each
taxonomic "spoke" reads as one group across all three rings.

Small slices are collapsed at every level:
  - phyla   < MIN_PHYLUM_PCT of resolved total -> one gray "Other phyla" spoke
  - families < MIN_FAMILY_PCT (within their phylum) -> "Other"
  - genera  < MIN_GENUS_PCT (within their family) -> "Other"

Input:  donor_genus_taxonomy.csv (from resolve_donor_taxonomy_ncbi.py)
Output: donor_taxonomy_sunburst.png/.pdf
        donor_taxonomy_sunburst_hierarchy.csv (full data actually plotted)
"""

import colorsys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

# --- CONFIGURATION ---
INPUT_CSV = "donor_genus_taxonomy.csv"
OUTPUT_PNG = "donor_taxonomy_sunburst.png"
OUTPUT_PDF = "donor_taxonomy_sunburst.pdf"
OUTPUT_HIERARCHY_CSV = "donor_taxonomy_sunburst_hierarchy.csv"

MIN_PHYLUM_PCT = 3.0    # phyla below this % of resolved total -> collapsed into "Other phyla"
MIN_FAMILY_PCT = 3.0    # families below this % of resolved total -> "Other" (per phylum)
MIN_GENUS_PCT  = 1.5    # genera below this % of resolved total -> "Other" (per family)

RING_WIDTH = 0.28
R_INNER = 0.35   # phylum ring starts here (small hole in the center, like a donut)

OTHER_PHYLUM_LABEL = "Other phyla"
OTHER_PHYLUM_COLOR = "#B0B0B0"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "pdf.fonttype": 42,
    "figure.dpi": 150,
})

# Colorblind-friendlier categorical palette for phyla (extend if you have >8 phyla)
PHYLUM_PALETTE = [
    "#4C72B0", "#DD8452", "#55A868", "#C44E52",
    "#8172B2", "#937860", "#DA8BC3", "#8C8C8C",
]


def lighten(hex_color, amount):
    """amount in [0,1]: 0 = original color, 1 = white."""
    r, g, b = mcolors.to_rgb(hex_color)
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    l = l + (1 - l) * amount
    r2, g2, b2 = colorsys.hls_to_rgb(h, l, s)
    return (r2, g2, b2)


def main():
    print(f"Loading {INPUT_CSV}...")
    df = pd.read_csv(INPUT_CSV)

    resolved = df[df["Query_Status"] == "resolved"].copy()
    excluded = df[df["Query_Status"] != "resolved"]
    print(f"  -> {len(resolved)} resolved genera, {len(excluded)} excluded (unresolved NCBI query).")
    if len(excluded) > 0:
        print(f"  Excluded genera: {excluded['Donor_Genus'].tolist()}")
        print(f"  Genes in excluded genera (not shown in plot): {int(excluded['Gene_Count'].sum()):,}")

    resolved["phylum"] = resolved["phylum"].fillna("").replace("", "Unclassified phylum")
    resolved["family"] = resolved["family"].fillna("").replace("", "Incertae sedis")

    total = resolved["Gene_Count"].sum()
    resolved["pct_of_total"] = 100 * resolved["Gene_Count"] / total

    # --- Collapse small phyla into one "Other phyla" spoke (all three rings) ---
    phylum_totals_raw = resolved.groupby("phylum")["Gene_Count"].sum()
    small_phyla = set(phylum_totals_raw[100 * phylum_totals_raw / total < MIN_PHYLUM_PCT].index)
    print(f"\nCollapsing {len(small_phyla)} phyla below {MIN_PHYLUM_PCT}% into '{OTHER_PHYLUM_LABEL}':")
    for p in sorted(small_phyla, key=lambda x: -phylum_totals_raw[x]):
        print(f"    {p}: {int(phylum_totals_raw[p]):,} genes ({100 * phylum_totals_raw[p] / total:.2f}%)")

    resolved["phylum_plot"] = resolved["phylum"].apply(
        lambda p: OTHER_PHYLUM_LABEL if p in small_phyla else p
    )

    # --- Collapse small families into "Other" per phylum (skip collapsed phyla) ---
    fam_totals = resolved.groupby(["phylum_plot", "family"])["Gene_Count"].sum().reset_index()
    fam_totals["fam_pct"] = 100 * fam_totals["Gene_Count"] / total
    small_families = set(
        tuple(x) for x in fam_totals[fam_totals["fam_pct"] < MIN_FAMILY_PCT][["phylum_plot", "family"]].values
    )

    def family_plot(r):
        if r["phylum_plot"] == OTHER_PHYLUM_LABEL:
            return "Other"
        return "Other" if (r["phylum_plot"], r["family"]) in small_families else r["family"]

    def genus_plot(r):
        if r["phylum_plot"] == OTHER_PHYLUM_LABEL:
            return "Other"
        return "Other" if r["pct_of_total"] < MIN_GENUS_PCT else r["Donor_Genus"]

    resolved["family_plot"] = resolved.apply(family_plot, axis=1)
    resolved["genus_plot"] = resolved.apply(genus_plot, axis=1)

    # --- Aggregate to final plotting hierarchy ---
    hierarchy = (
        resolved.groupby(["phylum_plot", "family_plot", "genus_plot"])
        .agg(Gene_Count=("Gene_Count", "sum"))
        .reset_index()
        .rename(columns={"phylum_plot": "phylum", "family_plot": "family", "genus_plot": "genus"})
    )

    phylum_totals = hierarchy.groupby("phylum")["Gene_Count"].sum()
    hierarchy["phylum_total"] = hierarchy["phylum"].map(phylum_totals)
    hierarchy["family_total"] = hierarchy.groupby(["phylum", "family"])["Gene_Count"].transform("sum")
    hierarchy["phylum_is_other"] = (hierarchy["phylum"] == OTHER_PHYLUM_LABEL).astype(int)
    hierarchy["family_is_other"] = (hierarchy["family"] == "Other").astype(int)
    hierarchy["genus_is_other"] = (hierarchy["genus"] == "Other").astype(int)

    # Order: named phyla by total desc, "Other phyla" last; same idea for families/genera
    hierarchy = hierarchy.sort_values(
        by=["phylum_is_other", "phylum_total", "phylum", "family_is_other", "family_total",
            "family", "genus_is_other", "Gene_Count"],
        ascending=[True, False, True, True, False, True, True, False],
    ).reset_index(drop=True)

    hierarchy["pct_of_total"] = (100 * hierarchy["Gene_Count"] / total).round(2)
    hierarchy[["phylum", "family", "genus", "Gene_Count", "pct_of_total"]].to_csv(
        OUTPUT_HIERARCHY_CSV, index=False
    )
    print(f"\n✅ Plotted hierarchy (post-collapsing) saved to: {OUTPUT_HIERARCHY_CSV}")
    print(hierarchy[["phylum", "family", "genus", "Gene_Count", "pct_of_total"]].to_string(index=False))

    # --- Phylum colors (largest named phylum first; "Other phyla" is always gray) ---
    named_phyla = [p for p in phylum_totals.sort_values(ascending=False).index if p != OTHER_PHYLUM_LABEL]
    phylum_colors = {p: PHYLUM_PALETTE[i % len(PHYLUM_PALETTE)] for i, p in enumerate(named_phyla)}
    phylum_colors[OTHER_PHYLUM_LABEL] = OTHER_PHYLUM_COLOR
    if len(named_phyla) > len(PHYLUM_PALETTE):
        print(f"⚠️  {len(named_phyla)} phyla but only {len(PHYLUM_PALETTE)} palette colors — some will repeat.")

    # ── BUILD RING DATA (order already fixed by the sort above) ────────────────
    genus_vals = hierarchy["Gene_Count"].tolist()
    genus_labels = hierarchy["genus"].tolist()

    fam_grouped = hierarchy.groupby(["phylum", "family"], sort=False)["Gene_Count"].sum()
    fam_vals = fam_grouped.tolist()
    fam_labels = [f[1] for f in fam_grouped.index]

    phy_grouped = hierarchy.groupby("phylum", sort=False)["Gene_Count"].sum()
    phy_vals = phy_grouped.tolist()
    phy_labels = phy_grouped.index.tolist()

    # Colors: genus ring lightest, family ring medium, phylum ring base color
    genus_colors = []
    for _, row in hierarchy.iterrows():
        base = phylum_colors[row["phylum"]]
        amt = 0.55 if row["genus"] != "Other" else 0.75
        genus_colors.append(lighten(base, amt))

    fam_colors = []
    for phylum, family in fam_grouped.index:
        base = phylum_colors[phylum]
        amt = 0.25 if family != "Other" else 0.45
        fam_colors.append(lighten(base, amt))

    phy_colors = [phylum_colors[p] for p in phy_labels]

    # ── PLOT ─────────────────────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(11, 11), facecolor="white")
    ax.set_facecolor("white")

    r0, r1, r2, r3 = R_INNER, R_INNER + RING_WIDTH, R_INNER + 2 * RING_WIDTH, R_INNER + 3 * RING_WIDTH

    wedges0, _ = ax.pie(
        phy_vals, radius=r1, colors=phy_colors,
        wedgeprops=dict(width=r1 - r0, edgecolor="white", linewidth=1.2),
        startangle=90, counterclock=False,
    )
    wedges1, _ = ax.pie(
        fam_vals, radius=r2, colors=fam_colors,
        wedgeprops=dict(width=r2 - r1, edgecolor="white", linewidth=1.0),
        startangle=90, counterclock=False,
    )
    wedges2, _ = ax.pie(
        genus_vals, radius=r3, colors=genus_colors,
        wedgeprops=dict(width=r3 - r2, edgecolor="white", linewidth=0.8),
        startangle=90, counterclock=False,
    )

    # --- Labels (radial rotation for narrow wedges to reduce overlap) ---
    def add_ring_labels(wedges, values, labels, radius, min_pct_to_label, fontsize,
                        weight="normal", radial_below_pct=None):
        for w, val, lab in zip(wedges, values, labels):
            pct = 100 * val / total
            if pct < min_pct_to_label:
                continue
            ang = (w.theta2 + w.theta1) / 2
            x, y = radius * np.cos(np.radians(ang)), radius * np.sin(np.radians(ang))
            rot = 0
            if radial_below_pct is not None and pct < radial_below_pct:
                rot = ang if -90 <= ((ang + 180) % 360 - 180) <= 90 else ang + 180
            ax.text(x, y, lab, ha="center", va="center", fontsize=fontsize,
                    fontweight=weight, rotation=rot, rotation_mode="anchor", color="#1a1a1a")

    add_ring_labels(wedges0, phy_vals, phy_labels, (r0 + r1) / 2,
                    min_pct_to_label=0, fontsize=11, weight="bold", radial_below_pct=10)
    add_ring_labels(wedges1, fam_vals, fam_labels, (r1 + r2) / 2,
                    min_pct_to_label=MIN_FAMILY_PCT, fontsize=8, radial_below_pct=8)
    add_ring_labels(wedges2, genus_vals, genus_labels, (r2 + r3) / 2,
                    min_pct_to_label=MIN_GENUS_PCT, fontsize=7.5, radial_below_pct=100)

    ax.text(0, 0, f"{int(total):,}\ngenes taxonomically\nresolved",
            ha="center", va="center", fontsize=11, fontweight="bold", color="#333333")

    ax.set_aspect("equal")
    ax.set_title(
        "Taxonomic origin of confirmed foreign HGT donors\n"
        f"(phylum \u2192 family \u2192 genus; slices below {MIN_PHYLUM_PCT}% / {MIN_FAMILY_PCT}% / "
        f"{MIN_GENUS_PCT}% collapsed to \"Other\")",
        fontsize=13, fontweight="bold", pad=20,
    )

    plt.tight_layout()
    plt.savefig(OUTPUT_PNG, dpi=300, bbox_inches="tight")
    plt.savefig(OUTPUT_PDF, bbox_inches="tight")
    print(f"\n✅ Sunburst saved: {OUTPUT_PNG} | {OUTPUT_PDF}")


if __name__ == "__main__":
    main()
