#!/usr/bin/env python3
"""
count_prevalence_matched.py

Compares the share of multi-gain orthogroups (Count) between
  foreign      orthogroups containing at least one of the 6,145 foreign HGT genes
  background   orthogroups without any AI-positive candidate
  negative     orthogroups whose candidates were reconciled without transfer support
at the SAME prevalence, i.e. within bins of the number of genomes an orthogroup
occurs in. Single-genome orthogroups are excluded: they can only have one gain.

Why prevalence matching: the Alien Index screen selects genes without close
Frankia homologs, i.e. families present in few genomes, and the number of gains
depends strongly on how many genomes carry a family. At fixed prevalence, more
gains means the carrying genomes are scattered across the tree rather than
clustered in one clade, which is the non-vertical signal Count can detect
independently of the gene trees used by AleRax.
"""

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.contingency_tables import StratifiedTable

# ── CONFIG ─────────────────────────────────────────────────────────────────────
BASE       = "/data/kilian/stockholm_internship/paper_run/phylogeny_part"
MASTER     = f"{BASE}/category_tables/hgt_classified.csv"
COUNT_FILE = f"{BASE}/count_results_1"
GENECOUNT  = "/data/kilian/stockholm_internship/paper_run/database/frankia_faas/OrthoFinder/Results_Aug26/Orthogroups/Orthogroups.GeneCount.tsv"   # edit
THR        = 0.30
MULTI      = 2.0   # same multi-gain threshold as the Methods
BINS       = [2, 3, 5, 9, 17, 33, 65, 110]   # prevalence bins: 2, 3-4, 5-8, 9-16, 17-32, 33-64, 65-109
# ───────────────────────────────────────────────────────────────────────────────


def as_bool(s):
    return s.astype(str).str.strip().str.lower().isin(["true", "1", "1.0", "yes"])


# ── gene status (same rules as count_controls.py) ──
d = pd.read_csv(MASTER, low_memory=False).dropna(subset=["Orthogroup"])
p_total = pd.to_numeric(d["Total_Transfer_Probability"], errors="coerce")
p_donor = pd.to_numeric(d["Donor_Transfer_Probability"], errors="coerce")
ai_fam = pd.to_numeric(d["Norm_Alien_Index_Family"], errors="coerce")
supported = p_total >= THR
relayed = supported & (ai_fam > 0) & (p_donor >= THR) & as_bool(d["Frankia_Donor"])
foreign = supported & (ai_fam > 0) & ~relayed
d["status"] = np.select([foreign, supported, p_total.notna()],
                        ["foreign", "other_candidate", "negative"], default="other_candidate")
print(f"Foreign HGT genes: {foreign.sum():,} (expected 6,145)")

# orthogroup status: foreign if any foreign gene; negative only if ALL candidates are negative
g = d.groupby("Orthogroup")["status"]
og_status = pd.Series("other_candidate", index=g.size().index)
og_status[g.apply(lambda s: (s == "foreign").any())] = "foreign"
og_status[g.apply(lambda s: (s == "negative").all())] = "negative"

# ── Count gains for all orthogroups ──
cnt = pd.read_csv(COUNT_FILE, sep="\t", comment="#", low_memory=False)
cnt.columns = [c.strip() for c in cnt.columns]
cnt = cnt.assign(Orthogroup=cnt["Family"].astype(str).str.strip(),
                 gains=pd.to_numeric(cnt["Gains"], errors="coerce"))[["Orthogroup", "gains"]]

# ── prevalence: number of genomes containing each orthogroup ──
gc = pd.read_csv(GENECOUNT, sep="\t")
genome_cols = [c for c in gc.columns if c not in ("Orthogroup", "Total")]
prev = pd.DataFrame({"Orthogroup": gc["Orthogroup"].astype(str),
                     "n_genomes": (gc[genome_cols].to_numpy() > 0).sum(axis=1)})

og = cnt.merge(prev, on="Orthogroup", how="inner")
og["group"] = og["Orthogroup"].map(og_status).fillna("background")
og["multi"] = og["gains"] > MULTI
og = og[og["n_genomes"] >= 2].copy()          # single-genome families can only have one gain
og["bin"] = pd.cut(og["n_genomes"], bins=BINS, right=False)
print(f"Orthogroups present in >= 2 genomes: {len(og):,}")
print(og["group"].value_counts().to_string(), "\n")


def compare(a, b):
    sub = og[og["group"].isin([a, b])]
    x, y = sub[sub.group == a]["multi"], sub[sub.group == b]["multi"]
    odds, p = fisher_exact([[x.sum(), (~x).sum()], [y.sum(), (~y).sum()]])
    print(f"{a} vs {b}, unmatched: {x.mean():.1%} (n={len(x):,}) vs {y.mean():.1%} (n={len(y):,}), "
          f"OR = {odds:.2f}, p = {p:.3g}")
    tables = []
    for b_, s in sub.groupby("bin", observed=True):
        xa, xb = s[s.group == a]["multi"], s[s.group == b]["multi"]
        print(f"    genomes {str(b_):<10} {a}: {xa.mean():6.1%} (n={len(xa):>5})   "
              f"{b}: {xb.mean():6.1%} (n={len(xb):>5})")
        if len(xa) and len(xb):
            t = np.array([[xa.sum(), (~xa).sum()], [xb.sum(), (~xb).sum()]], dtype=float)
            tables.append(t + 0.5 if (t == 0).any() else t)
    st = StratifiedTable(tables)
    print(f"  Matched for prevalence: Mantel-Haenszel OR = {st.oddsratio_pooled:.2f}, "
          f"p = {st.test_null_odds().pvalue:.3g}\n")


compare("foreign", "background")
compare("foreign", "negative")
compare("negative", "background")

core = og[og.n_genomes == 109]["gains"]
print("present in all 109 genomes:", core.describe(percentiles=[.5, .9]).round(3).to_dict())
for t in (1.05, 1.5, 2.0):
    print(f"gains > {t}: {(og.gains > t).mean():.1%} of orthogroups")
