#!/usr/bin/env python3
"""
make_checkm2_vs_hgt_count.py
-----------------------------
Per-genome table: CheckM2 quality + genome size (CDS count) + confirmed
foreign HGT count. Genomes absent from final_hgt_table.csv get HGT_Count = 0
(no row = no confirmed transfer, not missing data).

HGT definition: Total_Transfer_Probability >= --min-prob AND
Norm_Alien_Index_Family > 0.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

BASE = Path("/data/kilian/stockholm_internship/paper_run")


def norm(g):
    """'GCF_000685765.2' -> 'GCF_000685765'; trailing underscores dropped."""
    return str(g).strip().rstrip("_").split(".")[0]


class Lookup:
    """Maps any spelling of a genome name to its canonical roster name."""
    def __init__(self, names):
        self.exact = set(names)
        self.by_norm, self.clash = {}, set()
        for n in names:
            k = norm(n)
            if k in self.by_norm:
                self.clash.add(k)
            self.by_norm[k] = n

    def __call__(self, name):
        name = str(name).strip()
        if name in self.exact:
            return name
        k = norm(name)
        if k in self.by_norm and k not in self.clash:
            return self.by_norm[k]
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--checkm2", default=str(BASE / "database/checkm2_out/quality_report.tsv"))
    ap.add_argument("--roster", default=str(BASE / "phylogeny_part/complete_genomes.txt"))
    ap.add_argument("--hgt-table", default=str(BASE / "phylogeny_part/category_tables/final_hgt_table.csv"))
    ap.add_argument("--faa-dir", default=str(BASE / "database/frankia_faas"))
    ap.add_argument("--out", default=str(BASE / "phylogeny_part/category_tables/checkm2_vs_hgt_count.csv"))
    ap.add_argument("--min-prob", type=float, default=0.30)
    a = ap.parse_args()

    # 1. Roster (the 109 genomes)
    roster = [l.strip() for l in open(a.roster) if l.strip() and not l.startswith("#")]
    if len(set(roster)) != len(roster):
        sys.exit("❌ Duplicate names in the roster file.")
    match = Lookup(roster)
    if match.clash:
        print(f"⚠️  Roster names that collapse to the same version-stripped key: {sorted(match.clash)} "
              f"(those are only matched exactly)")
    print(f"Roster: {len(roster)} genomes")

    # 2. CheckM2
    qc = pd.read_csv(a.checkm2, sep="\t").rename(columns={"Name": "Genome"})
    qc["Canon"] = qc["Genome"].map(match)
    bad = qc[qc["Canon"].isna()]
    if len(bad):
        print(f"⚠️  {len(bad)} CheckM2 row(s) not in the roster, ignored: {bad['Genome'].tolist()}")
    qc = qc.dropna(subset=["Canon"])
    if qc["Canon"].duplicated().any():
        sys.exit(f"❌ Several CheckM2 rows map to the same genome: {qc[qc['Canon'].duplicated(keep=False)]['Genome'].tolist()}")
    qc = qc.set_index("Canon")[["Completeness", "Contamination"]]
    missing_qc = [g for g in roster if g not in qc.index]
    if missing_qc:
        print(f"⚠️  Roster genomes without CheckM2 values: {missing_qc}")

    tab = pd.DataFrame(index=pd.Index(roster, name="Genome")).join(qc)

    # 3. Genome size = number of proteins in the proteome FASTA
    faa = {}
    for p in sorted(Path(a.faa_dir).glob("*.faa")):
        g = match(p.stem)
        if g is None:
            print(f"  ℹ️  {p.name}: no roster match, skipped")
        elif g in faa:
            print(f"⚠️  {p.name} and {faa[g].name} both map to {g}; keeping the first")
        else:
            faa[g] = p

    def count_cds(p):
        with open(p) as fh:
            return sum(1 for line in fh if line.startswith(">"))

    tab["N_CDS"] = [count_cds(faa[g]) if g in faa else float("nan") for g in tab.index]
    no_faa = [g for g in tab.index if g not in faa]
    if no_faa:
        print(f"⚠️  No proteome file found for: {no_faa}")

    # 4. Confirmed foreign HGT genes per genome
    hgt = pd.read_csv(a.hgt_table, low_memory=False,
                      usecols=["Genome", "Protein", "Total_Transfer_Probability", "Norm_Alien_Index_Family"])
    for c in ["Total_Transfer_Probability", "Norm_Alien_Index_Family"]:
        hgt[c] = pd.to_numeric(hgt[c], errors="coerce")
    conf = hgt[(hgt["Total_Transfer_Probability"] >= a.min_prob) & (hgt["Norm_Alien_Index_Family"] > 0)].copy()
    conf["Canon"] = conf["Genome"].map(match)
    unk = conf[conf["Canon"].isna()]
    if len(unk):
        print(f"⚠️  {len(unk)} confirmed HGT genes belong to genomes not in the roster: "
              f"{sorted(unk['Genome'].unique())}")
    counts = conf.dropna(subset=["Canon"]).groupby("Canon")["Protein"].nunique()
    tab["HGT_Count"] = counts.reindex(tab.index).fillna(0).astype(int)
    tab["HGT_per_1000_CDS"] = (1000 * tab["HGT_Count"] / tab["N_CDS"]).round(3)

    tab.reset_index().to_csv(a.out, index=False)
    print(f"\n✅ Saved {len(tab)} genomes to {a.out}")
    print(f"   Total confirmed foreign HGT genes : {int(tab['HGT_Count'].sum()):,}")
    print(f"   Genomes with HGT_Count == 0       : {int((tab['HGT_Count'] == 0).sum())}")
    print(f"   Median HGT genes / genome         : {tab['HGT_Count'].median():.0f}")


if __name__ == "__main__":
    main()
