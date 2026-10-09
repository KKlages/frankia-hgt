#!/usr/bin/env python3
"""
cluster_hgt_summary.py

Answers two reviewer-style questions (K. Pawlowski, comments on v1.0):
  1. Are the donor-unresolved foreign HGT genes evenly distributed over the four clusters?
  2. How does HGT load compare between clusters once genome size is accounted for
     (foreign HGT genes per Mb and per 1,000 coding sequences)?

Inputs
  --classified  category_tables/hgt_classified.csv (Genome, hgt_class)
  --clusters    109-genome cluster file (accession, colour, cluster)
  --checkm2     CheckM2 quality_report.tsv (Genome_Size only with --extended_output)
  --fna-dir     genome assemblies; used for genome size when CheckM2 has no Genome_Size
  --faa-dir     one <genome>.faa per Frankia genome (number of coding sequences)
Outputs
  hgt_load_per_genome.tsv    per genome: cluster, size (Mb), CDS, foreign HGT genes (external,
                             unresolved), HGT per Mb, HGT per 1,000 CDS
  hgt_load_per_cluster.tsv   per cluster: genomes, totals, share unresolved, median (range) per Mb
  Printed: Kruskal-Wallis test of HGT per Mb across clusters and a chi-square test of the
  unresolved share across clusters.
"""

import argparse
import re
from pathlib import Path

import pandas as pd
from scipy.stats import chi2_contingency, kruskal

ORDER = ["Frankia", "Protofrankia", "Parafrankia", "Pseudofrankia"]
LABEL = {"Frankia": "Frankia s. str.", "Protofrankia": "Ca. Protofrankia"}


def base(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


def genome_sizes(checkm2=None, fna_dir=None):
    """Genome size in Mb per genome: from the CheckM2 report if it has a Genome_Size column
    (only with --extended_output), otherwise summed from the nucleotide FASTA files in fna_dir, either directly in it or one level
    down in per-genome folders (Bakta: <genome>/<genome>.fna; .ffn files are ignored)."""
    import gzip
    sizes = {}
    if checkm2:
        q = pd.read_csv(checkm2, sep="\t")
        low = {c.lower(): c for c in q.columns}
        if "genome_size" in low:
            sizes = dict(zip(q[low["name"]].map(base), q[low["genome_size"]] / 1e6))
        else:
            print("Note: the CheckM2 report has no Genome_Size column (it was run without --extended_output); "
                  + ("summing the assemblies in --fna-dir instead" if fna_dir else "give --fna-dir to get genome sizes"))
    if not sizes and fna_dir:
        exts = (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz")
        root = Path(fna_dir)
        found = {}                                   # genome -> list of FASTA files
        for p in sorted(root.rglob("*")):
            ext = next((e for e in exts if p.name.endswith(e)), None)
            if not ext or not p.is_file() or len(p.relative_to(root).parts) > 2:
                continue
            gid = p.parent.name if p.parent != root else p.name[: -len(ext)]   # Bakta: <genome>/<genome>.fna
            found.setdefault(base(gid), []).append((p, ext))
        for g, files in found.items():
            if len(files) > 1:
                same = [f for f in files if base(f[0].name[: -len(f[1])]) == g]
                print(f"  {g}: {len(files)} FASTA files, using {(same or files)[0][0].name}")
                files = same or files
            p, ext = files[0]
            opener = gzip.open if ext.endswith(".gz") else open
            with opener(p, "rt") as fh:
                n = sum(len(line.strip()) for line in fh if not line.startswith(">"))
            sizes[g] = n / 1e6
        print(f"Genome sizes from {len(sizes)} assemblies under {fna_dir}")
    return sizes


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--classified", default="category_tables/hgt_classified.csv")
    ap.add_argument("--clusters", default="clusters_final_109.txt")
    ap.add_argument("--checkm2", help="CheckM2 quality_report.tsv (genome size only if run with --extended_output)")
    ap.add_argument("--fna-dir", help="folder with the genome assemblies (.fna/.fa/.fasta, optionally .gz)")
    ap.add_argument("--faa-dir", default="/data/kilian/stockholm_internship/paper_run/database/frankia_faas")
    a = ap.parse_args()

    clusters = {base(l.split()[0]): l.split()[-1] for l in open(a.clusters) if l.strip()}
    size = genome_sizes(a.checkm2, a.fna_dir)
    if not size:
        raise SystemExit("No genome sizes: give --fna-dir (or a CheckM2 report with Genome_Size).")
    cds = {base(p.stem): sum(1 for l in open(p) if l.startswith(">")) for p in Path(a.faa_dir).glob("*.faa")}

    d = pd.read_csv(a.classified, low_memory=False, usecols=["Genome", "hgt_class"])
    d["g"] = d["Genome"].map(base)
    counts = d.pivot_table(index="g", columns="hgt_class", aggfunc="size", fill_value=0)

    rows = []
    for g, c in clusters.items():
        ext = int(counts.at[g, "foreign_external"]) if g in counts.index and "foreign_external" in counts else 0
        unr = int(counts.at[g, "foreign_unresolved"]) if g in counts.index and "foreign_unresolved" in counts else 0
        mb, n = size.get(g), cds.get(g)
        rows.append({"Genome": g, "Cluster": LABEL.get(c, c), "Size_Mb": round(mb, 2) if mb else None, "CDS": n,
                     "Foreign_HGT": ext + unr, "External_donor": ext, "Donor_unresolved": unr,
                     "HGT_per_Mb": round((ext + unr) / mb, 2) if mb else None,
                     "HGT_per_1000_CDS": round(1000 * (ext + unr) / n, 2) if n else None})
    t = pd.DataFrame(rows)
    missing = t[t["Size_Mb"].isna()]["Genome"].tolist()
    if missing:
        print(f"WARNING: no CheckM2 genome size for {len(missing)} genomes: {', '.join(missing)}")
    t.to_csv("hgt_load_per_genome.tsv", sep="\t", index=False)

    s = []
    for c in ORDER:
        sub = t[t["Cluster"] == LABEL.get(c, c)]
        s.append({"Cluster": LABEL.get(c, c), "Genomes": len(sub), "Genomes_with_HGT": int((sub["Foreign_HGT"] > 0).sum()),
                  "Foreign_HGT": int(sub["Foreign_HGT"].sum()), "External_donor": int(sub["External_donor"].sum()),
                  "Donor_unresolved": int(sub["Donor_unresolved"].sum()),
                  "Unresolved_share_%": round(100 * sub["Donor_unresolved"].sum() / max(sub["Foreign_HGT"].sum(), 1), 1),
                  "Median_HGT_per_Mb": round(sub["HGT_per_Mb"].median(), 2),
                  "Range_HGT_per_Mb": f"{sub['HGT_per_Mb'].min():.1f}-{sub['HGT_per_Mb'].max():.1f}",
                  "Median_HGT_per_1000_CDS": round(sub["HGT_per_1000_CDS"].median(), 2),
                  "Median_size_Mb": round(sub["Size_Mb"].median(), 2)})
    s = pd.DataFrame(s)
    s.to_csv("hgt_load_per_cluster.tsv", sep="\t", index=False)
    print(s.to_string(index=False))

    groups = [t.loc[t["Cluster"] == LABEL.get(c, c), "HGT_per_Mb"].dropna() for c in ORDER]
    H, p = kruskal(*groups)
    print(f"\nHGT per Mb across clusters: Kruskal-Wallis H = {H:.2f}, p = {p:.2g}")
    chi2, p2, dof, _ = chi2_contingency(s[["External_donor", "Donor_unresolved"]].to_numpy())
    print(f"Share of donor-unresolved genes across clusters: chi-square = {chi2:.1f} (df = {dof}), p = {p2:.2g}")
    print("Written: hgt_load_per_genome.tsv, hgt_load_per_cluster.tsv")


if __name__ == "__main__":
    main()
