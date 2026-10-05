#!/usr/bin/env python3
"""
fix_family_ai.py  (v2)

Recomputes Norm_Alien_Index_Family for all candidates, fixing three problems in
calculate_family_ai.py:

1. Ingroup: Frankia genomes were recognised by exact names from folder names and
   donors_with_folder.txt, which missed GCF_977968765 (proteome file without a
   version suffix); its hits counted as OUTGROUP. Here the ingroup is the set of
   genomes in --frankia-dir, compared without version suffixes.
2. Self-hit: only an exact ID match was accepted. Here the self-hit is recognised
   by genome and locus tag. If a family file has no self-hit (possible when more
   than 300 hits score at least as high), the self-bitscore comes from a DIAMOND
   alignment of the protein against itself (--sensitive, as in the original runs).
3. Missing family files: for candidates without <protein>_blast.tsv, the family
   search of 09_08 is repeated (query against species_trees/<genome>/universe.dmnd,
   --sensitive, E-value 1e-5, up to 300 targets). New files are written to
   --rerun-dir; cleaned_hgt_data is not modified.

Inputs
  --table        merged table (Genome, Protein, Norm_Alien_Index, Norm_Alien_Index_Family, ...)
  --cleaned-dir  cleaned_hgt_data/<genome>/Targeted_Gene_Families/<protein>_blast.tsv
  --tree-dir     species_trees/<genome>/universe.dmnd
  --frankia-dir  one <genome>.faa per Frankia genome (ingroup and protein sequences)
Outputs
  <table>_famai_fixed.csv     table with Norm_Alien_Index_Family recomputed
                              (old values in Norm_Alien_Index_Family_previous)
  family_ai_fixed_genes.tsv   one row per candidate: old and new value, best ingroup genome,
                              source of the family hits and of the self-bitscore

Usage
  python fix_family_ai.py --table alerax_donor_transfer_summary_with_pangenome_bgc_family_ai.csv
"""

import argparse
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path("/data/kilian/stockholm_internship/paper_run")
OUTGROUP = "GCF_000585375"                       # Cryptosporangium arvum
GENERA = ("frankia", "protofrankia", "parafrankia", "pseudofrankia")
OUTFMT = ["6", "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
          "qstart", "qend", "sstart", "send", "evalue", "bitscore", "stitle"]


def base(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


def tokens(seq_id):
    return seq_id.replace("__", "|").split("|")


def read_proteins(faa, wanted, genome):
    """Yields (protein_id, sequence) for the wanted locus tags of one proteome."""
    prot, seq = None, []
    for line in open(faa):
        if line.startswith(">"):
            if prot:
                yield prot, "".join(seq)
            pid = tokens(line[1:].split()[0])[-1]
            prot, seq = (pid if pid in wanted else None), []
        elif prot:
            seq.append(line.strip())
    if prot:
        yield prot, "".join(seq)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default="alerax_donor_transfer_summary_with_pangenome_bgc_family_ai.csv")
    ap.add_argument("--cleaned-dir", default=str(BASE / "phylogeny_part/cleaned_hgt_data"))
    ap.add_argument("--tree-dir", default=str(BASE / "phylogeny_part/species_trees"))
    ap.add_argument("--frankia-dir", default=str(BASE / "database/frankia_faas"))
    ap.add_argument("--rerun-dir", default="family_blast_rerun")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    if shutil.which("diamond") is None:
        print("WARNING: diamond not found in PATH; missing files and self-alignments cannot be redone.")
    frankia = {base(p.stem) for p in Path(a.frankia_dir).glob("*.faa")}
    d = pd.read_csv(a.table, low_memory=False)
    ai_init = pd.to_numeric(d["Norm_Alien_Index"], errors="coerce")
    old = pd.to_numeric(d["Norm_Alien_Index_Family"], errors="coerce")
    new = old.copy()
    todo = d.index[ai_init > 0]
    print(f"Recomputing the family-level AI for {len(todo):,} candidates ({int(old[todo].isna().sum())} currently empty)")

    def is_ingroup(s_genome, stitle):
        st = stitle.lower()
        if "cryptosporangium" in st or base(s_genome) == OUTGROUP:
            return False
        return base(s_genome) in frankia or any(g in st for g in GENERA)

    def score(path, genome, protein, r):
        selfs = []
        for line in open(path):
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            try:
                bits = float(p[11])
            except ValueError:
                continue
            t = tokens(p[1])
            if base(t[0]) == base(genome) and protein in t:          # the query itself
                selfs.append(bits)
            elif is_ingroup(t[0], p[12] if len(p) > 12 else ""):
                if bits > r["bs_in"]:
                    r["bs_in"], r["best_ingroup_genome"] = bits, t[0]
            else:
                r["bs_out"] = max(r["bs_out"], bits)
        if selfs:
            r["bs_self"], r["self_source"] = max(selfs), "family hits"

    res = {}
    for i in todo:
        genome, protein = str(d.at[i, "Genome"]).strip(), str(d.at[i, "Protein"]).strip()
        r = {"Genome": genome, "Protein": protein, "previous": old.at[i], "bs_self": np.nan,
             "bs_in": 0.0, "bs_out": 0.0, "best_ingroup_genome": "", "hits_source": "", "self_source": ""}
        f = Path(a.cleaned_dir) / genome / "Targeted_Gene_Families" / f"{protein}_blast.tsv"
        if f.is_file():
            r["hits_source"] = "family file"
            score(f, genome, protein, r)
        res[i] = r

    # 3. repeat the family search for candidates without a family file
    missing = [i for i, r in res.items() if not r["hits_source"]]
    if missing and shutil.which("diamond"):
        print(f"Repeating the family search for {len(missing)} candidates without a family file")
        by_genome = {}
        for i in missing:
            by_genome.setdefault(res[i]["Genome"], {})[res[i]["Protein"]] = i
        for genome, prots in by_genome.items():
            db = Path(a.tree_dir) / genome / "universe.dmnd"
            faa = Path(a.frankia_dir) / f"{genome}.faa"
            if not faa.is_file():
                faa = next(Path(a.frankia_dir).glob(f"{base(genome)}*.faa"), faa)
            if not db.is_file() or not faa.is_file():
                print(f"  {genome}: universe.dmnd or proteome not found, skipped")
                continue
            outdir = Path(a.rerun_dir) / genome
            outdir.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory() as tmp:
                q = Path(tmp) / "q.faa"
                with open(q, "w") as fh:
                    for prot, seq in read_proteins(faa, set(prots), genome):
                        fh.write(f">{genome}|{prot}\n{seq}\n")
                hits = Path(tmp) / "hits.tsv"
                subprocess.run(["diamond", "blastp", "-d", str(db), "-q", str(q), "-o", str(hits),
                                "--outfmt", *OUTFMT, "--max-target-seqs", "300", "--evalue", "1e-5",
                                "--sensitive", "--threads", str(a.threads), "--quiet"], check=True)
                per = {}
                for line in open(hits):
                    per.setdefault(tokens(line.split("\t", 1)[0])[-1], []).append(line)
            for prot, i in prots.items():
                f = outdir / f"{prot}_blast.tsv"
                f.write_text("".join(per.get(prot, [])))
                res[i]["hits_source"] = "repeated search"
                score(f, genome, prot, res[i])

    # 2. self-alignment where no self-hit was found
    need = [i for i, r in res.items() if r["hits_source"] and np.isnan(r["bs_self"])]
    if need and shutil.which("diamond"):
        print(f"{len(need)} candidates need a DIAMOND self-alignment")
        with tempfile.TemporaryDirectory() as tmp:
            q = Path(tmp) / "q.faa"
            wanted = {(res[i]["Genome"], res[i]["Protein"]): i for i in need}
            with open(q, "w") as fh:
                for genome in {g for g, _ in wanted}:
                    faa = Path(a.frankia_dir) / f"{genome}.faa"
                    if not faa.is_file():
                        faa = next(Path(a.frankia_dir).glob(f"{base(genome)}*.faa"), faa)
                    if faa.is_file():
                        for prot, seq in read_proteins(faa, {p for g, p in wanted if g == genome}, genome):
                            fh.write(f">{genome}|{prot}\n{seq}\n")
            subprocess.run(["diamond", "makedb", "--in", str(q), "-d", f"{tmp}/q", "--quiet"], check=True)
            subprocess.run(["diamond", "blastp", "-d", f"{tmp}/q", "-q", str(q), "-o", f"{tmp}/self.tsv",
                            "--sensitive", "--max-target-seqs", "1", "--outfmt", "6", "qseqid", "sseqid", "bitscore",
                            "--threads", str(a.threads), "--quiet"], check=True)
            for line in open(f"{tmp}/self.tsv"):
                qid, sid, bits = line.split()
                if qid == sid:
                    g, prot = qid.split("|", 1)
                    i = wanted.get((g, prot))
                    if i is not None:
                        res[i]["bs_self"], res[i]["self_source"] = float(bits), "self-alignment"

    for i, r in res.items():
        if r["hits_source"] and r["bs_self"] > 0:
            new.at[i] = round((r["bs_out"] - r["bs_in"]) / r["bs_self"], 6)
            r["status"] = "recomputed"
        else:
            new.at[i] = np.nan
            r["status"] = "no family hits" if not r["hits_source"] else "no self-bitscore"
        r["Norm_Alien_Index_Family"] = new.at[i]

    rep = pd.DataFrame(res.values())
    rep.to_csv("family_ai_fixed_genes.tsv", sep="\t", index=False)
    d["Norm_Alien_Index_Family_previous"] = old
    d["Norm_Alien_Index_Family"] = new
    out = Path(a.table).with_name(Path(a.table).stem + "_famai_fixed.csv")
    d.to_csv(out, index=False)

    print("\n" + rep["status"].value_counts().to_string())
    print("\nSource of the family hits:\n" + rep["hits_source"].replace("", "none").value_counts().to_string())
    sign = lambda v: np.where(pd.isna(v), "missing", np.where(v > 0, "> 0", "<= 0"))
    print("\nFamily AI before (rows) and after (columns):")
    print(pd.crosstab(sign(rep["previous"]), sign(rep["Norm_Alien_Index_Family"]),
                      rownames=["before"], colnames=["after"]).to_string())
    print(f"\nCandidates whose best ingroup hit is GCF_977968765: "
          f"{int((rep['best_ingroup_genome'].map(base) == 'GCF_977968765').sum())}")
    print(f"Written: {out} and family_ai_fixed_genes.tsv")


if __name__ == "__main__":
    main()
