#!/usr/bin/env python3
"""
make_supplement_tables.py

Builds the supplementary tables for the MBE submission.

Outputs (in --outdir)
  Supplementary_Tables.xlsx   one workbook: README sheet + sheets S1 to S6
  table_S3.tex                genome list (longtable) for the supplement PDF
  table_S5.tex                COG enrichment table for the supplement PDF (if --cog is given)

Sources
  S1  threshold sweep of candidates vs negative controls  (values from hallucination_check.py, below)
  S2  EuI1c expression per gene                            (--expression, output of 11_07_bgc_activity.py)
  S3  genome list                                          (--counts from fig3_hgt_per_genome.py,
                                                            --checkm2 quality_report.tsv, --clusters, --names)
  S4  per-gene inventory of all 11,794 candidates          (--classified, category_tables/hgt_classified.csv)
  S5  COG enrichment                                       (--cog, output of cog_enrichment.py)
  S6  Count gains by prevalence class                      (values from 07_05_count_prevalence_matched.py, below)
Missing optional inputs are skipped with a message.

Numbering: with --manuscript (and --manuscript-out / --supp-tex) the tables are numbered in the order of
their first citation, and the manuscript and supplement are renumbered to match. The run prints a
--numbering string; pass it in later runs so that the renumbered files are read correctly.

Usage
  python make_supplement_tables.py \
      --classified category_tables/hgt_classified.csv \
      --counts ../visualization/hgt_per_genome_counts.tsv \
      --checkm2 /path/to/checkm2/quality_report.tsv \
      --clusters clusters_109.txt --names ../visualization/genome_name_list.txt \
      --expression /path/to/11_07_output.tsv --cog /path/to/cog_enrichment_results.tsv
"""

import argparse
import re
from pathlib import Path

import pandas as pd

# ── S1: threshold sweep (hallucination_check.py, all 9,040 reconciled candidates vs 834 controls) ──
S1 = pd.DataFrame({
    "Threshold (P_total >=)": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
    "Candidates supported (%)": [92.7, 89.8, 87.0, 83.8, 79.0, 67.9, 46.8, 26.9, 18.5],
    "Controls supported (%)": [37.8, 32.9, 28.7, 23.9, 21.3, 18.3, 15.1, 11.4, 7.6],
    "Ratio (candidates / controls)": [2.45, 2.73, 3.04, 3.51, 3.70, 3.70, 3.09, 2.36, 2.44],
})
S1_NOTE = ("Candidates: 9,040 reconciled AI-positive candidates; controls: 834 BGC genes with AI_norm <= 0. "
           "Median transfer frequency 0.690 vs 0.030 (means 0.745 vs 0.260); one-sided Mann-Whitney U test "
           "p = 1.5e-212; common-language effect size 0.825.")

# ── S6: Count prevalence classes (07_05_count_prevalence_matched.py, MULTI = 2.0, >= 3 genomes) ──
S6 = pd.DataFrame({
    "Genomes per orthogroup": ["3-4", "5-8", "9-16", "17-32", "33-64", "65-109"],
    "Foreign HGT: orthogroups": [231, 208, 284, 288, 302, 655],
    "Foreign HGT: repeatedly gained (%)": [94.8, 95.7, 96.8, 91.0, 66.2, 13.0],
    "Negative: orthogroups": [40, 38, 40, 36, 23, 34],
    "Negative: repeatedly gained (%)": [42.5, 84.2, 97.5, 80.6, 60.9, 8.8],
    "Background: orthogroups": [3288, 2010, 1420, 851, 587, 1680],
    "Background: repeatedly gained (%)": [41.0, 57.6, 64.3, 68.0, 55.0, 7.3],
})
S6_NOTE = ("Repeatedly gained: more than two expected gains in Count. Orthogroups in fewer than three genomes are "
           "excluded. Mantel-Haenszel odds ratios stratified by prevalence class: foreign HGT vs background 4.86 "
           "(95% CI 4.18-5.65, p < 1e-16); foreign HGT vs negative 3.22 (2.15-4.82, p = 1.9e-10); "
           "negative vs background 2.19 (1.56-3.07, p = 6.0e-6).")

# ── S4: columns of the per-gene inventory (only those present are written) ──
S4_COLUMNS = [
    ("Genome", "Genome"), ("Protein", "Locus tag"), ("Annotation_Product", "Product"), ("Product", "Product"),
    ("Norm_Alien_Index", "AI (initial, normalized)"), ("Norm_Alien_Index_Family", "AI (family, normalized)"),
    ("Total_Transfer_Probability", "P_total"), ("Donor", "Best donor branch (AleRax)"),
    ("Donor_Transfer_Probability", "P_donor"), ("donor_class", "Donor class"),
    ("donor_species", "Donor species"), ("hgt_class", "HGT class"), ("foreign_hgt", "Foreign HGT gene"),
    ("intra_genus_transfer", "Intra-genus transfer"), ("Orthogroup", "Orthogroup"),
    ("Pangenome_Category", "Pangenome category"), ("BGC_Gene", "Inside BGC"),
]
S4_CLASS_HELP = {
    "foreign_external": "family AI > 0, P_total >= 0.30, single donor outside Frankia (P_donor >= 0.30)",
    "foreign_unresolved": "family AI > 0, P_total >= 0.30, no single donor branch",
    "foreign_frankia": "family AI > 0, P_total >= 0.30, donor is a Frankia branch",
    "foreign_not_supported": "family AI > 0, P_total < 0.30 or no gene tree",
    "native_external": "family AI <= 0, P_total >= 0.30, donor outside Frankia",
    "native_frankia": "family AI <= 0, P_total >= 0.30, donor is a Frankia branch",
    "native_unresolved": "family AI <= 0, P_total >= 0.30, no single donor branch",
    "native_not_supported": "family AI <= 0, P_total < 0.30 or no gene tree",
}
CLUSTER_ORDER = ["Frankia", "Protofrankia", "Parafrankia", "Pseudofrankia"]
ORDER_LOAD = ["Frankia s. str.", "Ca. Protofrankia", "Parafrankia", "Pseudofrankia"]
LOAD_TEX = {"Frankia s. str.": r"\textit{Frankia} s.\,str.", "Ca. Protofrankia": r"\textit{Ca.}~Protofrankia",
            "Parafrankia": r"\textit{Parafrankia}", "Pseudofrankia": r"\textit{Pseudofrankia}"}

# Supplementary tables under their current (old) numbers S1-S6. With --manuscript they are
# renumbered in the order of their first citation in the manuscript.
TABLE_KEYS = ["sweep", "expression", "genomes", "inventory", "cog", "count", "load", "bgcs"]   # fixed: labels tab:S1-S8, table_S3/S5/S7/S8.tex
CURRENT = list(TABLE_KEYS)       # what S1..S6 currently mean in the manuscript; set with --numbering
SHEET_TITLE = {"sweep": "threshold sweep", "expression": "EuI1c expression", "genomes": "genomes",
               "inventory": "gene inventory", "cog": "COG enrichment", "count": "Count prevalence",
               "load": "HGT load per cluster", "bgcs": "BGCs per genome"}
LIST_TEXT = {"sweep": "threshold sweep", "expression": "EuI1c BGC and HGT expression",
             "genomes": "genome list with accessions, CheckM2 statistics and genome sizes",
             "inventory": "per-gene HGT inventory", "cog": "COG enrichment",
             "count": r"\textit{Count} gains by prevalence class",
             "load": "HGT load per cluster and robustness to misbinned contigs",
             "bgcs": "BGCs per genome and category"}
CONTENTS_TEXT = {"sweep": "Transfer support of candidates and negative controls across thresholds",
                 "expression": r"Transcription of BGC genes and foreign HGT genes in \textit{P.~inefficax} EuI1c",
                 "genomes": r"The 109 \textit{Frankia} genomes analysed",
                 "inventory": "Per-gene inventory of all 11,794 candidates (Excel file)",
                 "cog": "COG functional category enrichment among foreign HGT genes",
                 "count": r"Repeated gains inferred by \textit{Count} by prevalence class",
                 "load": "HGT load per cluster, per genome and per 1,000 genes, and robustness to misbinned contigs",
                 "bgcs": "Number of BGCs per genome and category (Excel file)"}
REF_RE = re.compile(r"(Tables?(?:~|\s+))S([1-9])\b")


def citation_order(tex):
    """Table keys in the order of their first citation ('Table~S3', 'Table S3', 'Tables~S3') in the text."""
    first = {}
    for m in REF_RE.finditer(tex):
        i = int(m.group(2)) - 1
        if i < len(CURRENT):
            first.setdefault(CURRENT[i], m.start())
    order = sorted(first, key=first.get)
    missing = [k for k in CURRENT if k not in first]
    if missing:
        print(f"Note: never cited in the manuscript (placed last): {', '.join(f'S{CURRENT.index(k) + 1}' for k in missing)}")
    return order + missing


def renumber_manuscript(tex, new):
    """Renumbers all 'Table~S<n>' references in one pass and rewrites the list in 'Supplementary Material'."""
    old_to_new = {CURRENT.index(k) + 1: n for k, n in new.items()}
    tex, n_refs = REF_RE.subn(lambda m: f"{m.group(1)}S{old_to_new[int(m.group(2))]}", tex)
    order = sorted(new, key=new.get)
    listing = "Supplementary Tables~" + ", ".join(f"S{new[k]} ({LIST_TEXT[k]})" for k in order[:-1]) \
              + f" and S{new[order[-1]]} ({LIST_TEXT[order[-1]]})"
    sec = tex.find("{Supplementary Material}")                 # only rewrite the list in that section
    n_list = 0
    if sec >= 0:
        tail, n_list = re.subn(r"Supplementary Tables?~S\d.*?(?=;\s*Supplementary Fig|\.\s*\n)", lambda m: listing,
                               tex[sec:], count=1, flags=re.S)
        tex = tex[:sec] + tail
    print(f"Manuscript: {n_refs} table references renumbered; Supplementary Material list "
          + ("rewritten" if n_list else "NOT FOUND, update it by hand"))
    return tex


def reorder_supplement(tex, new):
    """Reorders the table blocks and the contents list of supplementary_material.tex."""
    old_to_new = {CURRENT.index(k) + 1: n for k, n in new.items()}
    blocks = {}
    for k in TABLE_KEYS:
        i = TABLE_KEYS.index(k) + 1
        m = (re.search(r"\\IfFileExists\{table_S" + str(i) + r"\.tex\}.*?\\end\{table\}\}", tex, flags=re.S)
             or re.search(r"\\begin\{table\}(?:(?!\\end\{table\}).)*?\\label\{tab:S" + str(i) + r"\}.*?\\end\{table\}",
                          tex, flags=re.S))
        if m:
            s0 = m.start()                       # include preceding page breaks and '% ---' separator lines
            while True:
                ls = tex.rfind("\n", 0, max(s0 - 1, 0)) + 1
                line = tex[ls:s0].strip()
                if s0 > 0 and (line in ("", "\\clearpage") or line.startswith("% ---")):
                    s0 = ls
                    if ls == 0:
                        break
                else:
                    break
            blocks[k] = (s0, m.end(), m.group(0))
    if not blocks:
        print("Supplement: no table blocks found")
        return tex
    for k in ("genomes", "cog", "load", "bgcs"):         # tables written by this script as table_S<i>.tex
        if k not in blocks and k in new:
            i = TABLE_KEYS.index(k) + 1
            block = (f"\\IfFileExists{{table_S{i}.tex}}{{\\input{{table_S{i}.tex}}}}{{%\n\\begin{{table}}[htbp]"
                     f"\\caption{{{CONTENTS_TEXT[k]}.}}\\label{{tab:S{i}}}\\end{{table}}}}")
            end = max(b[1] for b in blocks.values())
            tex = tex[:end] + "\n\n" + block + "\n" + tex[end:]
            blocks[k] = (end + 2, end + 2 + len(block), block)
            print(f"Supplement: added a block for the new table '{SHEET_TITLE[k]}'")
    start = min(b[0] for b in blocks.values())
    for k, (s0, s1, _) in sorted(blocks.items(), key=lambda kv: -kv[1][0]):     # remove from the end
        tex = tex[:s0] + tex[s1:]
    ordered = "\n\n".join("% " + "-" * 75 + "\n\\clearpage\n" + blocks[k][2] for k in sorted(blocks, key=new.get))
    tex = tex[:start].rstrip("\n") + "\n\n" + ordered + "\n\n" + tex[start:].lstrip("\n")
    items = "".join(f"\\item[Table S{new[k]}] {CONTENTS_TEXT[k]}\n" for k in sorted(new, key=new.get))
    tex = re.sub(r"(\\item\[Table S\d\][^\n]*\n)+", lambda m: items, tex, count=1)
    tex = re.sub(r"sheet S([1-9])\b", lambda m: f"sheet S{old_to_new.get(int(m.group(1)), int(m.group(1)))}", tex)
    tex = re.sub(r"(\\clearpage\s*){2,}", r"\\clearpage\n\n", tex)        # no repeated page breaks
    tex = re.sub(r"\n{3,}", "\n\n", tex)
    print(f"Supplement: {len(blocks)} table blocks reordered")
    return tex



def base(x):
    return re.sub(r"\.\d+$", "", str(x).strip())


def tex_escape(s):
    return (str(s).replace("\\", r"\textbackslash{}").replace("_", r"\_").replace("%", r"\%")
            .replace("&", r"\&").replace("#", r"\#"))


def tex_italic_name(name):
    t = str(name).split()
    if not t or not re.fullmatch(r"[A-Z][a-z]+", t[0]):
        return tex_escape(name)
    k = 2 if len(t) > 1 and re.fullmatch(r"[a-z]+", t[1]) else 1
    return r"\textit{" + " ".join(t[:k]) + "}" + ("" if len(t) == k else " " + tex_escape(" ".join(t[k:])))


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


def write_workbook(path, sheets, notes):
    from openpyxl.styles import Alignment, Font
    from openpyxl.utils import get_column_letter
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        readme = pd.DataFrame({"Sheet": list(notes), "Content": list(notes.values())})
        readme.to_excel(xw, sheet_name="README", index=False)
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, index=False)
        for ws in xw.book.worksheets:
            for row in ws.iter_rows():
                for c in row:
                    c.font = Font(name="Arial", size=10, bold=(c.row == 1))
            ws.freeze_panes = "A2"
            for i, col in enumerate(ws.columns, 1):
                width = max(len(str(c.value)) if c.value is not None else 0 for c in list(col)[:200])
                ws.column_dimensions[get_column_letter(i)].width = min(max(10, width + 2), 60)
            if ws.title == "README":
                for c in ws["B"]:
                    c.alignment = Alignment(wrap_text=True, vertical="top")
                ws.column_dimensions["B"].width = 110


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--classified", required=True)
    ap.add_argument("--counts")
    ap.add_argument("--checkm2")
    ap.add_argument("--fna-dir", help="genome assemblies, for genome size if CheckM2 has no Genome_Size")
    ap.add_argument("--clusters")
    ap.add_argument("--names")
    ap.add_argument("--expression")
    ap.add_argument("--cog")
    ap.add_argument("--outdir", default="supplement")
    ap.add_argument("--bgc-table", help="BGCs per genome and category (bgcs_per_genome_per_class.tsv)")
    ap.add_argument("--hgt-where-dir", help="folder with the outputs of hgt_where.py (hgt_where_*.tsv, "
                                             "hgt_on_dominated_contigs.tsv)")
    ap.add_argument("--manuscript", help="manuscript .tex: number the tables in the order they are cited there")
    ap.add_argument("--manuscript-out", help="write the manuscript with renumbered table references here")
    ap.add_argument("--supp-tex", help="supplementary_material.tex to reorder accordingly")
    ap.add_argument("--supp-tex-out", help="output for the reordered supplement .tex")
    ap.add_argument("--numbering", help="what S1..S6 currently mean, e.g. sweep,count,inventory,cog,expression,genomes "
                                        "(printed at the end of each run; default: the original numbering)")
    a = ap.parse_args()

    for flag, path in (("--manuscript", a.manuscript), ("--supp-tex", a.supp_tex), ("--classified", a.classified),
                       ("--counts", a.counts), ("--checkm2", a.checkm2), ("--clusters", a.clusters),
                       ("--names", a.names), ("--expression", a.expression), ("--cog", a.cog)):
        if path and not Path(path).is_file():
            raise SystemExit(f"ERROR: {flag} file not found: {path}")
    if a.numbering:
        keys = [k.strip() for k in a.numbering.split(",")]
        if len(set(keys)) != len(keys) or not set(keys) <= set(TABLE_KEYS):
            raise SystemExit(f"--numbering must list tables from {', '.join(TABLE_KEYS)}, each at most once")
        CURRENT[:] = keys + [k for k in TABLE_KEYS if k not in keys]      # tables not yet numbered come last
    table_order = citation_order(open(a.manuscript).read()) if a.manuscript else list(CURRENT)
    NEW = {k: i + 1 for i, k in enumerate(table_order)}
    if a.manuscript:
        print("Order of first citation -> new numbers: "
              + ", ".join(f"S{CURRENT.index(k) + 1} ({SHEET_TITLE[k]}) -> S{NEW[k]}" for k in table_order))
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    sheets = {"sweep": S1}
    notes = {"sweep": "Share of candidates and negative controls reaching each transfer-frequency "
                                   "threshold. " + S1_NOTE}

    # S2 expression
    if a.expression and Path(a.expression).is_file():
        sep = "\t" if a.expression.endswith((".tsv", ".txt")) else ","
        sheets["expression"] = pd.read_csv(a.expression, sep=sep, low_memory=False)
        notes["expression"] = ("Expression (TPM) of genes of P. inefficax EuI1c (PRJNA271168); "
                                        "genes with TPM > 1 in at least one sample count as transcribed.")
    else:
        print("Expression table: --expression not given or not found; sheet skipped")

    # S3 genome list
    if a.counts and Path(a.counts).is_file():
        t = pd.read_csv(a.counts, sep="\t")
        t["key"] = t["Genome"].map(base)
        if a.clusters:
            cl = {base(l.split()[0]): l.split()[-1] for l in open(a.clusters) if l.strip()}
            t["cluster"] = t["key"].map(cl).fillna("")
        if a.names and Path(a.names).is_file():
            nm = {}
            for line in open(a.names):
                parts = re.split(r"\t|,", line.strip(), maxsplit=1)
                if len(parts) == 2:
                    nm[base(parts[0])] = parts[1].strip()
            t["name"] = t["key"].map(nm).fillna(t.get("name", t["Genome"]))
        if a.checkm2 and Path(a.checkm2).is_file():
            q = pd.read_csv(a.checkm2, sep="\t")
            low = {c.lower(): c for c in q.columns}
            q = q.rename(columns={low.get("name", q.columns[0]): "qname"})
            q["key"] = q["qname"].map(base)
            keep = {low["completeness"]: "Completeness", low["contamination"]: "Contamination"}
            if "genome_size" in low:
                keep[low["genome_size"]] = "Genome_Size"
            t = t.merge(q[["key"] + list(keep)].rename(columns=keep), on="key", how="left")
            miss = int(t["Completeness"].isna().sum())
            if miss:
                print(f"Genome table: {miss} genomes without a CheckM2 entry")
        else:
            print("Genome table: --checkm2 not given; completeness and contamination left empty")
            t["Completeness"] = t["Contamination"] = pd.NA
        if "Genome_Size" in t and t["Genome_Size"].notna().any():
            t["size_mb"] = pd.to_numeric(t["Genome_Size"], errors="coerce") / 1e6
        else:
            sizes = genome_sizes(None, a.fna_dir) if a.fna_dir else {}
            t["size_mb"] = t["key"].map(sizes)
            if not sizes:
                print("Genome table: no genome sizes (give --fna-dir); size and HGT per Mb left empty")
        if t.loc[t["key"] == "GCF_000058485", "cluster"].eq("Protofrankia").any():
            raise SystemExit("ERROR: ACN14a (GCF_000058485) is labelled Protofrankia - the cluster file has the "
                             "old, swapped labels. Use clusters_final_109.txt.")
        t["Public accession"] = [g if re.match(r"GC[AF]_\d+", str(g)) else "to be deposited" for g in t["Genome"]]
        t["cluster_rank"] = t["cluster"].map({c: i for i, c in enumerate(CLUSTER_ORDER)}).fillna(9)
        t = t.sort_values(["cluster_rank", "name"])
        s3 = pd.DataFrame({
            "Genome": t["Genome"], "Strain": t["name"], "Cluster": t["cluster"],
            "Public accession": t["Public accession"],
            "CheckM2 completeness (%)": t["Completeness"], "CheckM2 contamination (%)": t["Contamination"],
            "Genome size (Mb)": t["size_mb"].round(2), "CDS": t["CDS"], "AI-positive candidates": t["candidates"], "Foreign HGT genes": t["foreign_hgt"],
            "Foreign HGT genes (% of CDS)": t["foreign_hgt_pct_of_CDS"],
            "Foreign HGT genes per Mb": (t["foreign_hgt"] / t["size_mb"]).round(2),
            "Foreign HGT genes per 1,000 genes": (1000 * t["foreign_hgt"] / t["CDS"]).round(2)})
        wdir = Path(a.hgt_where_dir) if a.hgt_where_dir else None
        if wdir and (wdir / "hgt_where_contigs.tsv").is_file():
            cc = pd.read_csv(wdir / "hgt_where_contigs.tsv", sep="\t")
            cc["key"] = cc["Genome"].map(base)
            cc = cc.set_index("key")
            k3 = s3["Genome"].map(base)
            for src, dst in (("HGT_on_dominated_contigs_n", "Foreign HGT genes on HGT-dominated contigs"),
                             ("HGT_on_dominated_contigs_%", "Foreign HGT genes on HGT-dominated contigs (%)"),
                             ("HGT_on_short_contigs_%", "Foreign HGT genes on contigs < 10 kb (%)"),
                             ("All_genes_on_short_contigs_%", "All genes on contigs < 10 kb (%)")):
                if src in cc:
                    s3[dst] = k3.map(cc[src]).values
            print(f"Genome table: contig check added for {int(k3.isin(cc.index).sum())} genomes")
        sheets["genomes"] = s3
        notes["genomes"] = ("The 109 Frankia genomes analysed, with cluster, CheckM2 quality and genome size, number of "
                               "coding sequences (Bakta), AI-positive candidates and foreign HGT genes (per CDS, per Mb and per "
                               "1,000 genes), and the contig check of hgt_where.py: foreign HGT genes on contigs of which at least "
                               "half of the genes are foreign HGT genes, and on contigs shorter than 10 kb, compared with all genes. "
                               "Genomes marked "
                               "'to be deposited' still need a public accession.")
        pending = int((s3["Public accession"] == "to be deposited").sum())
        print(f"Genome table: {len(s3)} genomes; {pending} without a public accession yet")

        rows = []
        for _, r in s3.iterrows():
            fmt = lambda v, d=1: "--" if pd.isna(v) else f"{v:.{d}f}"
            rows.append(" & ".join([tex_escape(r["Genome"]), tex_italic_name(r["Strain"]),
                                    (r"\textit{" + r["Cluster"] + "}") if r["Cluster"] else "--",
                                    fmt(r["CheckM2 completeness (%)"]), fmt(r["CheckM2 contamination (%)"]),
                                    f"{int(r['CDS']):,}".replace(",", "{,}"),
                                    f"{int(r['AI-positive candidates']):,}".replace(",", "{,}"),
                                    f"{int(r['Foreign HGT genes']):,}".replace(",", "{,}"),
                                    fmt(r["Foreign HGT genes (% of CDS)"], 2)]) + r" \\")
        head = (r"\textbf{Genome} & \textbf{Strain} & \textbf{Cluster} & \textbf{Compl.} & \textbf{Contam.} & "
                r"\textbf{CDS} & \textbf{Cand.} & \textbf{HGT} & \textbf{\% CDS} \\")
        tex = [r"\begin{footnotesize}", r"\setlength{\tabcolsep}{3pt}",
               r"\begin{longtable}{l>{\raggedright\arraybackslash}p{3.0cm}lrrrrrr}",
               r"\caption{The 109 \textit{Frankia} genomes analysed. Compl., Contam.: CheckM2 completeness and "
               r"contamination (\%); CDS: coding sequences annotated with Bakta; Cand.: AI-positive candidates; "
               r"HGT: foreign HGT genes; \% CDS: foreign HGT genes as a share of all coding sequences. Accessions and "
               r"the full table are in Supplementary\_Tables.xlsx, sheet S" + str(NEW["genomes"]) + r".}\label{tab:S3}\\",
               r"\toprule", head, r"\midrule", r"\endfirsthead",
               r"\multicolumn{9}{l}{\footnotesize Table~\thetable{} continued}\\", r"\toprule", head, r"\midrule",
               r"\endhead", r"\bottomrule", r"\endfoot"] + rows + [r"\end{longtable}", r"\end{footnotesize}"]
        (out / "table_S3.tex").write_text("\n".join(tex) + "\n")
    else:
        print("Genome table: --counts not given or not found (run fig3_hgt_per_genome.py first); skipped")

    # S4 per-gene inventory
    d = pd.read_csv(a.classified, low_memory=False)
    cols, seen = [], set()
    for src, dst in S4_COLUMNS:
        if src in d.columns and dst not in seen:
            cols.append((src, dst))
            seen.add(dst)
    s4 = d[[s for s, _ in cols]].rename(columns=dict(cols))
    for c in ("Foreign HGT gene", "Intra-genus transfer"):
        if c in s4:
            s4[c] = s4[c].astype(str).str.lower().isin(["true", "1", "1.0"]).map({True: "yes", False: "no"})
    if "HGT class" in s4:
        order = list(S4_CLASS_HELP)
        s4["_o"] = s4["HGT class"].map({c: i for i, c in enumerate(order)})
        s4 = s4.sort_values([c for c in ("_o", "Genome", "Locus tag") if c in s4]).drop(columns="_o")
    wdir = Path(a.hgt_where_dir) if a.hgt_where_dir else None
    if wdir and (wdir / "hgt_on_dominated_contigs.tsv").is_file() and "Locus tag" in s4:
        fl = pd.read_csv(wdir / "hgt_on_dominated_contigs.tsv", sep="\t")
        flagged = set(zip(fl["Genome"].map(base), fl["Protein"].astype(str)))
        s4["On HGT-dominated contig"] = [("yes" if (base(g), str(p)) in flagged else "no")
                                         for g, p in zip(s4["Genome"], s4["Locus tag"])]
        print(f"Gene inventory: {int((s4['On HGT-dominated contig'] == 'yes').sum()):,} genes flagged as lying on HGT-dominated contigs")
    sheets["inventory"] = s4
    notes["inventory"] = ("All 11,794 AI-positive candidates with Alien Index values, AleRax transfer "
                                  "frequencies, donor, classification, orthogroup and pangenome category. HGT classes: "
                                  + "; ".join(f"{k} = {v}" for k, v in S4_CLASS_HELP.items())
                                  + ". Foreign HGT genes (the set analysed in the paper) = foreign_external + "
                                    "foreign_unresolved.")
    print(f"Gene inventory: {len(s4):,} genes, {len(s4.columns)} columns")

    # S5 COG enrichment
    if a.cog and Path(a.cog).is_file():
        sep = "\t" if a.cog.endswith((".tsv", ".txt")) else ","
        cog = pd.read_csv(a.cog, sep=sep)
        sheets["cog"] = cog
        notes["cog"] = ("COG categories among foreign HGT genes and all other COG-annotated "
                                      "genes, fold enrichment, one-sided Fisher's exact tests for over- and "
                                      "underrepresentation and Benjamini-Hochberg adjusted p-values.")

        def cell(v):
            if isinstance(v, bool) or not isinstance(v, (int, float)):
                return tex_escape(v)
            if isinstance(v, float):
                if pd.isna(v):
                    return "--"
                if v != 0 and abs(v) < 0.001:
                    m, e = f"{v:.1e}".split("e")
                    return f"${m} \\times 10^{{{int(e)}}}$"
                return f"{v:.2f}"
            return f"{v:,}".replace(",", "{,}")

        lines = [r"\begin{table}[htbp]", r"\centering", r"\footnotesize", r"\setlength{\tabcolsep}{3pt}",
                 r"\caption{COG functional category enrichment among the 6,190 foreign HGT genes. "
                 r"One-sided Fisher's exact tests, Benjamini--Hochberg adjusted.}\label{tab:S5}",
                 r"\begin{tabular}{" + "l" * len(cog.columns) + "}", r"\toprule",
                 " & ".join(rf"\textbf{{{tex_escape(c)}}}" for c in cog.columns) + r" \\", r"\midrule"]
        for _, r in cog.iterrows():
            lines.append(" & ".join(cell(v) for v in r.values) + r" \\")
        lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
        (out / "table_S5.tex").write_text("\n".join(lines) + "\n")
        print(f"COG table: {len(cog)} categories")
    else:
        print("COG table: --cog not given or not found; skipped")

    if wdir and (wdir / "hgt_where_clusters.tsv").is_file():
        cl = pd.read_csv(wdir / "hgt_where_clusters.tsv", sep="\t").set_index("Cluster")
        if (wdir / "hgt_where_sensitivity.tsv").is_file():
            se = pd.read_csv(wdir / "hgt_where_sensitivity.tsv", sep="\t").set_index("Cluster")
            cl = cl.join(se.rename(columns={"Removed": "Sens_removed_genes",
                                            "Median_per_1000_after": "Sens_median_per_1000_genes",
                                            "Pooled_per_1000_after": "Sens_pooled_per_1000_genes"}).drop(
                columns=[c for c in se.columns if c == "Median_per_1000_before"]))
        sheets["load"] = cl.reset_index()
        notes["load"] = ("Foreign HGT genes and intra-genus transfers per cluster, per genome, per 1,000 genes (median over "
                         "genomes and pooled over the cluster) and per Mb; Sens_ columns repeat the per-gene values after "
                         "removing all foreign HGT genes on contigs of which at least half of the genes are foreign HGT "
                         "genes (possible misbinned contigs).")
        rowdef = [("Genomes", "Genomes", "{:.0f}"), ("Foreign HGT genes", "Foreign_HGT", "{:,.0f}"),
                  ("\\quad per genome", "Foreign_per_genome", "{:.1f}"),
                  ("\\quad per 1,000 genes, median", "Foreign_per_1000_genes_median", "{:.2f}"),
                  ("\\quad per 1,000 genes, pooled", "Foreign_per_1000_genes_pooled", "{:.2f}"),
                  ("\\quad per Mb, median", "Foreign_per_Mb_median", "{:.2f}"),
                  ("Intra-genus transfers donated / received", None, None),
                  ("\\quad per genome", ("Intra_donated_per_genome", "Intra_received_per_genome"), "{:.1f}"),
                  ("\\quad per 1,000 genes", ("Intra_donated_per_1000_genes", "Intra_received_per_1000_genes"), "{:.2f}"),
                  ("Without genes on HGT-dominated contigs", None, None),
                  ("\\quad genes removed", "Sens_removed_genes", "{:,.0f}"),
                  ("\\quad per 1,000 genes, median", "Sens_median_per_1000_genes", "{:.2f}"),
                  ("\\quad per 1,000 genes, pooled", "Sens_pooled_per_1000_genes", "{:.2f}")]
        clusters_tex = [c for c in ORDER_LOAD if c in cl.index]
        head = " & ".join(["\\textbf{}"] + [f"\\textbf{{{LOAD_TEX.get(c, c)}}}" for c in clusters_tex]) + " \\\\"
        body = []
        for lab, col, fmt in rowdef:
            if col is None:
                body.append(f"\\multicolumn{{{len(clusters_tex) + 1}}}{{l}}{{\\textit{{{lab}}}}} \\\\")
                continue
            cells = []
            for c in clusters_tex:
                if isinstance(col, tuple):
                    cells.append(" / ".join(fmt.format(cl.at[c, x]) for x in col) if all(x in cl for x in col) else "--")
                else:
                    cells.append(fmt.format(cl.at[c, col]).replace(",", "{,}") if col in cl else "--")
            body.append(lab + " & " + " & ".join(cells) + " \\\\")
        tex7 = ["\\begin{table}[htbp]", "\\centering", "\\small",
                "\\caption{HGT load per cluster, per genome and per 1,000 genes, and its robustness to possibly misbinned "
                "contigs (contigs of which at least half of the genes are foreign HGT genes). Medians are over the genomes "
                "of a cluster; pooled values divide all foreign HGT genes of a cluster by all its genes. Values for each "
                "genome are in Supplementary\\_Tables.xlsx, sheet S" + str(NEW["genomes"]) + ".}\\label{tab:S7}",
                "\\begin{tabular}{l" + "r" * len(clusters_tex) + "}", "\\toprule", head, "\\midrule"] + body + \
               ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
        (out / "table_S7.tex").write_text("\n".join(tex7) + "\n")
        print(f"Load table: {len(cl)} clusters")
    elif a.hgt_where_dir:
        print("Load table: hgt_where_clusters.tsv not found; skipped")

    # BGCs per genome and category (source data of Fig. 4a,b)
    if a.bgc_table and Path(a.bgc_table).is_file():
        bg = pd.read_csv(a.bgc_table, sep="\t")
        namecol = bg.columns[0]
        nm, cl = {}, {}
        if a.names and Path(a.names).is_file():
            for line in open(a.names):
                parts = re.split(r"\t|,", line.strip(), maxsplit=1)
                if len(parts) == 2:
                    nm[parts[1].strip()] = parts[0].strip()
        if a.clusters:
            cl = {base(l.split()[0]): l.split()[-1] for l in open(a.clusters) if l.strip()}
        acc = bg[namecol].astype(str).str.strip().map(nm)
        unmatched = bg.loc[acc.isna(), namecol].tolist()
        cats = [c for c in bg.columns if c not in (namecol, "Total")]
        bgdf = pd.DataFrame({"Genome": acc.fillna(""), "Strain": bg[namecol],
                            "Cluster": acc.map(lambda x: cl.get(base(x), "") if isinstance(x, str) else "")})
        for c in cats:
            bgdf[c] = bg[c]
        bgdf["Total"] = bg["Total"] if "Total" in bg else bg[cats].sum(axis=1)
        bgdf["_r"] = bgdf["Cluster"].map({c: i for i, c in enumerate(CLUSTER_ORDER)}).fillna(9)
        bgdf = bgdf.sort_values(["_r", "Strain"]).drop(columns="_r")
        sheets["bgcs"] = bgdf
        notes["bgcs"] = ("Number of antiSMASH BGC regions per genome by category; hybrid regions are counted under the "
                         "combination of their categories (e.g. NRPS.PKS). Source data of Fig. 4a,b.")
        tot = bgdf["Total"]
        print(f"BGC table: {len(bgdf)} genomes, {int(tot.sum()):,} BGCs, {int(tot.min())}-{int(tot.max())} per genome"
              + (f"; {len(unmatched)} names not in --names (Genome left empty): {', '.join(map(str, unmatched[:5]))}"
                 if unmatched else ""))
        totals = bgdf[cats].sum().sort_values(ascending=False)
        rows8 = "\n".join(f"{c.replace('.', '--')} & {int(v):,} \\\\".replace(",", "{,}") for c, v in totals.items() if v > 0)
        tex8 = ["\\begin{table}[htbp]", "\\centering", "\\small",
                "\\caption{Number of BGCs per category across the " + str(len(bgdf)) + " genomes (" + f"{int(tot.sum()):,}" .replace(",", "{,}")
                + " BGCs; " + f"{int(tot.min())}--{int(tot.max())}" + " per genome). Hybrid BGCs are listed under the "
                "combination of their categories. Counts for each genome are in Supplementary\\_Tables.xlsx, sheet S"
                + str(NEW["bgcs"]) + ".}\\label{tab:S8}",
                "\\begin{tabular}{lr}", "\\toprule", "\\textbf{Category} & \\textbf{BGCs} \\\\", "\\midrule",
                rows8, "\\bottomrule", "\\end{tabular}", "\\end{table}"]
        (out / "table_S8.tex").write_text("\n".join(tex8) + "\n")
    elif a.bgc_table:
        print("BGC table: --bgc-table not found; skipped")

    sheets["count"] = S6
    notes["count"] = "Orthogroups repeatedly gained (Count) by prevalence class. " + S6_NOTE

    name = {k: f"S{NEW[k]} {SHEET_TITLE[k]}" for k in TABLE_KEYS}
    sheets = {name[k]: sheets[k] for k in table_order if k in sheets}
    notes = {name[k]: f"Table S{NEW[k]}. " + notes[k] for k in table_order if k in notes}
    missing = [f"S{NEW[k]} ({SHEET_TITLE[k]})" for k in table_order if name[k] not in sheets]
    if missing:
        print(f"Not in the workbook (input missing): {', '.join(missing)}")
    write_workbook(out / "Supplementary_Tables.xlsx", sheets, notes)
    print(f"\nWritten: {out / 'Supplementary_Tables.xlsx'} ({', '.join(sheets)})")
    for f in ("table_S3.tex", "table_S5.tex", "table_S7.tex", "table_S8.tex"):
        if (out / f).exists():
            print(f"Written: {out / f}")
    if a.manuscript and a.manuscript_out:
        open(a.manuscript_out, "w").write(renumber_manuscript(open(a.manuscript).read(), NEW))
        print(f"Written: {a.manuscript_out}")
    if a.supp_tex:
        out_tex = a.supp_tex_out or a.supp_tex.replace(".tex", "_reordered.tex")
        open(out_tex, "w").write(reorder_supplement(open(a.supp_tex).read(), NEW))
        print(f"Written: {out_tex}")
    if table_order != TABLE_KEYS:
        print(f"\nFor later runs on the renumbered files, add:  --numbering {','.join(table_order)}")


if __name__ == "__main__":
    main()
