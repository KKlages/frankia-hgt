#!/usr/bin/env python3
"""
add_bgc_sheet.py

Adds the table "BGCs per genome" to an EXISTING Supplementary_Tables.xlsx, without rebuilding
the workbook from the original inputs. All other sheets are kept unchanged.

What it does
  1. reads the BGC table (bgcs_per_genome_per_class.tsv) and takes accession and cluster for each
     strain from the genome sheet already in the workbook
  2. inserts the new sheet after the COG sheet (or after the sheet given with --after) and
     renumbers the following sheets and the README sheet accordingly
  3. writes table_S8.tex (a per-category summary for the supplement PDF)
  4. optionally renumbers all "Table~S.." references in the manuscript and reorders the
     supplement .tex (uses make_supplement_tables.py from the same folder). Cite the BGC table
     in the manuscript as "Supplementary Table~S8" BEFORE running; the script moves it to its
     final number.

The original files are never overwritten.

Usage
  python3 add_bgc_sheet.py --xlsx supplement/Supplementary_Tables.xlsx \
      --bgc-table ../visualization/bgcs_per_genome_per_class.tsv
  python3 add_bgc_sheet.py ... --manuscript manuscript.tex --supp-tex supplementary_material.tex
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path.cwd()))
import make_supplement_tables as mst        # noqa: E402  (sheet titles, renumbering helpers)

if "bgcs" not in getattr(mst, "SHEET_TITLE", {}):
    sys.exit(f"ERROR: {mst.__file__} is an older version without the BGC table. Copy the current "
             "make_supplement_tables.py into this folder and run again.")

FONT, BOLD = Font(name="Arial", size=10), Font(name="Arial", size=10, bold=True)
BGC_NOTE = ("Number of antiSMASH BGC regions per genome by category; hybrid regions are counted under the "
            "combination of their categories (e.g. NRPS.PKS). Source data of Fig. 4a,b.")


def key_of(title):
    """'S4 COG enrichment' -> 'cog'"""
    name = re.sub(r"^S\d+\s+", "", title).strip().lower()
    for k, t in mst.SHEET_TITLE.items():
        if t.lower() == name:
            return k
    return None


def style(ws, wrap_col=None):
    for row in ws.iter_rows():
        for c in row:
            c.font = BOLD if c.row == 1 else FONT
    ws.freeze_panes = "A2"
    for i, col in enumerate(ws.columns, 1):
        width = max(len(str(c.value)) if c.value is not None else 0 for c in list(col)[:200])
        ws.column_dimensions[get_column_letter(i)].width = min(max(10, width + 2), 60)
    if wrap_col:
        for c in ws[wrap_col]:
            c.alignment = Alignment(wrap_text=True, vertical="top")
        ws.column_dimensions[wrap_col].width = 110


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xlsx", required=True, help="existing Supplementary_Tables.xlsx")
    ap.add_argument("--bgc-table", required=True, help="bgcs_per_genome_per_class.tsv")
    ap.add_argument("--after", default="cog", help="key of the sheet after which to insert (default: cog)")
    ap.add_argument("--out", help="output workbook (default: <xlsx>_with_BGCs.xlsx)")
    ap.add_argument("--names", nargs="*", default=[],
                    help="extra name lists 'accession<TAB>name' (e.g. the old genome_name_list.txt) for strain names "
                         "that differ from the genome sheet")
    ap.add_argument("--name-map", help="manual 'name in BGC table<TAB>accession' for anything still unmatched")
    ap.add_argument("--manuscript", help="manuscript .tex to renumber (cite the BGC table as S8 first)")
    ap.add_argument("--supp-tex", help="supplementary_material.tex to reorder")
    a = ap.parse_args()

    wb = load_workbook(a.xlsx)
    data_ws = [ws for ws in wb.worksheets if re.match(r"S\d+\s", ws.title)]
    current = []
    for ws in sorted(data_ws, key=lambda w: int(re.match(r"S(\d+)", w.title).group(1))):
        k = key_of(ws.title)
        if k is None:
            sys.exit(f"Unknown sheet '{ws.title}': cannot tell which table it is.")
        current.append(k)
    if "bgcs" in current:
        sys.exit("The workbook already has a BGC sheet.")
    print("Current numbering: " + ", ".join(f"S{i} {mst.SHEET_TITLE[k]}" for i, k in enumerate(current, 1)))

    order = list(current)
    order.insert(order.index(a.after) + 1 if a.after in order else len(order), "bgcs")
    new = {k: i + 1 for i, k in enumerate(order)}
    print("New numbering:     " + ", ".join(f"S{new[k]} {mst.SHEET_TITLE[k]}" for k in order))

    # --- BGC table, with accession and cluster from the genome sheet -------------------------
    gtitle = next(ws.title for ws in data_ws if key_of(ws.title) == "genomes")
    gen = pd.read_excel(a.xlsx, sheet_name=gtitle)
    base = lambda x: re.sub(r"\.\d+$", "", str(x).strip())
    norm = lambda x: re.sub(r"[^a-z0-9]", "", str(x).lower())
    info = {base(g): (g, s_, c) for g, s_, c in zip(gen["Genome"], gen["Strain"], gen["Cluster"])}
    by_name = {norm(s_): base(g) for g, s_ in zip(gen["Genome"], gen["Strain"])}
    for f in a.names:                                  # old or alternative names -> accession
        for line in open(f):
            parts = re.split(r"\t|,", line.strip(), maxsplit=1)
            if len(parts) == 2 and base(parts[0]) in info:
                by_name.setdefault(norm(parts[1]), base(parts[0]))
    manual = {}
    if a.name_map:
        for line in open(a.name_map):
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                manual[norm(parts[0])] = base(parts[1])
    codes = {}                                          # strain code = last token of the strain name
    for g, s_ in zip(gen["Genome"], gen["Strain"]):
        codes.setdefault(norm(str(s_).split()[-1]), set()).add(base(g))

    def match(name):
        n = norm(name)
        if n in manual:
            return manual[n], "manual"
        if n in by_name:
            return by_name[n], "name"
        m = re.search(r"GC[AF]_\d+", str(name))
        if m and m.group(0) in info:
            return m.group(0), "accession"
        toks = [norm(t) for t in re.split(r"[\s()]+", str(name)) if norm(t)]
        hits = set()
        for t in toks[1:]:                              # skip the genus
            if t in codes:
                hits |= codes[t]
        if not hits:                                    # strain code contained in a token (FRACA_ARgP5, Hr75_v2)
            for code, gs in codes.items():
                if len(code) >= 3 and any(code in t for t in toks[1:]):
                    hits |= gs
        if len(hits) == 1:
            return hits.pop(), "strain code"
        return None, ("ambiguous: " + ", ".join(sorted(hits))) if hits else "not found"

    bg = pd.read_csv(a.bgc_table, sep="\t")
    namecol = bg.columns[0]
    cats = [c for c in bg.columns if c not in (namecol, "Total")]
    res = [match(n) for n in bg[namecol]]
    keys = [r[0] for r in res]
    how = pd.Series([r[1] for r in res])
    print("\nName matching: " + ", ".join(f"{k} {v}" for k, v in how.str.replace(r":.*", "", regex=True).value_counts().items()))
    for n, (k, h) in zip(bg[namecol], res):
        if h == "strain code":
            print(f"  by strain code: {n!r} -> {info[k][1]}")
    unmatched = [(n, h) for n, (k, h) in zip(bg[namecol], res) if k is None]
    dup = pd.Series([k for k in keys if k]).value_counts()
    if (dup > 1).any():
        print("  WARNING: genomes matched twice (one of the names belongs to another genome; fix it with --name-map):")
        for g in dup[dup > 1].index:
            rows = [f"{n!r} ({h})" for n, (k, h) in zip(bg[namecol], res) if k == g]
            print(f"    {g} = {info[g][1]!r} <- " + " and ".join(rows))
    missing = sorted(set(info) - {k for k in keys if k})
    if missing:
        print("  Genomes of the genome sheet without a row in the BGC table: "
              + ", ".join(f"{g} ({info[g][1]})" for g in missing))
    hit = pd.Series([info[k] if k else None for k in keys])
    bgdf = pd.DataFrame({"Genome": hit.map(lambda x: x[0] if isinstance(x, tuple) else ""),
                         "Strain": [x[1] if isinstance(x, tuple) else n for x, n in zip(hit, bg[namecol])],
                         "Cluster": hit.map(lambda x: x[2] if isinstance(x, tuple) else "")})
    for c in cats:
        bgdf[c] = bg[c]
    bgdf["Total"] = bg["Total"] if "Total" in bg else bg[cats].sum(axis=1)
    rank = {c: i for i, c in enumerate(mst.CLUSTER_ORDER)}
    bgdf = bgdf.assign(_r=bgdf["Cluster"].map(rank).fillna(9)).sort_values(["_r", "Strain"]).drop(columns="_r")
    tot = bgdf["Total"]
    print(f"\nBGC table: {len(bgdf)} genomes, {int(tot.sum()):,} BGCs, {int(tot.min())}-{int(tot.max())} per genome")
    if unmatched:
        print(f"  {len(unmatched)} names still unmatched (add them to --name-map):")
        for n, h in unmatched:
            print(f"    {n!r}: {h}")

    # --- workbook: new sheet, renaming, order, README -----------------------------------------
    by_key = {key_of(ws.title): ws for ws in data_ws}
    for k, ws in by_key.items():
        ws.title = f"__tmp_{k}"                      # avoid name clashes while renaming
    for k, ws in by_key.items():
        ws.title = f"S{new[k]} {mst.SHEET_TITLE[k]}"
    nws = wb.create_sheet(f"S{new['bgcs']} {mst.SHEET_TITLE['bgcs']}")
    nws.append(list(bgdf.columns))
    for row in bgdf.itertuples(index=False):
        nws.append([None if (isinstance(v, float) and pd.isna(v)) else v for v in row])
    style(nws)
    by_key["bgcs"] = nws

    readme = wb["README"] if "README" in wb.sheetnames else None
    if readme is not None:
        old_notes = {}
        for sheet_cell, content_cell in readme.iter_rows(min_row=2, max_col=2):
            k = key_of(str(sheet_cell.value or ""))
            if k:
                old_notes[k] = re.sub(r"^Table S\d+\.\s*", "", str(content_cell.value or ""))
        old_notes["bgcs"] = BGC_NOTE
        readme.delete_rows(2, readme.max_row)
        for k in order:
            readme.append([f"S{new[k]} {mst.SHEET_TITLE[k]}", f"Table S{new[k]}. " + old_notes.get(k, "")])
        style(readme, wrap_col="B")
    wb._sheets = ([readme] if readme is not None else []) + [by_key[k] for k in order]

    out = a.out or str(Path(a.xlsx).with_name(Path(a.xlsx).stem + "_with_BGCs.xlsx"))
    wb.save(out)
    print(f"\nWritten: {out}")

    # --- table_S8.tex: per-category summary for the supplement PDF -----------------------------
    totals = bgdf[cats].sum().sort_values(ascending=False)
    rows = "\n".join(f"{c.replace('.', '--')} & {int(v):,} \\\\".replace(",", "{,}") for c, v in totals.items() if v > 0)
    tex = ["\\begin{table}[htbp]", "\\centering", "\\small",
           "\\caption{Number of BGCs per category across the " + str(len(bgdf)) + " genomes ("
           + f"{int(tot.sum()):,}".replace(",", "{,}") + f" BGCs; {int(tot.min())}--{int(tot.max())} per genome). "
           "Hybrid BGCs are listed under the combination of their categories. Counts for each genome are in "
           "Supplementary\\_Tables.xlsx, sheet S" + str(new["bgcs"]) + ".}\\label{tab:S8}",
           "\\begin{tabular}{lr}", "\\toprule", "\\textbf{Category} & \\textbf{BGCs} \\\\", "\\midrule",
           rows, "\\bottomrule", "\\end{tabular}", "\\end{table}"]
    texpath = Path(out).with_name("table_S8.tex")
    texpath.write_text("\n".join(tex) + "\n")
    print(f"Written: {texpath}")

    # --- optional: manuscript and supplement .tex ------------------------------------------------
    mst.CURRENT[:] = current + ["bgcs"]              # S8 = BGC table (provisional citation)
    if a.manuscript:
        o = a.manuscript.replace(".tex", "_renumbered.tex")
        open(o, "w").write(mst.renumber_manuscript(open(a.manuscript).read(), new))
        print(f"Written: {o}")
    if a.supp_tex:
        o = a.supp_tex.replace(".tex", "_renumbered.tex")
        open(o, "w").write(mst.reorder_supplement(open(a.supp_tex).read(), new))
        print(f"Written: {o}  (put table_S8.tex next to it)")
    print("\nFor later runs of make_supplement_tables.py: --numbering " + ",".join(order))


if __name__ == "__main__":
    main()
