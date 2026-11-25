#!/usr/bin/env python3
"""
export_figures_tables.py

Collects all figures and tables of the main manuscript (not the supplement) into one zip file,
numbered as they appear in the paper.

Contents of the zip
  Figure_1.png, Figure_2.png, ...      the figure files used by \\includegraphics, renamed to their
                                       figure number; an SVG/PDF/PNG with the same base name is added
                                       too, and a 300-dpi PNG preview is made for PDF-only figures
  Tables.docx, Table_1.docx, ...       all tables as Word tables (caption above, merged header cells,
                                       notes below, wide tables in landscape); this is the format to
                                       upload as editable tables
  Tables.xlsx                          all tables, one sheet per table; long captions and notes wrap
                                       inside merged cells and each sheet prints on one page width
  Table_1.csv, Table_2.csv, ...        the same tables as CSV
  latex/Table_1.tex, ...               the original LaTeX of each table
  Figures_and_tables.txt               numbered list with the captions as plain text

References to figures and tables in the captions (\\ref{...}) are replaced by their numbers;
citations are shortened to "Author year" from the citation key.

Usage
  python3 export_figures_tables.py --tex manuscript_final.tex [--out Figures_Tables_Klages.zip]
The figure files are looked up relative to the folder of the .tex file (or --figdir).
"""

import argparse
import csv
import io
import re
import shutil
import subprocess
import tempfile
import zipfile
from datetime import date
from pathlib import Path

FIG_EXTS = [".pdf", ".png", ".jpg", ".jpeg", ".eps", ".svg", ".tif", ".tiff"]


# ── LaTeX helpers ────────────────────────────────────────────────────────────
def strip_comments(s):
    return "\n".join(re.sub(r"(?<!\\)%.*", "", line) for line in s.splitlines())


def braced(s, i):
    """Return (content, end) of the {...} group starting at s[i] == '{'."""
    assert s[i] == "{"
    depth, j = 0, i
    while j < len(s):
        if s[j] == "{" and (j == 0 or s[j - 1] != "\\"):
            depth += 1
        elif s[j] == "}" and s[j - 1] != "\\":
            depth -= 1
            if depth == 0:
                return s[i + 1:j], j + 1
        j += 1
    return s[i + 1:], len(s)


def command_args(s, cmd):
    """All brace arguments of \\cmd{...} (first argument only), skipping optional [..]."""
    out = []
    for m in re.finditer(r"\\" + cmd + r"\*?\s*(\[[^\]]*\])?\s*\{", s):
        content, _ = braced(s, m.end() - 1)
        out.append(content)
    return out


def cite_short(keys):
    parts = []
    for k in keys.split(","):
        k = k.strip()
        m = re.match(r"([a-z][a-z\-]*?)([A-Z]|\d).*?(\d{4})([a-z]?)$", k)
        parts.append(f"{m.group(1).capitalize()} {m.group(3)}" if m else k)
    return "; ".join(parts)


MATH = {r"\ge": "≥", r"\geq": "≥", r"\le": "≤", r"\leq": "≤", r"\times": "×", r"\pm": "±",
        r"\rho": "ρ", r"\lambda": "λ", r"\beta": "β", r"\alpha": "α", r"\mu": "μ", r"\approx": "≈",
        r"\sim": "~", r"\cdot": "·", r"\%": "%"}


def tex2txt(s, refs):
    s = strip_comments(s)
    s = re.sub(r"\\ref\*?\{([^}]*)\}", lambda m: refs.get(m.group(1), "?"), s)
    s = re.sub(r"\\figp\{([^}]*)\}\{([^}]*)\}", lambda m: "Fig. " + refs.get(m.group(1), "?") + m.group(2), s)
    s = re.sub(r"\\cite(?:p|t|alp|alt|author|year)?\*?(?:\[[^\]]*\])*\{([^}]*)\}",
               lambda m: cite_short(m.group(1)), s)
    s = s.replace(r"\proto", "Ca. Protofrankia/Protofrankia")
    for _ in range(4):
        s = re.sub(r"\\(?:textit|textbf|emph|texttt|textsc|mathrm|text|mathbf|mathit|textsuperscript|textsubscript)\s*\{([^{}]*)\}", r"\1", s)
    for k, v in sorted(MATH.items(), key=lambda kv: -len(kv[0])):
        s = re.sub(re.escape(k) + (r"(?![a-zA-Z])" if k[-1].isalpha() else ""), v, s)
    s = re.sub(r"_\{([^{}]*)\}", r"_\1", s)
    s = re.sub(r"\^\{([^{}]*)\}", r"^\1", s)
    s = s.replace("$", "").replace("{,}", ",").replace("---", "—").replace("--", "–")
    s = s.replace("``", "“").replace("''", "”").replace(r"\&", "&").replace(r"\_", "_").replace(r"\#", "#")
    s = re.sub(r"\\[,;:! ]", " ", s).replace("~", " ")
    s = re.sub(r"\\(?:footnotesize|small|centering|par|smallskip|noindent|newline|label\{[^}]*\})", " ", s)
    s = re.sub(r"\\[a-zA-Z]+\*?", "", s)          # any remaining command
    s = s.replace("{", "").replace("}", "")
    return re.sub(r"\s+", " ", s).strip()


def multicolumn(cell):
    """(n, spec, content) if the cell is a \\multicolumn, else None."""
    m = re.match(r"\s*\\multicolumn\s*\{", cell)
    if not m:
        return None
    n, i = braced(cell, m.end() - 1)
    i = cell.index("{", i)
    spec, i = braced(cell, i)
    i = cell.index("{", i)
    content, _ = braced(cell, i)
    return int(n), spec, content


def parse_tabular(env, refs):
    """Rows (list of cell lists) and notes of the first tabular/tabularx in a table environment."""
    m = re.search(r"\\begin\{(tabularx?)\}", env)
    if not m:
        return [], []
    i = m.end()
    if m.group(1) == "tabularx":                   # width argument
        _, i = braced(env, env.index("{", i))
    _, i = braced(env, env.index("{", i))           # column spec
    body = env[i:env.index(r"\end{" + m.group(1) + "}")]
    body = strip_comments(body)
    body = re.sub(r"\\(toprule|midrule|bottomrule|hline|addlinespace)(\[[^\]]*\])?", "", body)
    body = re.sub(r"\\cmidrule(\([^)]*\))?\{[^}]*\}", "", body)
    rows, notes, spans, width = [], [], [], 0
    for raw in re.split(r"\\\\", body):
        raw = raw.strip()
        if not raw:
            continue
        cells = re.split(r"(?<!\\)&", raw)
        # a single \multicolumn spanning the table with a paragraph column is a table note
        mc = multicolumn(raw) if len(cells) == 1 else None
        if mc and ("p{" in mc[1] or "footnotesize" in raw):
            notes.append(tex2txt(mc[2], refs))
            continue
        out, sp = [], []
        for c in cells:
            mc = multicolumn(c)
            if mc:
                if mc[0] > 1:
                    sp.append((len(out), mc[0]))
                out += [tex2txt(mc[2], refs)] + [""] * (mc[0] - 1)
            else:
                out.append(tex2txt(c, refs))
        rows.append(out)
        spans.append(sp)
        width = max(width, len(out))
    rows = [r + [""] * (width - len(r)) for r in rows]
    return rows, notes, spans


NUM = re.compile(r"-?\d{1,3}(,\d{3})+(\.\d+)?|-?\d+(\.\d+)?")


def header_rows(rows):
    """Header = first row, plus the second when the first is a spanning group header with empty cells."""
    return 2 if len(rows) > 2 and "" in rows[0] else 1


def is_group_row(r, sp):
    """A row that is one cell spanning the whole table (e.g. 'All MGEs combined (n = ...)')."""
    return len(sp) == 1 and sp[0] == (0, len(r))


def add_docx_table(doc, n, caption, rows, notes, spans):
    from docx.enum.section import WD_ORIENT
    from docx.enum.table import WD_TABLE_ALIGNMENT
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Inches, Pt

    ncol = max((len(r) for r in rows), default=1)
    landscape = ncol >= 6
    sec = doc.sections[-1] if n == 1 else doc.add_section()
    if landscape != (sec.orientation == WD_ORIENT.LANDSCAPE):
        sec.orientation = WD_ORIENT.LANDSCAPE if landscape else WD_ORIENT.PORTRAIT
        sec.page_width, sec.page_height = sec.page_height, sec.page_width
    for side in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
        setattr(sec, side, Inches(0.8))
    usable = (sec.page_width - sec.left_margin - sec.right_margin) / 914400   # inches

    p = doc.add_paragraph()
    r = p.add_run(f"Table {n}. "); r.bold = True; r.font.size = Pt(10)
    p.add_run(caption).font.size = Pt(10)
    p.paragraph_format.space_after = Pt(6)

    nh = header_rows(rows)
    t = doc.add_table(rows=len(rows), cols=ncol)
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    # booktabs-like rules: top and bottom of the table, below the header; no vertical lines
    tblPr = t._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for edge, val in (("top", "single"), ("bottom", "single"), ("left", "nil"), ("right", "nil"),
                      ("insideH", "nil"), ("insideV", "nil")):
        e = OxmlElement(f"w:{edge}")
        e.set(qn("w:val"), val); e.set(qn("w:sz"), "8"); e.set(qn("w:space"), "0"); e.set(qn("w:color"), "000000")
        borders.append(e)
    tblPr.append(borders)
    # column widths proportional to content (body rows), within the usable width
    lens = [max([len(str(r[c])) for i, r in enumerate(rows) if i >= nh and not is_group_row(r, spans[i])] + [6])
            for c in range(ncol)]
    lens = [min(l, 45) for l in lens]
    widths = [usable * l / sum(lens) for l in lens]

    # numeric columns are right-aligned as a whole (header included), so numbers and headings line up
    def numeric_col(c):
        vals = [r[c].strip() for i, r in enumerate(rows) if i >= nh and not is_group_row(r, spans[i]) and r[c].strip()]
        def looks_num(v):
            v = re.sub(r"^[≤≥<>~]\s*", "", v)
            return v in {"–", "—", "-", "--"} or bool(NUM.fullmatch(v.split(" ")[0]))
        return bool(vals) and sum(looks_num(v) for v in vals) >= 0.6 * len(vals)
    num_cols = {c for c in range(1, ncol) if numeric_col(c)}
    for i, row in enumerate(rows):
        group = is_group_row(row, spans[i])
        for j, txt in enumerate(row):
            cell = t.cell(i, j)
            cell.width = Inches(widths[j])
            para = cell.paragraphs[0]
            run = para.add_run(txt)
            run.font.size = Pt(8.5)
            run.bold = i < nh
            run.italic = group
            para.paragraph_format.space_after = Pt(0)
            if j in num_cols and not group:
                para.alignment = WD_ALIGN_PARAGRAPH.RIGHT
            if i == nh - 1:      # rule under the header
                tcPr = cell._tc.get_or_add_tcPr()
                tcb = OxmlElement("w:tcBorders"); b = OxmlElement("w:bottom")
                b.set(qn("w:val"), "single"); b.set(qn("w:sz"), "6"); b.set(qn("w:space"), "0"); b.set(qn("w:color"), "000000")
                tcb.append(b); tcPr.append(tcb)
        for start, k in spans[i]:
            if k > 1 and start + k <= ncol:
                merged = t.cell(i, start).merge(t.cell(i, start + k - 1))
                for extra in merged.paragraphs[1:]:          # merging keeps the empty paragraphs
                    extra._element.getparent().remove(extra._element)
                if i < nh:
                    merged.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER
    for note in notes:
        q = doc.add_paragraph()
        q.paragraph_format.space_before = Pt(4)
        q.add_run(note).font.size = Pt(8)


def environments(tex, names):
    pat = r"\\begin\{(" + "|".join(names) + r")\*?\}(.*?)\\end\{\1\*?\}"
    return [(m.group(1), m.group(2), m.start()) for m in re.finditer(pat, tex, flags=re.S)]


def find_file(name, figdir):
    p = figdir / name
    if p.suffix and p.exists():
        return p
    for ext in FIG_EXTS:
        q = figdir / (name + ext) if not p.suffix else p.with_suffix(ext)
        if q.exists():
            return q
    return None


# ── main ─────────────────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tex", required=True, help="manuscript .tex (main text, not the supplement)")
    ap.add_argument("--figdir", help="folder with the figure files (default: folder of the .tex)")
    ap.add_argument("--out", default="Figures_Tables_manuscript.zip")
    ap.add_argument("--no-png", action="store_true", help="do not make PNG previews of PDF-only figures")
    a = ap.parse_args()

    texpath = Path(a.tex)
    figdir = Path(a.figdir) if a.figdir else texpath.parent
    tex = strip_comments(texpath.read_text(encoding="utf-8"))
    tex = tex[tex.find(r"\begin{document}"):] if r"\begin{document}" in tex else tex

    figs = environments(tex, ["figure"])
    tabs = environments(tex, ["table"])
    refs = {}
    for n, (_, env, _) in enumerate(figs, 1):
        for lab in command_args(env, "label"):
            refs[lab] = str(n)
    for n, (_, env, _) in enumerate(tabs, 1):
        for lab in command_args(env, "label"):
            refs[lab] = str(n)
    print(f"{texpath}: {len(figs)} figures, {len(tabs)} tables")

    tmp = Path(tempfile.mkdtemp())
    listing, missing = [f"Figures and tables of the manuscript ({texpath.name}), exported {date.today()}\n"], []
    have_pdftoppm = shutil.which("pdftoppm") is not None and not a.no_png

    # figures
    for n, (_, env, _) in enumerate(figs, 1):
        cap = command_args(env, "caption")
        files = command_args(env, "includegraphics")
        names = []
        for k, f in enumerate(files):
            src = find_file(f.strip(), figdir)
            if src is None:
                missing.append(f.strip())
                continue
            stem = f"Figure_{n}" + ("" if len(files) == 1 else "abcdefgh"[k])
            exts_done = set()
            for alt in [src] + [src.with_suffix(e) for e in FIG_EXTS if e != src.suffix]:
                if alt.exists() and alt.suffix.lower() not in exts_done:
                    shutil.copy(alt, tmp / f"{stem}{alt.suffix.lower()}")
                    exts_done.add(alt.suffix.lower())
                    names.append(f"{stem}{alt.suffix.lower()}")
            if src.suffix.lower() == ".pdf" and ".png" not in exts_done and have_pdftoppm:
                subprocess.run(["pdftoppm", "-png", "-r", "300", "-singlefile", str(src), str(tmp / stem)], check=False)
                if (tmp / f"{stem}.png").exists():
                    names.append(f"{stem}.png (preview)")
        listing.append(f"Figure {n}  [{', '.join(names) or 'FILE MISSING'}]\n{tex2txt(cap[0], refs) if cap else ''}\n")
        print(f"  Figure {n}: {', '.join(names) or 'file missing'}")

    # tables
    wb = None
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Alignment, Font
        wb = Workbook()
        wb.remove(wb.active)
    except ImportError:
        print("  openpyxl not available: no Tables.xlsx (CSV files are written)")
    (tmp / "latex").mkdir()
    tables = []
    for n, (_, env, start) in enumerate(tabs, 1):
        cap = command_args(env, "caption")
        captxt = tex2txt(cap[0], refs) if cap else ""
        rows, notes, spans = parse_tabular(env, refs)
        tables.append((n, captxt, rows, notes, spans))
        (tmp / "latex" / f"Table_{n}.tex").write_text("\\begin{table}" + env + "\\end{table}\n", encoding="utf-8")
        with open(tmp / f"Table_{n}.csv", "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh)
            w.writerows(rows)
            for note in notes:
                w.writerow([])
                w.writerow([note])
        if wb is not None:
            ws = wb.create_sheet(f"Table {n}")
            ws.append([f"Table {n}. {captxt}"])
            ws["A1"].font = Font(bold=True)
            ws["A1"].alignment = Alignment(wrap_text=True, vertical="top")
            ws.append([])
            n_head = header_rows(rows)
            num = NUM
            for i, r in enumerate(rows):
                vals = []
                for c in r:
                    if i >= n_head and num.fullmatch(c):
                        v = float(c.replace(",", ""))
                        vals.append(int(v) if v.is_integer() and "." not in c else v)
                    else:
                        vals.append(c)
                ws.append(vals)
                if i < n_head:
                    for cell in ws[ws.max_row]:
                        cell.font = Font(bold=True)
                for start, k in spans[i]:                    # merged header and group cells
                    ws.merge_cells(start_row=ws.max_row, start_column=start + 1,
                                   end_row=ws.max_row, end_column=start + k)
            ncol = max((len(r) for r in rows), default=1)
            for note in notes:                               # notes wrap inside a cell spanning the table
                ws.append([])
                ws.append([note])
                ws.merge_cells(start_row=ws.max_row, start_column=1, end_row=ws.max_row, end_column=max(ncol, 1))
                ws.cell(ws.max_row, 1).alignment = Alignment(wrap_text=True, vertical="top")
                ws.row_dimensions[ws.max_row].height = 13 * (1 + len(note) // max(60, 12 * ncol))
            for col in range(1, ncol + 1):
                from openpyxl.utils import get_column_letter
                letter = get_column_letter(col)
                ws.column_dimensions[letter].width = max(10, min(40, max((len(str(r[col - 1])) for r in rows if len(r) >= col), default=8) + 2))
            ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=max(ncol, 1))
            ws.row_dimensions[1].height = 15 * (1 + len(captxt) // max(60, 12 * ncol))
            # print/convert on one page width, landscape for wide tables
            ws.page_setup.orientation = "landscape" if ncol >= 6 else "portrait"
            ws.page_setup.fitToWidth = 1
            ws.page_setup.fitToHeight = 0
            ws.sheet_properties.pageSetUpPr.fitToPage = True
        listing.append(f"Table {n}  [Table_{n}.docx, Tables.xlsx sheet 'Table {n}', Table_{n}.csv, latex/Table_{n}.tex]\n{captxt}\n"
                       + "".join(f"Note: {x}\n" for x in notes))
        print(f"  Table {n}: {len(rows)} rows x {len(rows[0]) if rows else 0} columns, {len(notes)} note(s)")
    if wb is not None and tabs:
        wb.save(tmp / "Tables.xlsx")
    try:
        import docx
        alldoc = docx.Document()
        for n, captxt, rows, notes, spans in tables:
            add_docx_table(alldoc, n, captxt, rows, notes, spans)
            one = docx.Document()
            add_docx_table(one, 1, captxt, rows, notes, spans)
            one.paragraphs[0].runs[0].text = f"Table {n}. "
            one.save(tmp / f"Table_{n}.docx")
        if tables:
            alldoc.save(tmp / "Tables.docx")
    except ImportError:
        print("  python-docx not available: no Word tables (pip install python-docx)")

    (tmp / "Figures_and_tables.txt").write_text("\n".join(listing), encoding="utf-8")
    with zipfile.ZipFile(a.out, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(tmp.rglob("*")):
            if p.is_file():
                z.write(p, p.relative_to(tmp))
    shutil.rmtree(tmp)
    if missing:
        print(f"WARNING: figure files not found in {figdir}: {', '.join(missing)}")
    print(f"Written: {a.out}")


if __name__ == "__main__":
    main()
