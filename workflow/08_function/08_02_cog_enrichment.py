#!/usr/bin/env python3
"""
COG Functional Category Enrichment Analysis for HGT Genes
Author: Kilian Klages / Bioinformatics Pipeline
"""

import os
import glob
import argparse
import numpy as np
import pandas as pd
from scipy import stats

# Standard NCBI/eggNOG COG Category Definitions
COG_DESCRIPTIONS = {
    # Information Storage and Processing
    'J': ('Translation, ribosomal structure and biogenesis', 'Information Storage'),
    'A': ('RNA processing and modification', 'Information Storage'),
    'K': ('Transcription', 'Information Storage'),
    'L': ('Replication, recombination and repair', 'Information Storage'),
    'B': ('Chromatin structure and dynamics', 'Information Storage'),
    # Cellular Processes and Signaling
    'D': ('Cell cycle control, cell division, chromosome partitioning', 'Cellular Processes'),
    'Y': ('Nuclear structure', 'Cellular Processes'),
    'V': ('Defense mechanisms', 'Cellular Processes'),
    'T': ('Signal transduction mechanisms', 'Cellular Processes'),
    'M': ('Cell wall/membrane/envelope biogenesis', 'Cellular Processes'),
    'N': ('Cell motility', 'Cellular Processes'),
    'Z': ('Cytoskeleton', 'Cellular Processes'),
    'W': ('Extracellular structures', 'Cellular Processes'),
    'U': ('Intracellular trafficking, secretion, and vesicular transport', 'Cellular Processes'),
    'O': ('Posttranslational modification, protein turnover, chaperones', 'Cellular Processes'),
    'X': ('Mobilome: prophages, transposons', 'Cellular Processes'),
    # Metabolism
    'C': ('Energy production and conversion', 'Metabolism'),
    'G': ('Carbohydrate transport and metabolism', 'Metabolism'),
    'E': ('Amino acid transport and metabolism', 'Metabolism'),
    'F': ('Nucleotide transport and metabolism', 'Metabolism'),
    'H': ('Coenzyme transport and metabolism', 'Metabolism'),
    'I': ('Lipid transport and metabolism', 'Metabolism'),
    'P': ('Inorganic ion transport and metabolism', 'Metabolism'),
    'Q': ('Secondary metabolites biosynthesis, transport and catabolism', 'Metabolism'),
    # Poorly Characterized
    'R': ('General function prediction only', 'Poorly Characterized'),
    'S': ('Function unknown', 'Poorly Characterized'),
}

def benjamini_hochberg(p_values):
    p_values = np.asarray(p_values, dtype=float)
    n = len(p_values)
    if n == 0: return np.array([])
    order = np.argsort(p_values)
    ranked_p = p_values[order]
    q_values = np.zeros(n)
    min_q = 1.0
    for i in range(n - 1, -1, -1):
        rank = i + 1
        q = (ranked_p[i] * n) / rank
        min_q = min(min_q, q)
        q_values[i] = min_q
    adjusted = np.zeros(n)
    adjusted[order] = np.clip(q_values, 0.0, 1.0)
    return adjusted


# ----------------- LaTeX helpers -----------------
def latex_escape(text):
    """Escape characters that have a special meaning in LaTeX."""
    replacements = {
        '\\': r'\textbackslash{}', '&': r'\&', '%': r'\%', '$': r'\$', '#': r'\#',
        '_': r'\_', '{': r'\{', '}': r'\}', '~': r'\textasciitilde{}', '^': r'\^{}',
    }
    return ''.join(replacements.get(c, c) for c in str(text))


def latex_pvalue(p):
    """Format a p-value: plain decimals for >= 0.001, otherwise $m \\times 10^{e}$."""
    if pd.isna(p):
        return '--'
    if p == 0:
        return '0'
    if p >= 0.001:
        return f'{p:.3f}'
    mantissa, exponent = f'{p:.2e}'.split('e')
    return rf'${mantissa} \times 10^{{{int(exponent)}}}$'


def write_latex_table(df, path, n_hgt, n_bg, fdr_cutoff=0.05):
    """Write the results as a booktabs table scaled to the text width (needs booktabs, graphicx)."""
    caption = (
        r'COG category enrichment and depletion among HGT genes. '
        rf'{n_hgt} HGT genes were compared against {n_bg} COG-annotated genes that are not HGT genes. '
        r'Over-representation ($p$-value and FDR over) was tested with a one-sided Fisher\'s exact test and '
        r'depletion (FDR under) with the opposite tail; FDR is the Benjamini--Hochberg adjusted value, '
        r'computed separately for each direction across categories. '
        rf'Categories significantly over-represented (FDR over $\leq$ {fdr_cutoff}) are shown in bold; '
        rf'categories significantly depleted (FDR under $\leq$ {fdr_cutoff}) are marked with $\dagger$. '
        r'Fold enrichment is the percentage of HGT genes in a category divided by the percentage of non-HGT genes in it.'
    ).replace("\\'", "'")

    lines = [
        r'% Supplementary table. For "Table S5" numbering put this in the supplement after',
        r'% \renewcommand{\thetable}{S\arabic{table}} and \setcounter{table}{4}.',
        r'% Requires: \usepackage{booktabs} \usepackage{graphicx}',
        r'\begin{table}[htbp]',
        r'\centering',
        r'\footnotesize',
        r'\resizebox{\textwidth}{!}{%',
        r'\begin{tabular}{l p{5.2cm} r r r r r r r}',
        r'\toprule',
        r'Code & Description & HGT (n) & HGT (\%) & Non-HGT (\%) & Fold enrichment & $p$-value (over) & FDR (over) & FDR (under) \\',
        r'\midrule',
    ]

    for _, row in df.iterrows():
        over = row['FDR_enrichment'] <= fdr_cutoff
        under = row['FDR_depletion'] <= fdr_cutoff
        code = latex_escape(row['COG_Code']) + (r'$^{\dagger}$' if under else '')
        cells = [
            code,
            latex_escape(row['Description']),
            f"{int(row['HGT_Count'])}",
            f"{row['HGT_Freq'] * 100:.2f}",
            f"{row['Bg_Freq'] * 100:.2f}",
            f"{row['Fold_Enrichment']:.2f}",
            latex_pvalue(row['p_value_enrichment']),
            latex_pvalue(row['FDR_enrichment']),
            latex_pvalue(row['FDR_depletion']),
        ]
        if over:
            cells = [rf'\textbf{{{c}}}' for c in cells]
        lines.append(' & '.join(cells) + r' \\')

    lines += [
        r'\bottomrule',
        r'\end{tabular}}',
        rf'\caption{{{caption}}}',
        r'\label{tab:cog_enrichment_hgt}',
        r'\end{table}',
    ]

    with open(path, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines) + '\n')


def main():
    parser = argparse.ArgumentParser(description="COG Category Enrichment for HGT genes.")
    parser.add_argument("--hgt_csv", default="/data/kilian/stockholm_internship/paper_run/phylogeny_part/category_tables/final_hgt_table.csv", help="Path to hgt_genes.csv")
    parser.add_argument("--eggnog_dir", default="../database/eggnog_out", help="Path to eggnog output dir")
    parser.add_argument("--hgt_col", default="HGT_gene", help="HGT filter column (default: HGT_gene)")
    parser.add_argument("--out", default="cog_enrichment_all_hgt.csv", help="Output CSV")
    parser.add_argument("--plot", default="cog_enrichment_all_hgt.png", help="Output plot image")
    parser.add_argument("--latex", default="cog_enrichment_all_hgt.tex", help="Output LaTeX table ('none' to skip)")
    args = parser.parse_args()

    # 1. Load HGT proteins
    print(f"[*] Reading HGT file: {args.hgt_csv}")
    hgt_df = pd.read_csv(args.hgt_csv, low_memory=False)
    if args.hgt_col not in hgt_df.columns:
        raise SystemExit(f"[!] Column '{args.hgt_col}' not found in {args.hgt_csv}")
    filtered_df = hgt_df[hgt_df[args.hgt_col].astype(str).str.strip().isin(["1", "1.0", "True", "true"])]

    hgt_ids = set(filtered_df['Protein'].dropna().astype(str).str.strip())
    print(f"[*] Target HGT proteins ({args.hgt_col} == 1): {len(hgt_ids)}")

    # 2. Parse eggNOG annotations for COG categories
    files = sorted(glob.glob(os.path.join(args.eggnog_dir, "*.emapper.annotations")))
    if not files:
        files = sorted(glob.glob(os.path.join(args.eggnog_dir, "*.annotations")))
    print(f"[*] Parsing {len(files)} eggNOG annotation file(s)...")

    gene_to_cogs = {}
    all_genes = set()

    for fpath in files:
        fname = os.path.basename(fpath).split('.')[0]
        with open(fpath, 'r', encoding='utf-8', errors='replace') as fh:
            cog_idx = 6  # standard eggNOG v2 column index
            q_idx = 0
            for line in fh:
                if line.startswith('##'): continue
                if line.startswith('#query') or (line.startswith('#') and 'COG_category' in line):
                    header = line.lstrip('#').strip().split('\t')
                    if 'query' in header: q_idx = header.index('query')
                    if 'COG_category' in header: cog_idx = header.index('COG_category')
                    continue
                if not line.strip() or line.startswith('#'): continue

                cols = line.strip().split('\t')
                qid = cols[q_idx].strip() if q_idx < len(cols) else cols[0].strip()
                prot_id = qid.split('|')[-1].strip()
                canon_id = f"{fname}|{prot_id}" if '|' not in qid else qid
                all_genes.add(canon_id)

                if cog_idx < len(cols):
                    raw_cog = cols[cog_idx].strip()
                    if raw_cog and raw_cog != '-':
                        # Split multi-letter COGs (e.g., 'KT' -> ['K', 'T'])
                        cogs = [c for c in raw_cog if c in COG_DESCRIPTIONS]
                        if cogs:
                            gene_to_cogs[canon_id] = set(cogs)

    # 3. Define Universe and Study Set
    annotated_genes = set(gene_to_cogs.keys())
    hgt_in_universe = {g for g in annotated_genes if (g.split('|')[-1] in hgt_ids) or (g in hgt_ids)}

    N = len(annotated_genes)
    n = len(hgt_in_universe)

    print("\n" + "=" * 60)
    print("COG UNIVERSE SUMMARY")
    print("=" * 60)
    print(f"Total genes across all genomes:       {len(all_genes)}")
    print(f"Total genes with COG category:        {N} ({N/len(all_genes)*100:.1f}%)")
    print(f"Target HGT genes with COG category:   {n} ({n/len(hgt_ids)*100:.1f}%)")
    print("=" * 60)

    # 4. Statistical Testing per COG Category
    records = []
    all_cogs_present = sorted(list(COG_DESCRIPTIONS.keys()))

    for cog in all_cogs_present:
        desc, supercat = COG_DESCRIPTIONS[cog]
        k = sum(1 for g in hgt_in_universe if cog in gene_to_cogs[g])
        M = sum(1 for g in annotated_genes if cog in gene_to_cogs[g])

        if M == 0: continue

        # Contingency table:
        #                 In HGT       Not in HGT
        # Has COG:          k            M - k
        # No COG:          n - k     (N - n) - (M - k)
        table = [
            [k, M - k],
            [n - k, (N - n) - (M - k)]
        ]

        odds_ratio, p_val_greater = stats.fisher_exact(table, alternative='greater')
        _, p_val_two_sided = stats.fisher_exact(table, alternative='two-sided')

        # Lower tail: is the category depleted among HGT genes?
        _, p_val_less = stats.fisher_exact(table, alternative='less')

        # Background = all COG-annotated genes that are NOT HGT genes (HGT genes excluded)
        bg_k, bg_n = M - k, N - n
        hgt_freq = (k / n) if n > 0 else 0
        bg_freq = (bg_k / bg_n) if bg_n > 0 else 0
        fold_enr = hgt_freq / bg_freq if bg_freq > 0 else 0

        records.append({
            'COG_Code': cog,
            'Description': desc,
            'Supercategory': supercat,
            'HGT_Count': k,
            'HGT_Total': n,
            'HGT_Freq': hgt_freq,
            'Bg_Count': bg_k,
            'Bg_Total': bg_n,
            'Bg_Freq': bg_freq,
            'Fold_Enrichment': fold_enr,
            'Odds_Ratio': odds_ratio,
            'p_value_enrichment': p_val_greater,
            'p_value_depletion': p_val_less,
            'p_value_two_sided': p_val_two_sided
        })

    results_df = pd.DataFrame(records)
    # BH-FDR computed separately for each direction (over-representation / depletion)
    results_df['FDR_enrichment'] = benjamini_hochberg(results_df['p_value_enrichment'].values)
    results_df['FDR_depletion'] = benjamini_hochberg(results_df['p_value_depletion'].values)
    results_df['Direction'] = np.where(results_df['FDR_enrichment'] <= 0.05, 'Over',
                              np.where(results_df['FDR_depletion'] <= 0.05, 'Under', 'ns'))
    results_df = results_df.sort_values(by=['Fold_Enrichment', 'p_value_enrichment'], ascending=[False, True]).reset_index(drop=True)

    results_df.to_csv(args.out, index=False)
    print(f"\n[✓] Results saved to: {args.out}")

    # LaTeX table
    if args.latex.lower() != 'none':
        write_latex_table(results_df, args.latex, n_hgt=n, n_bg=N - n)
        print(f"[✓] LaTeX table saved to: {args.latex}")

    # 5. Display Formatted Output
    print("\n" + "=" * 95)
    print("COG CATEGORY ENRICHMENT IN HGT GENES")
    print("=" * 95)
    header = "{:<5} {:<42} {:<9} {:<9} {:<9} {:<10} {:<10} {:<10}"
    print(header.format("Code", "Description", "HGT %", "NonHGT %", "FoldEnr", "p (over)", "FDR over", "FDR under"))
    print("-" * 112)
    for _, row in results_df.iterrows():
        mark = "*" if row['Direction'] == 'Over' else ("†" if row['Direction'] == 'Under' else " ")
        print(header.format(
            f"[{row['COG_Code']}]",
            row['Description'][:40],
            f"{row['HGT_Freq']*100:.2f}%",
            f"{row['Bg_Freq']*100:.2f}%",
            f"{row['Fold_Enrichment']:.2f}",
            f"{row['p_value_enrichment']:.2e}",
            f"{row['FDR_enrichment']:.2e}",
            f"{row['FDR_depletion']:.2e} {mark}"
        ))
    print("=" * 112)
    print("(*) significant over-representation (FDR over <= 0.05); (†) significant depletion (FDR under <= 0.05)\n")

    # 6. Publication-grade Barplot
    if args.plot.lower() != 'none':
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt

            # Sort by Fold Enrichment ascending for horizontal bar chart
            plot_df = results_df.sort_values(by='Fold_Enrichment', ascending=True).copy()

            color_map = {
                'Information Storage': '#4C72B0',
                'Cellular Processes': '#55A868',
                'Metabolism': '#C44E52',
                'Poorly Characterized': '#8172B2'
            }
            bar_colors = [color_map.get(s, '#7f7f7f') for s in plot_df['Supercategory']]

            fig, ax = plt.subplots(figsize=(10, 8))
            bars = ax.barh(plot_df['COG_Code'] + ": " + plot_df['Description'], plot_df['Fold_Enrichment'], color=bar_colors, edgecolor='black', alpha=0.85)

            # Add reference line at Fold Enrichment = 1.0 (neutral)
            ax.axvline(1.0, color='red', linestyle='--', linewidth=1.5, label='Genome Background (FoldEnr = 1.0)')
            ax.set_ylim(-0.6, len(plot_df) - 0.4)

            # Add asterisks for significant ones
            for idx, (_, row) in enumerate(plot_df.iterrows()):
                if row['FDR_enrichment'] <= 0.05:
                    ax.text(row['Fold_Enrichment'] + 0.05, idx, '*', va='center', fontweight='bold', color='black', fontsize=12)
                elif row['FDR_depletion'] <= 0.05:
                    ax.text(row['Fold_Enrichment'] + 0.05, idx, '†', va='center', fontweight='bold', color='black', fontsize=12)

            # Supercategory legend
            legend_elements = [plt.Rectangle((0,0),1,1, facecolor=color, edgecolor='black', label=cat)
                               for cat, color in color_map.items()]
            legend_elements.append(plt.Line2D([0], [0], color='red', linestyle='--', label='Background Baseline'))
            ax.legend(handles=legend_elements, loc='lower right', frameon=True)

            ax.set_xlabel('Fold Enrichment in HGT Genes (Study % / Background %)', fontsize=12, fontweight='bold')
            plt.tight_layout()
            plt.savefig(args.plot, dpi=300, bbox_inches='tight')
            print(f"[✓] Publication barplot saved to: {args.plot}")
        except Exception as e:
            print(f"[*] Note: Plot generation skipped ({e})")

if __name__ == "__main__":
    main()
