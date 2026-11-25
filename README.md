# Horizontal gene transfer in the family Frankiaceae

Code for Klages K, de Vries S, Pawlowski K. *Horizontal gene transfer in the family Frankiaceae*.

The workflow identifies horizontally acquired genes in 109 genomes of the Frankiaceae
(*Frankia*, *Candidatus* Protofrankia/*Protofrankia*, *Parafrankia*, *Pseudofrankia*). It combines
a normalized Alien Index screen against NCBI nr with gene tree–species tree reconciliation in
AleRax, and relates the acquired genes to donor taxonomy, mobile genetic elements, biosynthetic
gene clusters (BGCs), the pangenome, functional categories, gene expression and the sampling
density of the species tree.

**Data** (annotations, species and gene trees with alignments, reconciliation summaries, per-gene HGT
inventory, BGC predictions, isolation distances, supplementary tables):
Zenodo, [doi:10.5281/zenodo.23881532](https://doi.org/10.5281/zenodo.23881532).
**Genome accessions:** Supplementary Table S9 of the paper.

## Repository layout

```
config/            paths and thresholds (edit config.sh / config.yaml once)
envs/              conda environment files, one per tool group
data/              small inputs: genome list, cluster assignments, Tisa et al. (2016) counts
workflow/          analysis steps, run in numerical order
  01_genomes/          Bakta annotation, CheckM2
  02_bgc/              antiSMASH, BiG-SCAPE, BGC gene tables, BGC enrichment
  03_alien_index/      DIAMOND against nr + Frankiaceae, Alien Index, donor assemblies
  04_phylogenies/      donor proteomes, GToTree, species trees, gene families, gene trees
  05_reconciliation/   AleRax inputs and runs, transfer extraction, family-level AI, HGT sets
  06_controls/         negative controls: sampling, families, trees, reconciliation, comparison
  07_pangenome/        OrthoFinder orthogroups, pangenome classes, Count
  08_function/         eggNOG-mapper, COG enrichment
  09_mge/              ISEScan, geNomad, IntegronFinder, MGE proximity
  10_transcriptomics/  nf-core/rnaseq, transcription of HGT and BGC genes
  11_genome_load/      HGT load per genome and cluster, genome quality and size, PGLS,
                       contig check, isolation in the species tree
  12_intra_genus/      transfers between clusters
  13_donors/           donor genus extraction and NCBI lineages
figures/           one script (or folder) per figure
tables/            one script per main-text table
supplement/        Supplementary Tables S1–S10 (Excel and LaTeX) and the scripts that build them
tools/             helpers for the manuscript (export of figures and tables)
```

Each script states its inputs, outputs and usage in its header and reads paths from
`config/`. SLURM wrappers for the HPC steps are in the same folders (`*_slurm.sh`); local
runs use GNU Parallel.

## Key definitions

All thresholds are set in `config/`.

- **Candidate:** normalized Alien Index > 0 against NCBI nr plus the 109 Frankiaceae proteomes
  (11,794 candidates after filtering).
- **Foreign HGT gene** (n = 6,190): family-level Alien Index > 0 and total transfer frequency
  *P*<sub>total</sub> ≥ 0.30, with a donor outside the Frankiaceae or an unresolved donor.
- **Donor-resolved:** a single donor branch with donor-specific frequency *P*<sub>donor</sub> ≥ 0.30
  (916 foreign HGT genes).
- **Transfer within the family:** *P*<sub>total</sub> ≥ 0.30 with a Frankiaceae donor branch
  (497 transfers).
- **Isolation:** terminal branch length and distance to the nearest other sampled genome in the
  138-marker species tree (substitutions per site). Because the Alien Index only detects acquisitions
  not shared with sampled relatives, HGT load correlates with isolation (Spearman ρ = 0.80); loads are
  therefore reported as descriptive.

These sets are created once, in `workflow/05_reconciliation/05_06_classify_hgt_sets.py`;
every later script reads the resulting flags instead of re-deriving them.

## Figures and tables

| Item | Script |
|---|---|
| Fig. 1 species tree with HGT load | `figures/fig1_itol_datasets.py` (datasets for iTOL) |
| Fig. 2 classification of candidates | `figures/fig2_decision_tree.py` |
| Fig. 3 donor taxonomy | `figures/fig3_donor_sunburst.py` |
| Fig. 4 BGCs per genome, BGC categories, COG enrichment | `figures/fig4_bgc_cog_panels.py` |
| Fig. 5 circular genome map and BGC gene maps | `figures/fig5_circular_genome.py`, `figures/fig5_bgc_gene_maps.py`, `figures/fig5_composite.py` |
| Fig. 6 transfers between clusters | `workflow/12_intra_genus/12_01_cluster_transfers.py` |
| Suppl. Fig. S1 tanglegram | `figures/figS1_tanglegram/` (`01_midpoint_root.py`, `02_plot_tanglegram.py`) |
| Table 1 comparison with DarkHorse | `tables/table1_darkhorse_comparison.py` |
| Table 2 donor genera | `tables/table2_donor_genera.py` |
| Table 3 MGE proximity | `workflow/09_mge/09_03_mge_proximity.py` |
| Table 4 pangenome categories | `workflow/07_pangenome/07_02_classify_pangenome.py` |
| Table 5 HGT genes inside BGCs | `workflow/02_bgc/02_06_bgc_enrichment.py` |
| Isolation analysis (Section 2.3) | `workflow/11_genome_load/11_06_isolation.py` |

**Supplementary tables** (`supplement/make_supplement_tables.py`; `supplement/add_bgc_sheet.py` adds the
BGC sheet to an existing workbook and renumbers sheets and citations):
S1 threshold sweep, S2 *Count* gains by prevalence class, S3 per-gene HGT inventory, S4 proximity to
mobile genetic elements, S5 pangenome categories, S6 COG enrichment, S7 BGCs per genome and category,
S8 EuI1c BGC and HGT expression, S9 genome list with accessions, CheckM2 statistics and genome sizes,
S10 HGT load per cluster and robustness to misbinned contigs. Numbering follows the order of first
citation in the manuscript.

**Manuscript tools:** `tools/export_figures_tables.py` collects all figures (with numbers as in the
paper) and tables (Word, Excel, CSV and LaTeX) of the main text into one zip file.

### Running the figure scripts

```bash
# Fig. 4 (colour-blind-safe palettes, numbered cluster strip)
python3 figures/fig4_bgc_cog_panels.py --bgc-tsv all_bgcs_mapped.tsv --cog cog_enrichment_all_hgt.csv \
    --clusters data/clusters_final_109.txt --names data/genome_name_list.txt --out Figure4_bgc_cog

# Fig. 5a (font scale set for the printed panel width; --bakta-tsv draws the real strand ring)
python3 figures/fig5_circular_genome.py --strain GCF_023243045.1 --bakta-tsv <strain>.tsv --panel-width 6.7

# Suppl. Fig. S1 (species tree pruned to the gene family, single-genus clades collapsed)
python3 figures/figS1_tanglegram/02_plot_tanglegram.py --species <species_tree> --gene <gene_tree> \
    --clusters data/clusters_final_109.txt --names data/genome_name_list.txt \
    --highlight-genes <protein IDs> --highlight-genomes <genome IDs> --label-ids <protein IDs>
```

Cluster colours (Okabe–Ito) are shared by all figures: cluster 1 *Frankia* `#0072B2`, cluster 2
*Ca.* Protofrankia/*Protofrankia* `#CC79A7`, cluster 3 *Parafrankia* `#009E73`, cluster 4
*Pseudofrankia* `#000000`.

## Software

| Step | Tool | Version | Environment |
|---|---|---|---|
| Annotation | Bakta | 1.12.0 | `envs/bakta.yml` |
| Genome quality | CheckM2 | 1.1.0 | `envs/checkm2.yml` |
| BGCs | antiSMASH | 8.dev0, commit 56b560a | `envs/antismash.yml` |
| BGC families | BiG-SCAPE | 2.0.3 | `envs/bigscape.yml` |
| Similarity search | DIAMOND | 2.1.23 | `envs/main.yml` |
| Marker genes | GToTree (HMMER 3.4, MUSCLE 5.1, trimAl 1.5.rev1) | 1.8.19 | `envs/gtotree.yml` |
| Alignment | MAFFT | 7.525 | `envs/gene_trees.yml` |
| Trees | IQ-TREE | 2.2.5 (gene and per-genome trees), 3.1.3 (reference tree) | `envs/gene_trees.yml` |
| Reconciliation | AleRax | 1.4.0 | built from source |
| Orthology | OrthoFinder | 3.0.1b1 | `envs/orthofinder.yml` |
| Phyletic profiles | Count | Java |
| Functional annotation | eggNOG-mapper | 2.1.15, DB 5.0.2 | `envs/emapper.yml` |
| MGEs | ISEScan 1.7.3, geNomad 1.12.0, IntegronFinder 2.0.6 | | `envs/mge.yml` |
| RNA-seq | nf-core/rnaseq 3.26.0 (Nextflow 26.04.6; STAR, Salmon) | | `envs/nextflow.yml` |
| Statistics | Python 3.11.14 (pandas 3.0.5, NumPy 2.4.2, SciPy 1.17.1, statsmodels 0.15.0); R 4.5.3 (ape 5.8-1) | | `envs/main.yml`, `envs/r_phylo.yml` |
| Figures | matplotlib 3.11.1, seaborn 0.13.2; tree drawing with iTOL (web) | | `envs/main.yml` |
| Tables and tools | openpyxl, python-docx (export of tables) | | `envs/main.yml` |
| Parallelization | GNU Parallel | 20260722 | `envs/main.yml` |

Export an environment with `conda env export --no-builds -n <env> > envs/<env>.yml`.

## License

MIT (see `LICENSE`).
