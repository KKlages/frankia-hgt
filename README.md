# Horizontal gene transfer in the genus *Frankia*

Code for Klages et al. (in prep.), *Horizontal gene transfer in the genus Frankia*.
The workflow identifies horizontally acquired genes in 109 *Frankia* genomes by
combining an Alien Index screen with gene tree–species tree reconciliation (AleRax),
and relates them to biosynthetic gene clusters, mobile genetic elements, the
pangenome and gene expression.

Archived version: Zenodo DOI `TODO`.

## Repository layout

```
config/          paths and thresholds (edit config.sh / config.yaml once)
envs/            conda environment files, one per tool group
data/            small inputs: genome list, clusters, Tisa et al. 2016 counts
workflow/        analysis steps, run in numerical order
  01_genomes/        download, Bakta annotation, CheckM2
  02_bgc/            antiSMASH, BiG-SCAPE, BGC gene tables, BGC enrichment
  03_alien_index/    DIAMOND vs nr + Frankia, Alien Index, donor assemblies
  04_phylogenies/    donor proteomes, GToTree, species trees, gene families, gene trees
  05_reconciliation/ AleRax inputs and runs, transfer extraction, family AI, HGT sets
  06_controls/       negative-control sampling, families, trees, reconciliation, comparison
  07_pangenome/      OrthoFinder, pangenome classes, Count
  08_function/       eggNOG-mapper, COG enrichment
  09_mge/            ISEScan, geNomad, IntegronFinder, MGE proximity
  10_transcriptomics/ nf-core/rnaseq, expression of HGT and BGC genes
  11_genome_load/    CheckM2 and genome-size correlations, PGLS
  12_intra_genus/    transfers between clusters
  13_donors/         donor genus extraction and NCBI lineages
figures/         one script per figure (see table below)
tables/          one script per table
```

Each script states its inputs, outputs and usage in its header, reads paths from
`config/`, and can be run on its own. SLURM wrappers for the HPC steps are in the
same folders (`*_slurm.sh`); local versions use GNU Parallel.

## Software

| Step | Tool | Version | Environment |
|---|---|---|---|
| Annotation | Bakta | 1.12.0 (DB `TODO`) | `envs/bakta.yml` |
| Genome quality | CheckM2 | 1.1.0 | `envs/checkm2.yml` |
| BGCs | antiSMASH | 8.dev0, commit 56b560a | `envs/antismash.yml` |
| BGC families | BiG-SCAPE | 2.0.3 | `envs/bigscape.yml` |
| Similarity search | DIAMOND | 2.1.23 | `envs/main.yml` |
| Marker genes | GToTree 1.8.19 (HMMER 3.4, MUSCLE 5.1, trimAl 1.5.rev1) | | `envs/gtotree.yml` |
| Alignment | MAFFT | 7.525 | `envs/gene_trees.yml` |
| Trees | IQ-TREE | 2.2.5 (gene and per-genome trees), 3.1.3 (reference tree) | `envs/gene_trees.yml` |
| Reconciliation | AleRax | 1.4.0 | built from source |
| Orthology | OrthoFinder | 3.0.1b1 | `envs/orthofinder.yml` |
| Phyletic profiles | Count | `TODO` | Java |
| Functional annotation | eggNOG-mapper | 2.1.15, DB 5.0.2 | `envs/emapper.yml` |
| MGEs | ISEScan 1.7.3, geNomad 1.12.0, IntegronFinder 2.0.6 | | `envs/mge.yml` |
| RNA-seq | nf-core/rnaseq `TODO` (Nextflow 26.04.6) | | `envs/nextflow.yml` |
| Statistics | Python 3.11 (pandas, SciPy, statsmodels); R 4.5.3 (ape, phylolm) | | `envs/main.yml`, `envs/r_phylo.yml` |

Export the environments with `conda env export --no-builds -n <env> > envs/<env>.yml`.

## Figures and tables

| Item | Script |
|---|---|
| Fig. 1 species tree | `TODO` (rendered in `TODO`, e.g. iTOL) |
| Fig. 2 classification of candidates | `figures/fig2_decision_tree.py` |
| Fig. 3 HGT genes per genome | `figures/fig3_hgt_per_genome.py` |
| Fig. 4 donor taxonomy | `figures/fig4_donor_sunburst.py` |
| Fig. 5 COG enrichment | `TODO` (`workflow/08_function/08_03_cog_enrichment.py`) |
| Fig. 6 circular genome map | `figures/fig6_circular_genome.py` |
| Fig. 7 BGC gene maps | `figures/fig7_bgc_gene_maps.py` |
| Fig. 8 transfers between clusters | `workflow/12_intra_genus/12_01_cluster_transfers.py` |
| Fig. S1–S2 BGC overview | `figures/figS1_S2_bgc_overview.py` |
| Fig. S3 tanglegram | `TODO` |
| Table 2 DarkHorse comparison | `tables/table2_darkhorse_comparison.py` |
| Table 3 donor genera | `tables/table3_donor_genera.py` |
| Table 4 MGE proximity | `workflow/09_mge/09_03_mge_proximity.py` |
| Table S4 per-gene inventory | `tables/tableS4_gene_inventory.py` |
| Table S6 Count prevalence classes | `workflow/07_pangenome/07_05_count_prevalence_matched.py` |

(Figure numbers follow the current manuscript; update after the final order is fixed.)

## Key definitions

All thresholds live in `config/`:

- Candidate: normalised Alien Index > 0 against NCBI nr plus the 109 *Frankia* proteomes.
- Foreign HGT gene (n = 6,145): family-level AI > 0 and total transfer frequency ≥ 0.30,
  donor outside *Frankia* or unresolved.
- Donor-resolved: a single donor branch with donor-specific frequency ≥ 0.30.
- Intra-genus transfer: total transfer frequency ≥ 0.30 with a *Frankia* donor branch.

These sets are created once, in `workflow/05_reconciliation/05_06_classify_hgt_sets.py`,
and every later script reads the resulting flag instead of re-deriving it.

## Scripts still to be added

- [ ] Download and curation of the 109 *Frankia* genomes; header renaming; TaxID map (`all_frankia_with_taxid.tsv`)
- [ ] nr download and DIAMOND taxonomy map (`merged_taxonmap.tsv.gz`)
- [ ] The exact DIAMOND command that produced `frankia_vs_combined_fast_v2.tsv`
- [ ] Reference species tree (GToTree Actinobacteria set + IQ-TREE 3 command)
- [ ] BiG-SCAPE run command
- [ ] `alerax_donor_transfer_summary_fixed.csv` (what was fixed?)
- [ ] Classification into HGT sets / `category_tables/` (`final_hgt_table.csv`, `frankia_internal_transfers.csv`)
- [ ] OrthoFinder run and `add_orthogroups.py`
- [ ] Count input and run command
- [ ] eggNOG-mapper run and COG enrichment
- [ ] ISEScan / geNomad / IntegronFinder runs and MGE BED construction
- [ ] Recalculation of the Alien Index for the negative controls (`control_ai_recalculated.csv`)
- [ ] CheckM2 and genome-size correlations (`checkm2_vs_hgt_count.csv`) and `pgls_hgt_load.R`
- [ ] Donor genus extraction (`extract_donor_genus.py`)
- [ ] Assembly-proxy statistic (54.9%) and `protein_to_exact_assembly_mapping.csv`
- [ ] Tanglegram (Fig. S3)

## License

MIT (see `LICENSE`).
