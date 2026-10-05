# Changes still needed before publication

Generated from script_map.tsv. Delete this file once everything is done.

## Scripts to fix or check

- [ ] `figures/fig6_circular_genome.py` (from `visualize_genome_hgt_v3.py`, FIX): Uses HGT_gene == 1, not the final foreign set (6,190 genes; foreign_hgt column); reads the RUN_ID 1 BGC table.
- [ ] `figures/fig7_bgc_gene_maps.py` (from `visualize_linear_bgcs.py`, FIX): Same HGT_gene issue.
- [ ] `tables/table2_darkhorse_comparison.py` (from `compare_gtari.py`, FIX): Rename 'Gtari' to Tisa et al. 2016; input Ghatari_analysis_results.txt goes to data/. Uses P_total >= 0.30 from an older table; switch to the final foreign set (6,190 genes; foreign_hgt column).
- [ ] `tables/table3_donor_genera.py` (from `plot_donor_distributions.py`, CHECK): Uses HGT_gene == 1 and excludes Frankia donors by name. Keep only if it produced Table 3, then switch to the 916 external-donor genes (hgt_class == foreign_external).
- [ ] `tables/tableS4_gene_inventory.py` (from `build_master_hgt_table.py`, FIX): Uses old tier names (T1, T2, T-IGX, 'Xenolog'); align with the paper's terms. Placeholder columns (MGE, block) should be filled or removed.
- [ ] `workflow/01_genomes/01_02_bakta_annotate.sh` (from `01_bakta_annotation.sh`, FIX): Input list is 'genome_JB3.txt' and output points to the old HGTphyloDetect_analysis folder; read both from config. No --array line in the header (set at submission); document it.
- [ ] `workflow/02_bgc/02_01_antismash.sh` (from `antismash_array.sh`, FIX): Runs three different input strategies (GFF, existing GBK, prodigal-only). Genomes run from GBK or prodigal have locus tags that do not match the Bakta IDs used for HGT genes, so the BGC-HGT overlap (10_05) can miss HGT genes in those genomes. Run uniformly on Bakta output or match genes by coordinates.
- [ ] `workflow/02_bgc/02_03_bigscape_summary.py` (from `10_03_bigscape_summary.py`, FIX): Uses BiG-SCAPE RUN_ID = 2 and writes paper_run/bigscape_summary/all_bgcs_mapped.tsv; 11_09 and bigscape_plots use RUN_ID = 1 and write a second all_bgcs_mapped.tsv. Decide which run is reported and keep one script.
- [ ] `workflow/02_bgc/02_07_bgc_hgt_density.py` (from `10_07_analyze_bgc_non_frankia_hgts.py`, CHECK): Uses pangenome classes from count_proj/count_alerax_reconciliation.tsv, not classify_pangenome.py output; make sure both give the same classes. Keep if it produces the '243 BGCs' number.
- [ ] `workflow/03_alien_index/03_01_build_diamond_db.sh` (from `03_1_build_cr_db.sh`, FIX): Writes nr_frankia_tax.dmnd; 03_2 reads combined_tax.dmnd. Inputs all_frankia_proteins_v2.faa and merged_taxonmap.tsv.gz come from missing scripts. Record nr download date.
- [ ] `workflow/03_alien_index/03_02_diamond_search.sh` (from `03_2_run_diamond_combined.sh`, FIX): QUERY points to a .tsv file, DB name differs from 03_1, output is frankia_vs_combined.tsv but 03_3 reads frankia_vs_combined_fast_v2.tsv. Uses --no-self-hits, yet the AI normalisation needs self-hit bitscores (taken from blast_complete.tsv in build_annotated_table.py). Upload the command that actually produced frankia_vs_combined_fast_v2.tsv.
- [ ] `workflow/03_alien_index/03_03_alien_index.py` (from `analyze_hgt_combined_final.py`, FIX): Ingroup is detected by genus names (Frankia/Protofrankia/Parafrankia/Pseudofrankia) in names/titles; the TaxID test (85013, 1854) only matches if staxids is exactly that ID, so 'order Frankiales' in Methods is wrong. Column 'AI_norm' here is NOT normalised (raw bitscore difference); normalisation happens in build_annotated_table.py. Output name has '_test'.
- [ ] `workflow/03_alien_index/03_05_donor_assemblies.py` (from `06_4_summarize_global_donors.py`, FIX): Personal e-mail hard-coded (Entrez.email); read from environment variable. One assembly per donor species (page_size 1); document the tier order.
- [ ] `workflow/03_alien_index/03_06_filter_donors.py` (from `06_7_filter_donor_summary.py`, FIX): Must run BEFORE 06_5 (numbering wrong). Drops candidates whose best outgroup hit is eukaryotic (Methods says hits were discarded). Manual KNOWN_BACTERIA list must be documented.
- [ ] `workflow/04_phylogenies/04_03_bakta_missing_donors.sh` (from `07_03_bakta_annotation_missing.sh`, FIX): Currently edited for a single Frankia genome (frankia_cas2.txt, array 1-1, output frankia_genomes). Restore the donor version (input missing_genomes/*.fna, output donor_genomes).
- [ ] `workflow/04_phylogenies/04_05_gtotree.sh` (from `09_02_run_gtotree_array.sh`, FIX): No -t or -D flag, so GToTree did not add NCBI/GTDB taxonomy here; remove GTDB/TaxonKit from Methods unless the reference tree used them. Uses -B (best-hit mode) and -F; describe both. Array size hard-coded (1-38).
- [ ] `workflow/04_phylogenies/04_07_filter_to_species_tree.py` (from `09_07_diagnose_and_filter_hgt.py`, FIX): Overwrites its own input tree_outgroups.csv; write a new file instead. Uses second_run.txt; use the full genome list.
- [ ] `workflow/04_phylogenies/04_08_family_dbs.sh` (from `09_05_build_targeted_dbs.sh`, CHECK): Builds the database from fasta_files.txt (all donors), not only donors kept in the species tree; families containing removed donors are later dropped by 09_12. Uses second_run.txt.
- [ ] `workflow/04_phylogenies/04_10_check_families.py` (from `check_targeted_families.py`, CHECK): Legacy paths (final_analysis/combined_hgt). Keep only if it produced the 54.9% proxy statistic; its input protein_to_exact_assembly_mapping.csv comes from a missing script.
- [ ] `workflow/04_phylogenies/04_11_gene_tree_tasks.sh` (from `09_09_prep_gene_trees.sh`, FIX): With set -e, '((total_fa++))' exits when the counter is 0; use 'total_fa=$((total_fa+1))'. Output name differs from what 09_10 reads (step3_eligible_ge4.txt).
- [ ] `workflow/05_reconciliation/05_03_extract_transfers.py` (from `10_01_extract_alerax_transfers.py`, FIX): Takes the FIRST line of meanTransfers.txt with the right recipient as the best donor; correct only if the file is sorted by frequency. Select the maximum explicitly. P_total is 'transfers_to' of the recipient species for the whole family.
- [ ] `workflow/05_reconciliation/05_04_annotate_transfers.py` (from `build_annotated_table.py`, FIX): Computes the normalised initial AI. Frankia_Donor = 1 only if the donor label is a Frankia genome ID, so internal-node donors ('Node_...') are counted as external even when they lie inside Frankia. Check how many of the 918 are node donors.
- [ ] `workflow/05_reconciliation/05_05_family_alien_index.py` (from `fix_family_ai.py`, NEW): Replaces calculate_family_ai.py (ingroup and self-hit fixes, repeated family search).
- [ ] `workflow/05_reconciliation/05_06_classify_hgt_sets.py` (from `classify_hgt_sets.py`, NEW): Defines all HGT sets; replaces hgt_filter_steps.py.
- [ ] `workflow/06_controls/06_04_control_transfer_report.py` (from `count_2.py`, RENAME): Not related to Count; extracts AleRax transfer frequencies for the controls and checks consistency.
- [ ] `workflow/06_controls/06_05_compare_candidates_controls.py` (from `hallucination_check.py`, FIX): Default input is final_hgt_table.csv (circular); use all reconciled candidates and '>=' thresholds. Mann-Whitney is one-sided. Rename.
- [ ] `workflow/07_pangenome/07_04_merge_count.py` (from `integrate_count_with_hgt.py`, FIX): Keep the merge; remove the old multi-gain statistics (threshold 1.05, biased controls), now replaced by count_prevalence_matched.py.
- [ ] `workflow/07_pangenome/07_05_count_prevalence_matched.py` (from `count_controls.py`, NEW): If copied from count_controls.py, check that it is the prevalence-matched version (Mantel-Haenszel by prevalence).
- [ ] `workflow/08_function/08_01_extract_hgt_proteins.py` (from `10_02_extract_confirmed_fasta.py`, CHECK): Keep if it produced the eggNOG input; otherwise archive. Uses P_total >= 0.30 only (not the final foreign set (6,190 genes; foreign_hgt column)).
- [ ] `workflow/08_function/08_02_cog_enrichment.py` (from `cog_enrichment.py`, NEW): Check that it reads the final foreign set (category_tables/final_hgt_table.csv).
- [ ] `workflow/11_genome_load/11_01_checkm2_vs_hgt_count.py` (from `make_checkm2_vs_hgt_count.py`, NEW): Check that it counts the final foreign set per genome.
- [ ] `workflow/13_donors/13_01_extract_donor_genus.py` (from `extract_donor_genus.py`, NEW): Check that it reads the final foreign set (category_tables/final_hgt_table.csv).
- [ ] `workflow/13_donors/13_02_resolve_taxonomy.py` (from `resolve_taxonomy.py`, FIX): Personal e-mail hard-coded. Input donor_genus_counts.csv comes from a missing script (extract_donor_genus.py). Uses Entrez, not ete3 or TaxonKit: change Methods 3.15.

## Scripts to merge into another script

- [ ] `11_09_bgc_overview.py` -> 02_03_bigscape_summary.py: Same docstring as bigscape_plots.py (RUN_ID = 1). Duplicate.
- [ ] `bigscape_plots.py` -> figures/figS1_S2_bgc_overview.py: Duplicate of 11_09 with plotting; keep only the plotting part as the Fig. S1/S2 script.
- [ ] `run_analyze_hgt.sh` -> 03_03_alien_index.py: Two-line SLURM wrapper.
- [ ] `06_3_reorganize_results.py` -> 03_04_split_by_genome.py: Write into per-genome folders directly.
- [ ] `09_8_2_extract_only.sh` -> 04_09 (--extract-only): Re-run helper.
- [ ] `11_06_run_hgt_extract_parallel.sh` -> 04_09 (--local): Gandalf/tmux variant of 09_08; header says paths are guesses.
- [ ] `16_01_prep_control_alerax.py` -> 05_01 (--data-dir controls): Third copy of the same script.
- [ ] `submit_alerax_all.sh` -> 05_02 (--data-dir controls): Control run. ALERAX_BIN set to a directory. Writes logs with the same names into the same folder as the main run, overwriting the main AleRax logs.

## Scripts still missing

- [ ] `fig3_hgt_per_genome.py` -> `figures/fig3_hgt_per_genome.py`
- [ ] `collect_versions.sh` -> `tools/collect_versions.sh`
- [ ] Scripts not in script_map.tsv (see the README checklist), e.g. COG enrichment, MGE prediction and BED files, OrthoFinder/Count runs, reference species tree
