#!/usr/bin/env python3
"""
13_00_build_bgc_control_fastas.py
-----------------------------------------
Builds the bgc_control/ directory structure needed for the control BLAST
run, analogous to how hgt_proteins.faa was used as DIAMOND query input in
tgt_extract.sh:

    bgc_control/
        <GENOME_ID>/
            <GENOME_ID>_control_proteins.faa   <- all of this genome's
                                                   sampled non-HGT BGC
                                                   protein sequences

Input: bgc_non_hgt_sample.csv (genome_id, locus_tag) from
       10_06_sample_bgc_non_hgt.py.

Protein sequences are pulled from all_bgc_proteins.faa (built by
10_07_extract_bgc_protein_fasta.py), NOT from external per-genome .faa
files. This matters: bgc_non_hgt_sample.csv's locus tags were parsed
directly out of the AntiSMASH BGC .gbk files, and different genomes in
this dataset carry different locus-tag conventions inside those gbk
files (some original NCBI/RefSeq "_RS..." tags, some Bakta-reannotation
tags) that do NOT reliably match the locus tags in frankia_faas/ or
bakta_output/. all_bgc_proteins.faa was extracted from those same gbk
files, so its locus tags are guaranteed to match.

all_bgc_proteins.faa headers look like:
    >{genome_id}|{bgc_id}|{locus_tag} {product}
"""

import os
import argparse
import pandas as pd
from Bio import SeqIO

SAMPLE_CSV = "bgc_non_hgt_sample.csv"
BGC_PROTEINS_FASTA = "all_bgc_proteins.faa"
OUT_ROOT = "bgc_control"


def parse_bgc_proteins_fasta(path):
    """Returns dict (genome_id, locus_tag) -> SeqRecord."""
    lookup = {}
    for record in SeqIO.parse(path, "fasta"):
        parts = record.description.split("|")
        if len(parts) < 3:
            continue
        genome_id, bgc_id, rest = parts[0], parts[1], parts[2]
        locus_tag = rest.split(" ")[0]
        # give the extracted record a clean id/description for the output FASTA
        record.id = locus_tag
        record.description = f"{genome_id}|{bgc_id}|{locus_tag}"
        lookup[(genome_id, locus_tag)] = record
    return lookup


def main():
    parser = argparse.ArgumentParser(description="Build per-genome control-protein FASTAs from the non-HGT BGC sample.")
    parser.add_argument("--sample-csv", default=SAMPLE_CSV)
    parser.add_argument("--bgc-proteins-fasta", default=BGC_PROTEINS_FASTA)
    parser.add_argument("--out-root", default=OUT_ROOT)
    args = parser.parse_args()

    if not os.path.exists(args.sample_csv):
        print(f"❌ Error: sample CSV not found at {args.sample_csv}")
        return
    if not os.path.exists(args.bgc_proteins_fasta):
        print(f"❌ Error: {args.bgc_proteins_fasta} not found (run 10_07_extract_bgc_protein_fasta.py first)")
        return

    sample_df = pd.read_csv(args.sample_csv)
    sample_df["genome_id"] = sample_df["genome_id"].astype(str).str.strip()
    sample_df["locus_tag"] = sample_df["locus_tag"].astype(str).str.strip()

    genome_to_loci = sample_df.groupby("genome_id")["locus_tag"].apply(set).to_dict()
    print(f"Loaded {len(sample_df)} sampled genes across {len(genome_to_loci)} genomes.\n")

    print(f"Indexing {args.bgc_proteins_fasta}...")
    lookup = parse_bgc_proteins_fasta(args.bgc_proteins_fasta)
    print(f"  -> {len(lookup):,} (genome_id, locus_tag) protein sequences indexed.\n")

    os.makedirs(args.out_root, exist_ok=True)
    genome_list_written = []

    total_written = 0
    for genome_id, wanted_loci in sorted(genome_to_loci.items()):
        matched = []
        missing = []
        for locus_tag in wanted_loci:
            rec = lookup.get((genome_id, locus_tag))
            if rec is not None:
                matched.append(rec)
            else:
                missing.append(locus_tag)

        if missing:
            print(f"⚠️  {genome_id}: {len(missing)}/{len(wanted_loci)} sampled locus tags not found "
                  f"in {args.bgc_proteins_fasta}: {sorted(missing)[:5]}{'...' if len(missing) > 5 else ''}")

        if not matched:
            print(f"  -> {genome_id}: 0 sequences matched, skipping (no output file written).")
            continue

        genome_out_dir = os.path.join(args.out_root, genome_id)
        os.makedirs(genome_out_dir, exist_ok=True)
        out_path = os.path.join(genome_out_dir, f"{genome_id}_control_proteins.faa")
        SeqIO.write(matched, out_path, "fasta")

        print(f"  -> {genome_id}: wrote {len(matched)} sequences to {out_path}")
        total_written += len(matched)
        genome_list_written.append(genome_id)

    genome_list_path = os.path.join(args.out_root, "bgc_control_genomes.txt")
    with open(genome_list_path, "w") as fh:
        fh.write("\n".join(genome_list_written) + "\n")

    print(f"\n✅ Done. {total_written} control protein sequences written across "
          f"{len(genome_list_written)} genomes.")
    print(f"✅ Genome list for the SLURM array written to {genome_list_path} "
          f"({len(genome_list_written)} lines — set --array=1-{len(genome_list_written)}).")


if __name__ == "__main__":
    main()
