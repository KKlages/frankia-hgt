#!/usr/bin/env python3
"""
11_01_extract_bgc_protein_fasta.py
-----------------------------------------
Parses every AntiSMASH .gbk file referenced in the BGC TSV (same file used
by 10_05_test_bgc_hgt_enrichment.py) and writes ONE combined FASTA file
containing the protein (translation) sequence of every CDS located inside
a BGC region.

Header format:
    >{genome_id}|{bgc_id}|{locus_tag} {product (optional)}

- genome_id  : from the 'genome_id' column of the BGC TSV
- bgc_id     : always built as "{genome_id}.{gbk filename without .gbk}",
               e.g. genome_id=GCF_963555905.1 and gbk_path ending in
               ".../NZ_CAUVXK010000305.1.region001.gbk" gives
               bgc_id = "GCF_963555905.1.NZ_CAUVXK010000305.1.region001"
               (this matches AntiSMASH's one-gbk-per-region convention;
               NOTE: the TSV's own 'bgc_id' column is intentionally
               ignored here, since in practice it's just a global row
               counter, not a meaningful region identifier)
- locus_tag  : from the CDS feature's /locus_tag qualifier

This combined FASTA is the input for 10_08_subset_bgc_fasta.py.
"""

import os
import argparse
import pandas as pd
from Bio import SeqIO

BGC_TSV = "/data/kilian/stockholm_internship/paper_run/bigscape_summary/all_bgcs_mapped.tsv"
OUT_FASTA = "all_bgc_proteins.faa"


def main():
    parser = argparse.ArgumentParser(description="Extract all BGC protein sequences into one FASTA file.")
    parser.add_argument("--bgc-tsv", default=BGC_TSV)
    parser.add_argument("--out", default=OUT_FASTA)
    args = parser.parse_args()

    if not os.path.exists(args.bgc_tsv):
        print(f"❌ Error: BGC TSV not found at {args.bgc_tsv}")
        return

    print(f"Loading {args.bgc_tsv}...")
    bgc_df = pd.read_csv(args.bgc_tsv, sep="\t")
    print(f"  -> Columns available: {list(bgc_df.columns)}")

    written = 0
    missing_translation = 0
    seen = set()  # avoid duplicate (genome_id, bgc_id, locus_tag) entries

    with open(args.out, "w") as out_fh:
        for _, row in bgc_df.iterrows():
            gbk_path = row["gbk_path"]
            genome_id = str(row["genome_id"]).strip()

            if not os.path.exists(gbk_path):
                continue

            gbk_stem = os.path.basename(gbk_path)
            if gbk_stem.lower().endswith(".gbk"):
                gbk_stem = gbk_stem[:-4]
            bgc_id = f"{genome_id}.{gbk_stem}"

            try:
                records = list(SeqIO.parse(gbk_path, "genbank"))
            except Exception as e:
                print(f"⚠️  Could not parse {gbk_path}: {e}")
                continue

            for record in records:
                for feat in record.features:
                    if feat.type != "CDS" or "locus_tag" not in feat.qualifiers:
                        continue

                    locus_tag = feat.qualifiers["locus_tag"][0]
                    key = (genome_id, bgc_id, locus_tag)
                    if key in seen:
                        continue
                    seen.add(key)

                    translation = feat.qualifiers.get("translation", [None])[0]
                    if not translation:
                        missing_translation += 1
                        continue

                    product = feat.qualifiers.get("product", [""])[0]
                    header = f"{genome_id}|{bgc_id}|{locus_tag}"
                    if product:
                        header += f" {product}"

                    out_fh.write(f">{header}\n")
                    # wrap at 70 chars, standard FASTA convention
                    for i in range(0, len(translation), 70):
                        out_fh.write(translation[i:i + 70] + "\n")
                    written += 1

    print(f"\n✅ Wrote {written:,} protein sequences to {args.out}")
    if missing_translation:
        print(f"⚠️  Skipped {missing_translation:,} CDS features with no /translation qualifier.")


if __name__ == "__main__":
    main()
