import os
import sys
import pandas as pd
from Bio import SeqIO

# --- CONFIGURATION ---
ALERAX_CSV   = "alerax_donor_transfer_summary_fixed.csv"
FAA_DIR      = "/data/kilian/stockholm_internship/paper_run/database/frankia_faas"
PROB_CUTOFF  = 0.30
OUTPUT_FASTA = "total_transfer_above_0.3.faa"

def main():
    if not os.path.exists(ALERAX_CSV):
        print(f"❌ Error: {ALERAX_CSV} not found.")
        sys.exit(1)

    if not os.path.exists(FAA_DIR):
        print(f"❌ Error: '{FAA_DIR}' directory not found.")
        sys.exit(1)

    print(f"Loading HGT data from {ALERAX_CSV}...")
    df = pd.read_csv(ALERAX_CSV)

    # Filter: requiring Total_Transfer_Probability >= 0.30
    print(f"Filtering: requiring Total_Transfer_Probability >= {PROB_CUTOFF}...")
    df_filtered = df[df["Total_Transfer_Probability"] >= PROB_CUTOFF].copy()
    total_targets = len(df_filtered)
    print(f"  └─ Isolated {total_targets:,} proteins with supported transfer value.")

    # Create a mapping of Genome_ID -> set of Protein_IDs to extract
    extraction_map = {}
    for _, row in df_filtered.iterrows():
        genome = str(row["Genome"]).strip()
        protein = str(row["Protein"]).strip()
        extraction_map.setdefault(genome, set()).add(protein)

    print(f"Scanning .faa files in '{FAA_DIR}' across {len(extraction_map)} genomes...")
    extracted_records = []
    missing_proteins = []

    for genome_id, target_proteins in extraction_map.items():
        faa_file = os.path.join(FAA_DIR, f"{genome_id}.faa")

        if not os.path.exists(faa_file):
            print(f"  [WARNING] File not found: {faa_file}")
            missing_proteins.extend(list(target_proteins))
            continue

        try:
            # Parse the FASTA file
            for record in SeqIO.parse(faa_file, "fasta"):
                record_id_clean = record.id.split('|')[-1]

                # Robust matching logic
                matched_prot = None
                if record.id in target_proteins:
                    matched_prot = record.id
                elif record_id_clean in target_proteins:
                    matched_prot = record_id_clean
                else:
                    # Fallback: scan the entire FASTA header description for the locus tag
                    for p in target_proteins:
                        if p in record.description:
                            matched_prot = p
                            break

                if matched_prot:
                    extracted_records.append(record)
                    target_proteins.remove(matched_prot)

            # Any remaining in target_proteins were not found in this file
            if target_proteins:
                missing_proteins.extend(list(target_proteins))

        except Exception as e:
            print(f"  [ERROR] Failed to parse {faa_file}: {e}")
            missing_proteins.extend(list(target_proteins))

    # Save to output file
    if extracted_records:
        print(f"Writing {len(extracted_records):,} sequences to {OUTPUT_FASTA}...")
        SeqIO.write(extracted_records, OUTPUT_FASTA, "fasta")
        print(f"✅ Success! FASTA file saved to: {OUTPUT_FASTA}")
    else:
        print("❌ Error: No protein sequences were successfully extracted.")

    print(f"\n{'='*50}")
    print(f"  Extraction Summary:")
    print(f"  Total target proteins: {total_targets:,}")
    print(f"  Successfully extracted: {len(extracted_records):,}")
    print(f"  Missing or not found  : {len(missing_proteins):,}")
    print(f"{'='*50}\n")

if __name__ == "__main__":
    main()
