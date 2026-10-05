#!/usr/bin/env python3
import os
import argparse
import pandas as pd
from pathlib import Path

# --- CONFIGURATION ---
BASE_DIR = Path("/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/final_analysis/combined_hgt")
HGT_CANDIDATES_CSV = BASE_DIR / "hgt_candidates.csv"
MAPPING_CSV = Path("/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/results/combined_hgt/protein_to_exact_assembly_mapping.csv")

def verify_genome_families(genome_name):
    print(f"\n======================================================================")
    print(f"VERIFICATION REPORT FOR GENOME: {genome_name}")
    print(f"======================================================================")

    # Paths for this specific genome
    genome_species_dir = BASE_DIR / "species_trees" / genome_name
    fasta_files_path = genome_species_dir / "fasta_files.txt"
    families_dir = BASE_DIR / "cleaned_hgt_data" / genome_name / "Targeted_Gene_Families"

    if not fasta_files_path.exists():
        print(f"❌ Error: Could not find fasta_files.txt at: {fasta_files_path}")
        return
    if not families_dir.exists():
        print(f"❌ Error: Could not find Targeted_Gene_Families folder at: {families_dir}")
        return

    # 1. Load genomes actually present in fasta_files.txt
    allowed_genomes = set()
    with open(fasta_files_path) as f:
        for line in f:
            line_clean = line.strip()
            if line_clean:
                file_name = os.path.basename(line_clean)
                accession = os.path.splitext(file_name)[0]
                allowed_genomes.add(accession)

    # 2. Load the master mapping file
    if not MAPPING_CSV.exists():
        print(f"❌ Error: Master mapping file not found at: {MAPPING_CSV}")
        return
    
    mapping_df = pd.read_csv(MAPPING_CSV)
    
    # Pre-parse mappings for fast O(1) dictionary lookups
    assembly_lookup = {}
    for _, row in mapping_df.iterrows():
        prot = str(row['Protein_Accession']).strip()
        assemblies = set()
        if pd.notna(row['Best_Assembly']):
            assemblies.add(str(row['Best_Assembly']).strip())
        if pd.notna(row['All_Assemblies']):
            parts = str(row['All_Assemblies']).replace('"', '').replace("'", '').split(',')
            for p in parts:
                p_clean = p.strip()
                if p_clean:
                    assemblies.add(p_clean)
        assembly_lookup[prot] = assemblies

    # 3. Load HGT candidates
    if not HGT_CANDIDATES_CSV.exists():
        print(f"❌ Error: HGT candidates file not found at: {HGT_CANDIDATES_CSV}")
        return
        
    candidates_df = pd.read_csv(HGT_CANDIDATES_CSV)
    
    # Filter candidates belonging to this specific host genome
    # qseqid starts with "genome_name|"
    g_candidates = candidates_df[candidates_df['qseqid'].str.startswith(f"{genome_name}|")].copy()
    
    if g_candidates.empty:
        print(f"⚠️ No HGT candidates found in the global list for {genome_name}.")
        return

    # 4. Perform the checks
    total_candidates = len(g_candidates)
    dropped_count = 0
    checked_count = 0
    found_count = 0
    missing_count = 0
    
    records = []

    for _, row in g_candidates.iterrows():
        qseqid = row['qseqid']
        locus_tag = qseqid.split('|')[-1]
        protein_acc = row['top_out_sseqid']
        expected_donor = row['exact_donor']

        # Get assemblies that contain this protein
        protein_assemblies = assembly_lookup.get(protein_acc, set())
        
        # Check if at least one of these assemblies is allowed (is inside fasta_files.txt)
        is_allowed = any(acc in allowed_genomes for acc in protein_assemblies)

        if not is_allowed:
            dropped_count += 1
            continue

        checked_count += 1
        fa_file = families_dir / f"{locus_tag}.fa"
        
        status = "MISSING"
        if fa_file.exists():
            # Search the fasta headers for the protein accession
            with open(fa_file) as f_in:
                for line in f_in:
                    if line.startswith(">") and protein_acc in line:
                        status = "FOUND"
                        break
        else:
            status = "MISSING (FA file absent)"

        if status == "FOUND":
            found_count += 1
        else:
            missing_count += 1

        records.append({
            'Locus_Tag': locus_tag,
            'Expected_Protein': protein_acc,
            'Assemblies_Present': ", ".join(list(protein_assemblies & allowed_genomes)),
            'Expected_Donor': expected_donor,
            'Status': status
        })

    # 5. Output Results
    df_results = pd.DataFrame(records)
    if not df_results.empty:
        print(df_results.to_string(index=False))

    print("\n----------------------------------------------------------------------")
    print("SUMMARY")
    print("----------------------------------------------------------------------")
    print(f"  Total Candidates in Global List : {total_candidates}")
    print(f"  Filtered Out (Not in fasta_files): {dropped_count}")
    print(f"  Checked (Should be present)      : {checked_count}")
    print(f"    -> Successfully FOUND          : {found_count}")
    print(f"    -> MISSING from FA files       : {missing_count}")
    print("----------------------------------------------------------------------")

def main():
    parser = argparse.ArgumentParser(description="Check if expected outgroup proteins exist in extracted gene FASTA files.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--genome', help="Run verification for a single genome directory (e.g. Cppng1_Ct_nod)")
    group.add_argument('--all', action='store_true', help="Run verification across all folders in species_trees/")
    args = parser.parse_args()

    if args.all:
        species_dirs = sorted([d for d in os.listdir(BASE_DIR / "species_trees") if os.path.isdir(BASE_DIR / "species_trees" / d)])
        for g in species_dirs:
            verify_genome_families(g)
    else:
        verify_genome_families(args.genome)

if __name__ == "__main__":
    main()
