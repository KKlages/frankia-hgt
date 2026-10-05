import csv
import glob
import os
import re

FIXED_CSV      = "alerax_donor_transfer_summary_fixed.csv"
DONORS_FILE    = "donors_with_folder.txt"
FILTERED_GLOB  = "/data/kilian/stockholm_internship/paper_run/results/split_blast/*/filtered_hgt_candidates.csv"
BLAST_GLOB_DIR = "/data/kilian/stockholm_internship/paper_run/results/split_blast"
CLEANED_DIR    = "/data/kilian/stockholm_internship/paper_run/phylogeny_part/cleaned_hgt_data"
OUTPUT_CSV     = "alerax_donor_transfer_summary_annotated.csv"

# ---- 1. Load donors that have a folder (Frankia_Donor lookup) ----
with open(DONORS_FILE) as f:
    frankia_donors = set(line.strip() for line in f if line.strip())

# ---- 2. Load main table ----
with open(FIXED_CSV) as f:
    reader = csv.DictReader(f)
    rows = list(reader)

# figure out which (Genome, Protein) pairs we actually need
needed = set((r["Genome"].strip(), r["Protein"].strip()) for r in rows)
needed_genomes = set(g for g, p in needed)

# ---- 3. Build bs_ingroup / bs_outgroup lookup from filtered_hgt_candidates.csv ----
bs_lookup = {}  # (genome, protein) -> (bs_ingroup, bs_outgroup)
for fpath in glob.glob(FILTERED_GLOB):
    with open(fpath) as f:
        r = csv.DictReader(f)
        for row in r:
            qseqid = row.get("qseqid", "")
            if "|" not in qseqid:
                continue
            genome, protein = qseqid.split("|", 1)
            if (genome, protein) in needed:
                try:
                    bs_lookup[(genome, protein)] = (
                        float(row["bs_ingroup"]), float(row["bs_outgroup"])
                    )
                except (ValueError, KeyError):
                    pass

# ---- 4. Build bs_self lookup by scanning each genome's blast_complete.tsv ----
bs_self_lookup = {}  # (genome, protein) -> bitscore
for genome in needed_genomes:
    matches = glob.glob(os.path.join(BLAST_GLOB_DIR, "*", f"{genome}_blast_complete.tsv"))
    if not matches:
        continue
    target_proteins = set(p for g, p in needed if g == genome)
    with open(matches[0]) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 12:
                continue
            qseqid, sseqid = parts[0], parts[1]
            if "|" not in qseqid:
                continue
            q_genome, q_protein = qseqid.split("|", 1)
            if q_protein not in target_proteins:
                continue
            sseqid_norm = sseqid.replace("__", "|")
            if sseqid_norm == qseqid:  # self hit
                try:
                    bs_self_lookup[(q_genome, q_protein)] = float(parts[11])
                except ValueError:
                    pass

# ---- 5. Node_Transfer lookup: parse per-protein meanTransfers.txt ----
def get_node_transfer(genome, protein, donor, donor_prob):
    if not donor or donor == "NaN":
        return ""
    path = os.path.join(CLEANED_DIR, genome, "AleRax_Output", "reconciliations",
                         "summaries", f"{protein}_meanTransfers.txt")
    if not os.path.exists(path):
        return ""
    tokens = open(path).read().split()
    for i in range(0, len(tokens) - 2, 3):
        d, recipient, prob = tokens[i], tokens[i+1], tokens[i+2]
        try:
            prob_f = float(prob)
        except ValueError:
            continue
        if d == donor and abs(prob_f - donor_prob) < 0.005:
            return 1 if recipient.startswith("Node_") else 0
    return ""

# ---- 6. Assemble output ----
fieldnames = ["Genome", "Protein", "Total_Transfer_Probability", "Donor",
              "Donor_Transfer_Probability", "Norm_Alien_Index", "Frankia_Donor",
              "Node_Transfer", "BGC_Gene", "BGC_ID"]

with open(OUTPUT_CSV, "w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=fieldnames)
    writer.writeheader()
    for r in rows:
        genome = r["Genome"].strip()
        protein = r["Protein"].strip()
        donor = r["Donor"].strip()

        try:
            donor_prob = float(r["Donor_Transfer_Probability"])
        except ValueError:
            donor_prob = None

        bs_in_out = bs_lookup.get((genome, protein))
        bs_self = bs_self_lookup.get((genome, protein))
        if bs_in_out and bs_self:
            bs_in, bs_out = bs_in_out
            norm_ai = (bs_out - bs_in) / bs_self
        else:
            norm_ai = ""

        frankia_donor = 1 if donor in frankia_donors else 0
        node_transfer = get_node_transfer(genome, protein, donor, donor_prob) if donor_prob is not None else ""

        writer.writerow({
            "Genome": genome,
            "Protein": protein,
            "Total_Transfer_Probability": r["Total_Transfer_Probability"],
            "Donor": donor,
            "Donor_Transfer_Probability": r["Donor_Transfer_Probability"],
            "Norm_Alien_Index": norm_ai,
            "Frankia_Donor": frankia_donor,
            "Node_Transfer": node_transfer,
            "BGC_Gene": "",
            "BGC_ID": "",
        })

print(f"Wrote {len(rows)} rows to {OUTPUT_CSV}")
