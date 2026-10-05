#!/bin/bash
#SBATCH --job-name=tgt_extract
#SBATCH --array=1-49
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --partition=medium
#SBATCH --output=logs/tgt_extract_%A_%a.out
#SBATCH --error=logs/tgt_extract_%A_%a.err

source ~/miniconda3/etc/profile.d/conda.sh
conda activate antismash_env

BASE_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part"
RESULTS_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/results/paper_run"
GENOME_LIST="$BASE_DIR/second_run.txt"

GENOME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$GENOME_LIST")
echo "[$SLURM_ARRAY_TASK_ID] Extracting Families for: $GENOME"

GENOME_DIR="$BASE_DIR/species_trees/$GENOME"
DB_FILE="$GENOME_DIR/universe.dmnd"
UNIVERSE_FAA="$GENOME_DIR/universe.faa"

# FIXED: Points to 'split_blast' (not split_blast_v2)
QUERY_FAA="$RESULTS_DIR/split_blast/$GENOME/hgt_proteins.faa"
OUT_DIR="$BASE_DIR/cleaned_hgt_data/$GENOME/Targeted_Gene_Families"
mkdir -p "$OUT_DIR"

export TMPDIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/tmp_extract_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TMPDIR/out_fa"
trap "rm -rf $TMPDIR" EXIT

echo "--- 1. Running DIAMOND (300 hits, Sensitive) ---"
diamond blastp \
    -d "$DB_FILE" \
    -q "$QUERY_FAA" \
    -o "$TMPDIR/hits.tsv" \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle \
    --max-target-seqs 300 \
    --evalue 1e-5 \
    --sensitive \
    --threads "${SLURM_CPUS_PER_TASK}" --quiet

echo "--- 2. Robust Extraction ---"
python3 - <<EOF
import os, sys, re
from Bio import SeqIO

def get_variants(sid):
    sid = sid.strip()
    v = {sid, re.split(r'\||__', sid)[-1], sid.split()[0]}
    for x in list(v):
        if '|' not in x and '__' not in x and '.' in x:
            v.add(x.rsplit('.', 1)[0])
    return v

family_map = {}
family_hits = {} 
required_variants = set()

with open("$TMPDIR/hits.tsv") as f:
    for line in f:
        line_strip = line.strip()
        if not line_strip:
            continue
        cols = line_strip.split('\t')
        q_id = cols[0]
        s_id = cols[1]
        
        # Extracts locus tag handling both | and __
        q_locus = re.split(r'\||__', q_id)[-1]

        if q_locus not in family_map:
            family_map[q_locus] = set()
            family_hits[q_locus] = []
        family_map[q_locus].add(s_id)
        family_map[q_locus].add(q_id)
        family_hits[q_locus].append(line_strip)

        required_variants.update(get_variants(s_id))
        required_variants.update(get_variants(q_id))

if not family_map:
    sys.exit(0)

seq_store = {}
for rec in SeqIO.parse("$UNIVERSE_FAA", "fasta"):
    vars_ = get_variants(rec.id)
    if vars_ & required_variants:
        for v in vars_:
            if v not in seq_store:
                seq_store[v] = rec

for q_locus, subjects in family_map.items():
    extracted = {}
    for s_id in subjects:
        for v in get_variants(s_id):
            if v in seq_store:
                extracted[id(seq_store[v])] = seq_store[v]
                break

    out_path = os.path.join("$TMPDIR/out_fa", f"{q_locus}.fa")
    with open(out_path, 'w') as f_out:
        SeqIO.write(list(extracted.values()), f_out, "fasta")

    tsv_path = os.path.join("$TMPDIR/out_fa", f"{q_locus}_blast.tsv")
    with open(tsv_path, 'w') as f_out:
        f_out.write("\n".join(family_hits[q_locus]) + "\n")

    print(f"  -> {q_locus}.fa: {len(extracted)} seqs, {len(family_hits[q_locus])} blast hits")
EOF

# Copy all generated outputs to final folder
if [ -n "$(ls -A "$TMPDIR/out_fa" 2>/dev/null)" ]; then
    cp "$TMPDIR"/out_fa/* "$OUT_DIR/"
fi

# Copy master BLAST hits
cp "$TMPDIR/hits.tsv" "$GENOME_DIR/blast_results.tsv"

echo "✅ Finished $GENOME"
