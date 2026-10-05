#!/bin/bash
#SBATCH --job-name=bakta_frankia
#SBATCH --output=logs/bakta_%A_%a.out
#SBATCH --error=logs/bakta_%A_%a.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --partition=medium
#SBATCH --array=1-1

source $(conda info --base)/etc/profile.d/conda.sh
conda activate bakta_env

# UPDATED PATHS TO MATCH YOUR CURRENT WORKSPACE
INPUT_LIST="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/frankia_cas2.txt"
OUT_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/frankia_genomes"
DB_PATH="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/bakta_db/db"

mkdir -p "$OUT_DIR" logs

FASTA=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$INPUT_LIST")
NAME=$(basename "$FASTA" .fna)

echo "[$(date)] Starting $NAME"
echo "Input: $FASTA"

# Skip if already done
if [[ -f "$OUT_DIR/$NAME/$NAME.faa" ]]; then
    echo "[$(date)] Skipping $NAME (already completed)"
    exit 0
fi

bakta \
    --db "$DB_PATH" \
    --output "$OUT_DIR/$NAME" \
    --prefix "$NAME" \
    --genus bacteria \
    --keep-contig-headers \
    --threads $SLURM_CPUS_PER_TASK \
    --force \
    "$FASTA"

echo "[$(date)] Finished $NAME"
echo "Proteins: $(grep -c '>' "$OUT_DIR/$NAME/$NAME.faa" 2>/dev/null || echo 'FAA missing!')"
