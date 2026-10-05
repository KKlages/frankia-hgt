#!/bin/bash
#SBATCH --job-name=bakta_frankia
#SBATCH --output=logs/bakta_%A_%a.out
#SBATCH --error=logs/bakta_%A_%a.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --partition=medium

source $(conda info --base)/etc/profile.d/conda.sh
conda activate bakta_env

INPUT_LIST="genome_JB3.txt"
OUT_DIR="/user/kilian.klages/u17306/stockholm_internship/HGTphyloDetect_analysis/bakta_output"
DB_PATH="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/bakta_db/db"

mkdir -p $OUT_DIR logs

FASTA=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $INPUT_LIST)
NAME=$(basename "$FASTA" .fna)

echo "[$(date)] Starting $NAME"
echo "Input: $FASTA"

# Skip if already done
if [[ -f "$OUT_DIR/$NAME/$NAME.faa" ]]; then
    echo "[$(date)] Skipping $NAME (already completed)"
    exit 0
fi

bakta \
    --db $DB_PATH \
    --output $OUT_DIR/$NAME \
    --prefix $NAME \
    --genus Frankia \
    --keep-contig-headers \
    --threads $SLURM_CPUS_PER_TASK \
    --force \
    "$FASTA"

echo "[$(date)] Finished $NAME"
echo "Proteins: $(grep -c '>' $OUT_DIR/$NAME/$NAME.faa 2>/dev/null || echo 'FAA missing!')"
