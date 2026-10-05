#!/bin/bash
# ==============================================================================
# run_checkm2.sh
# Runs CheckM2 on the frankia_faas .faa files, directly (no SLURM).
# Run this ON GANDALF, inside a tmux session:
#   tmux new -s checkm2
#   bash run_checkm2.sh
#   (detach with Ctrl+b then d; reattach later with: tmux attach -t checkm2)
# ==============================================================================
set -euo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate checkm2

mkdir -p logs

# ------------------------------------------------------------------------------
# CONFIG
# ------------------------------------------------------------------------------
INPUT_DIR="/data/kilian/stockholm_internship/paper_run/database/frankia_faas"
OUTPUT_DIR="/data/kilian/stockholm_internship/paper_run/database/checkm2_out"
DB_PATH="/user/kilian.klages/databases/CheckM2_database/uniref100.KO.1.dmnd"
THREADS=8   # matches the old --cpus-per-task=8

if [ ! -d "$INPUT_DIR" ]; then
    echo "❌ Input directory not found: $INPUT_DIR"
    exit 1
fi
if [ ! -f "$DB_PATH" ]; then
    echo "❌ CheckM2 database not found: $DB_PATH"
    echo "   Run sync_checkm2_db.sh from NHR first."
    exit 1
fi

n_faa=$(find "$INPUT_DIR" -maxdepth 1 -name "*.faa" | wc -l)
echo "Found $n_faa .faa files in $INPUT_DIR"

checkm2 predict \
    --threads "$THREADS" \
    --input "$INPUT_DIR" \
    --extension faa \
    --genes \
    --database_path "$DB_PATH" \
    --output-directory "$OUTPUT_DIR" \
    --force \
    2>&1 | tee "logs/checkm2_frankia.log"

echo ""
echo "Done. Results in: $OUTPUT_DIR"
