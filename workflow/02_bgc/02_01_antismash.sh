#!/bin/bash
#SBATCH --job-name=antismash
#SBATCH --output=logs/antismash_%A_%a.out
#SBATCH --error=logs/antismash_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --partition=scc-cpu
#SBATCH --array=1-1

set -euo pipefail
mkdir -p logs

SCRIPT_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/frankia_genomes"
BASE_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/database/frankia_faas"
OUT_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/antismash_result_paper"

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${SCRIPT_DIR}/run_list_filtered.txt)
BASENAME=$(echo "$LINE" | cut -d',' -f1)
STRATEGY=$(echo "$LINE" | cut -d',' -f2)
EXT=$(echo "$LINE" | cut -d',' -f3 | tr -d '\r')

GENOME_NAME=$(basename "$BASENAME")
GENOME_OUT="${OUT_DIR}/${GENOME_NAME}"

echo "Task $SLURM_ARRAY_TASK_ID: Processing $GENOME_NAME"

source ~/miniconda3/etc/profile.d/conda.sh
conda activate antismash_env

echo "Copying antiSMASH database to local storage..."
LOCAL_DB="/local/jobs/${USER}_${SLURM_JOB_ID}/antismash_db"
mkdir -p "$LOCAL_DB"
time cp -r "${HOME}/antismash_db" "$LOCAL_DB/"
trap "rm -rf $LOCAL_DB" EXIT
echo "Database copied to: $LOCAL_DB/antismash_db"

DB_PATH="$LOCAL_DB/antismash_db"
COMMON_ARGS="--taxon bacteria --cb-general --cb-knownclusters --databases ${DB_PATH} --output-dir $GENOME_OUT --cpus 4"

if [ "$STRATEGY" == "FNA_GFF" ]; then
    CMD="antismash $COMMON_ARGS --genefinding-gff3 ${BASE_DIR}/${BASENAME}.gff3 ${BASE_DIR}/${BASENAME}.${EXT}"
elif [ "$STRATEGY" == "GBK" ]; then
    CMD="antismash $COMMON_ARGS ${BASE_DIR}/${BASENAME}.${EXT}"
elif [ "$STRATEGY" == "FASTA_ONLY" ]; then
    CMD="antismash $COMMON_ARGS --genefinding-tool prodigal ${BASE_DIR}/${BASENAME}.${EXT}"
else
    echo "ERROR: Unknown strategy '$STRATEGY'"
    exit 1
fi

echo "Running: $CMD"
$CMD
echo "Task $SLURM_ARRAY_TASK_ID completed successfully"
