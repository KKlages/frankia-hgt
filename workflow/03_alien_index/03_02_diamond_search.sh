#!/bin/bash
#SBATCH --job-name=diamond_combined
#SBATCH --output=logs/diamond_combined_%j.out
#SBATCH --error=logs/diamond_combined_%j.err
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=34:00:00
#SBATCH --partition=medium

set -euo pipefail

source ~/miniconda3/etc/profile.d/conda.sh
conda activate antismash_env

WS="/mnt/ceph-ssd/workspaces/ws/scc_ubmg_devries/u17306-diamond_nr_db"
DB="$WS/nr_frankia_tax.dmnd"
QUERY="/mnt/ceph-ssd/workspaces/ws/scc_ubmg_devries/u17306-diamond_nr_db/frankia_vs_combined_v2.tsv"
OUTPUT_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/results/combined_hgt"

mkdir -p "$OUTPUT_DIR" logs

echo "$(date) | Starting combined BLAST..."

diamond blastp \
    --db     "$DB"    \
    --query  "$QUERY" \
    --out    "$OUTPUT_DIR/frankia_vs_combined.tsv" \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen \
        qstart qend sstart send evalue bitscore \
        staxids sscinames sskingdoms stitle \
    --evalue 1e-5 \
    --max-target-seqs 300 \
    --no-self-hits \
    --sensitive \
    --threads "${SLURM_CPUS_PER_TASK}" 

echo "$(date) | Finished!"
