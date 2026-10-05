#!/bin/bash
#SBATCH --job-name=build_nr_frankia_db
#SBATCH --output=logs/build_nr_frankia_db_%j.out
#SBATCH --error=logs/build_nr_frankia_db_%j.err
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --partition=medium

set -euo pipefail

source ~/miniconda3/etc/profile.d/conda.sh
conda activate antismash_env

WS="/mnt/ceph-ssd/workspaces/ws/scc_ubmg_devries/u17306-diamond_nr_db"
NR_FAA="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/databases/nr_hgt/nr.faa"
FRANKIA_FAA="$WS/all_frankia_proteins_v2.faa"   # already renamed with strain headers
COMBINED="$WS/combined_nr_frankia.faa"
TAXONMAP="$WS/merged_taxonmap.tsv.gz"         # already built, contains Frankia entries
DB_OUT="$WS/nr_frankia_tax.dmnd"

echo "$(date) | Merging FASTAs..."
cat "$FRANKIA_FAA" "$NR_FAA" > "$COMBINED"

echo "$(date) | Protein counts:"
grep -c ">" "$FRANKIA_FAA" || true
grep -c ">" "$NR_FAA"      || true
grep -c ">" "$COMBINED"    || true

echo "$(date) | Building DIAMOND database..."
diamond makedb \
    --in        "$COMBINED"   \
    --db        "$DB_OUT"     \
    --taxonmap  "$TAXONMAP"   \
    --taxonnodes "$WS/nodes.dmp" \
    --taxonnames "$WS/names.dmp" \
    --threads   "${SLURM_CPUS_PER_TASK}"

echo "$(date) | Done! DB written to $DB_OUT"
