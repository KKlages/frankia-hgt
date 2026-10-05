#!/bin/bash
#SBATCH --job-name=build_dbs
#SBATCH --array=1-49
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:10:00
#SBATCH --partition=medium
#SBATCH --output=logs/build_dbs_%A_%a.out
#SBATCH --error=logs/build_dbs_%A_%a.err

source ~/miniconda3/etc/profile.d/conda.sh
conda activate antismash_env

BASE_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part"
GENOME_LIST="$BASE_DIR/second_run.txt"

GENOME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$GENOME_LIST")
echo "[$SLURM_ARRAY_TASK_ID] Rebuilding Database for: $GENOME"

GENOME_DIR="$BASE_DIR/species_trees/$GENOME"
FASTA_LIST="$GENOME_DIR/fasta_files.txt"
DB_OUT="$GENOME_DIR/universe.dmnd"
FAA_OUT="$GENOME_DIR/universe.faa"

# --- Staging ---
export TMPDIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/tmp_makedb_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TMPDIR"
trap "rm -rf $TMPDIR" EXIT

UNIVERSE_FAA="$TMPDIR/universe.faa"
> "$UNIVERSE_FAA"

echo "--- 1. Concatenation with genome-prefixed headers ---"
count=0
while IFS= read -r line || [ -n "$line" ]; do
    faa_path=$(echo "$line" | tr -d '\r' | xargs)
    if [ ! -f "$faa_path" ]; then
        echo "⚠️  SKIP: File not found: '$faa_path'"
        continue
    fi

    genome_name=$(basename "$faa_path" .faa)
    first_header=$(grep -m1 "^>" "$faa_path" | sed 's/^>//')
    
    # FIXED: Check if header already starts with GenomeName| OR GenomeName__
    if echo "$first_header" | grep -E -q "^${genome_name}(\||__)"; then
        cat "$faa_path" >> "$UNIVERSE_FAA"
    else
        awk -v gname="$genome_name" '
            /^>/ { print ">" gname "|" substr($0, 2) }
            !/^>/ { print }
        ' "$faa_path" >> "$UNIVERSE_FAA"
    fi
    echo "" >> "$UNIVERSE_FAA"
    ((count++))
done < "$FASTA_LIST"

echo "Successfully pooled $count files into the universe."

echo "--- 2. Building Diamond Database ---"
diamond makedb --in "$UNIVERSE_FAA" -d "$TMPDIR/universe" --threads "${SLURM_CPUS_PER_TASK}" --quiet

# Save BOTH the .dmnd and the .faa for the extraction script!
cp "$TMPDIR/universe.dmnd" "$DB_OUT"
cp "$UNIVERSE_FAA" "$FAA_OUT"

echo "✅ Finished $GENOME"
