#!/bin/bash
# ==============================================================================
# submit_alerax_parallel.sh (Non-Slurm version for Gandalf / tmux)
# Automatically scales MPI tasks down if there are fewer families than cores.
# ==============================================================================
set -euo pipefail

source ~/miniconda3/etc/profile.d/conda.sh
conda activate antismash_env

BASE_DIR="/data/kilian/stockholm_internship/paper_run/phylogeny_part"
GENOME_LIST="$BASE_DIR/last.txt"
LOG_DIR="$BASE_DIR/logs"

N_PARALLEL_GENOMES=1   # Run 10 genomes concurrently
MPI_TASKS=16            # MAXIMUM 16 MPI tasks per genome

mkdir -p "$LOG_DIR"

ALERAX_BIN="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/software/AleRax/build/bin/alerax"
if [ ! -f "$ALERAX_BIN" ]; then
    ALERAX_BIN="$(which alerax)"
fi

process_one_genome() {
    GENOME="$1"
    GENOME=$(echo "$GENOME" | tr -d '\r' | xargs)
    [ -z "$GENOME" ] && return 0

    FAMILIES="$BASE_DIR/cleaned_hgt_data/$GENOME/alerax_families.txt"
    SPECIES_TREE="$BASE_DIR/species_trees/$GENOME/ML_Species_Tree_Fast/${GENOME}_species_tree.rooted.treefile"
    OUT_DIR="$BASE_DIR/cleaned_hgt_data/$GENOME/AleRax_Output"
    COMPLETION_MARKER="$OUT_DIR/reconciliations/totalTransfers.txt"
    LOG_FILE="$LOG_DIR/alerax_${GENOME}.log"

    if [ ! -f "$FAMILIES" ]; then
        echo "⚠️  Skipping $GENOME: no alerax_families.txt"
        return 0
    fi

    if [ ! -f "$SPECIES_TREE" ]; then
        echo "⚠️  Skipping $GENOME: no rooted species tree"
        return 0
    fi

    if [ -f "$COMPLETION_MARKER" ] && [ -s "$COMPLETION_MARKER" ]; then
        echo "✅ Skipping $GENOME: Already completed."
        return 0
    fi

    # --- NEW: COUNT FAMILIES & ADJUST MPI CORES DYNAMICALLY ---
    # Count how many lines start with "- " in families.txt
    NUM_FAMILIES=$(grep -c "^-" "$FAMILIES" || echo "0")
    
    if [ "$NUM_FAMILIES" -eq 0 ]; then
        echo "⚠️  Skipping $GENOME: 0 families found in $FAMILIES"
        return 0
    fi

    # Use the minimum of MPI_TASKS (16) and NUM_FAMILIES
    if [ "$NUM_FAMILIES" -lt "$MPI_TASKS" ]; then
        CURRENT_MPI_TASKS="$NUM_FAMILIES"
    else
        CURRENT_MPI_TASKS="$MPI_TASKS"
    fi

    {
        echo "================================================="
        echo "$(date) | Starting AleRax for $GENOME"
        echo "  Families:     $NUM_FAMILIES"
        echo "  Species tree: $SPECIES_TREE"
        echo "  Output:       $OUT_DIR"
        echo "  MPI Ranks:    $CURRENT_MPI_TASKS"
        echo "================================================="

        mpiexec -np "$CURRENT_MPI_TASKS" "$ALERAX_BIN" \
            -f "$FAMILIES" \
            -s "$SPECIES_TREE" \
            -p "$OUT_DIR" \
            -r UndatedDTL \
            --species-tree-search SKIP \
            --gene-tree-rooting UNIFORM \
            --gene-tree-samples 100 \
            --seed 123

        if [ -f "$COMPLETION_MARKER" ]; then
            echo "✅ Finished AleRax for $GENOME on $(date)"
        else
            echo "❌ ERROR: AleRax failed or incomplete for $GENOME"
        fi
    } > "$LOG_FILE" 2>&1
}

export -f process_one_genome
export BASE_DIR LOG_DIR MPI_TASKS ALERAX_BIN

echo "Starting AleRax execution ($N_PARALLEL_GENOMES concurrent genomes)..."

cat "$GENOME_LIST" | xargs -n 1 -P "$N_PARALLEL_GENOMES" bash -c 'process_one_genome "$0"'

echo "🎉 All AleRax runs completed!"
