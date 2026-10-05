#!/bin/bash
#SBATCH --job-name=gene_trees
#SBATCH --output=logs/gene_tree_%A_%a.out
#SBATCH --error=logs/gene_tree_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --partition=medium

source ~/miniconda3/etc/profile.d/conda.sh
conda activate antismash_env

BASE_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part"
TASK_LIST="$BASE_DIR/step3_eligible_ge4.txt"

# Get the specific FASTA file for this array task
TARGET_FA=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$TASK_LIST")
BASE_NAME=$(basename "$TARGET_FA" .fa)

# Derive directories
FAM_DIR=$(dirname "$TARGET_FA")
GENOME_PATH=$(dirname "$FAM_DIR")
TREE_DIR="$GENOME_PATH/Targeted_Gene_Trees"

mkdir -p "$TREE_DIR"
cd "$TREE_DIR" || exit 1

ALN_FILE="${BASE_NAME}.aln"

echo "================================================="
echo "Processing: $BASE_NAME"
echo "================================================="

# --- 1. MAFFT ALIGNMENT ---
# Only run MAFFT if the alignment file doesn't exist yet (saves time on resumes)
if [ ! -s "$ALN_FILE" ]; then
    echo "$(date) | Aligning sequences..."
    mafft --auto --anysymbol --quiet "$TARGET_FA" > "$ALN_FILE"
else
    echo "$(date) | Alignment already exists, skipping MAFFT."
fi

# --- 2. IQ-TREE ---
# Notice: No --redo flag. If it finds a .ckp.gz file, it will resume automatically!
echo "$(date) | Building ML Tree..."
iqtree2 -s "$ALN_FILE" \
        -m LG+G4 \
        -B 1000 \
        --boot-trees \
        -T 4 \
        --threads-max "${SLURM_CPUS_PER_TASK}" \
        --quiet \
        --prefix "${BASE_NAME}"

# --- 3. VERIFICATION ---
if [ -f "${BASE_NAME}.treefile" ]; then
    echo "✅ Finished $BASE_NAME successfully on $(date)"
else
    echo "❌ ERROR: IQ-TREE failed to produce a treefile for $BASE_NAME."
    exit 1
fi
