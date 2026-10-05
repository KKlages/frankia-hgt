#!/bin/bash

# UPDATED: Pointing to your current paper_run workspace
BASE_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part"
SPECIES_DIR="$BASE_DIR/species_trees"
LOG_DIR="$BASE_DIR/logs"

mkdir -p "$LOG_DIR"

echo "Scanning $SPECIES_DIR for genomes..."

# Loop over every folder in the species_trees directory
for GENOME_PATH in "$SPECIES_DIR"/*; do
    # Ensure it's a directory
    [ -d "$GENOME_PATH" ] || continue

    GENOME=$(basename "$GENOME_PATH")
    GTOTREE_OUT="$GENOME_PATH/gtotree_out"
    OUT_DIR="$GENOME_PATH/ML_Species_Tree_Fast"

    ALIGNMENT="$GTOTREE_OUT/Aligned_SCGs.faa"
    TREEFILE="$OUT_DIR/${GENOME}_species_tree.treefile"
    CHECKPOINT="$OUT_DIR/${GENOME}_species_tree.ckp.gz"

    # 1. Check if tree already exists (Job fully completed)
    if [ -f "$TREEFILE" ]; then
        echo "✅ Skipping $GENOME: species_tree.treefile already exists."
        continue
    fi

    # 2. Check if alignment exists (prevent job from failing immediately)
    if [ ! -f "$ALIGNMENT" ]; then
        echo "⚠️  Skipping $GENOME: Missing alignment at $ALIGNMENT"
        continue
    fi
    
    # 3. Inform user if we are resuming a timed-out job
    if [ -f "$CHECKPOINT" ]; then
        echo "🔄 Resubmitting $GENOME (Will resume from existing checkpoint)..."
    else
        echo "🚀 Submitting new job for $GENOME..."
    fi

    # 4. Submit the job via heredoc
    sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=${GENOME}_species
#SBATCH --output=$LOG_DIR/${GENOME}_species_%j.out
#SBATCH --error=$LOG_DIR/${GENOME}_species_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --partition=scc-cpu

source ~/miniconda3/etc/profile.d/conda.sh
conda activate antismash_env

echo "================================================="
echo "Processing FAST ML Species Tree for $GENOME"
echo "================================================="

mkdir -p "$OUT_DIR"
cd "$OUT_DIR" || exit 1

# Run IQ-TREE 2 (Fast Mode)
# If a .ckp.gz file is present in this folder, IQ-TREE will automatically resume!
iqtree2 -s "$ALIGNMENT" \\
        -m LG+F+G4 \\
        -B 1000 \\
        -T Auto \\
        --threads-max "\${SLURM_CPUS_PER_TASK}" \\
        --prefix "${GENOME}_species_tree"

if [ -f "${GENOME}_species_tree.treefile" ]; then
    echo "✅ Finished FAST ML Species Tree for $GENOME!"
else
    echo "❌ ERROR: IQ-TREE failed to generate tree for $GENOME."
    exit 1
fi
EOF

    # Sleep briefly to avoid overloading the Slurm scheduler
    sleep 0.1

done

echo "🎉 All species tree jobs have been submitted!"
