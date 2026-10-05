#!/bin/bash
#SBATCH --job-name=gtotree_hgt
#SBATCH --array=1-38
#SBATCH --output=logs/gtotree_%A_%a.out
#SBATCH --error=logs/gtotree_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --partition=medium

source ~/miniconda3/etc/profile.d/conda.sh
conda activate gtotree_env

mkdir -p logs

GENOME_LIST="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/complete_genomes.txt"
SPECIES_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/species_trees"

GENOME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$GENOME_LIST")
echo "[$SLURM_ARRAY_TASK_ID] Target Genome: $GENOME"
echo "Node: $(hostname), Date: $(date)"

GENOME_DIR="$SPECIES_DIR/$GENOME"

# --- SANITY CHECKS ---
if [ ! -d "$GENOME_DIR" ]; then
    echo "ERROR: Directory $GENOME_DIR does not exist — run prep_species_trees.py first"
    exit 1
fi

cd "$GENOME_DIR" || exit 1

if [ ! -f "fasta_files.txt" ]; then
    echo "ERROR: fasta_files.txt not found in $GENOME_DIR"
    exit 1
fi

# Strip hidden Windows line endings that silently break file paths
sed -i 's/\r//g' fasta_files.txt

echo "Input files:  $(wc -l < fasta_files.txt)"

# --- TMPDIR ON HIGH-CAPACITY CEPH STORAGE ---
export TMPDIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part/tmp_gtotree_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TMPDIR"
trap "rm -rf $TMPDIR" EXIT
echo "TMPDIR: $TMPDIR"

# --- CLEAN OLD OUTPUT ---
if [ -d "gtotree_out" ]; then
    echo "Removing old gtotree_out..."
    rm -rf "gtotree_out"
fi

# --- START GTOTREE ---
echo "--- Starting GToTree ---"

GToTree \
    -A "fasta_files.txt" \
    -H Bacteria \
    -j "${SLURM_CPUS_PER_TASK}" \
    -o "gtotree_out" \
    -F \
    -B

echo "[$SLURM_ARRAY_TASK_ID] Finished on $(date)"
