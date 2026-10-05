#!/bin/bash
# ==============================================================================
# BGC Control BLAST Pipeline -- no SLURM version (tmux + GNU parallel)
#
# Per-genome equivalent of 13_01_bgc_control_extract.sh, converted from a
# SLURM array job to a GNU-parallel worker pool, following the same pattern
# as run_gene_trees_parallel.sh.
#
# Query : bgc_control/GENOME/GENOME_control_proteins.faa
#         (built by 13_00_build_bgc_control_fastas.py)
# DB    : species_trees/GENOME/universe.dmnd  (FIXED location, not rebuilt here)
# Output: cleaned_bgc_control_data/GENOME/Targeted_Gene_Families/*.fa
#         species_trees/GENOME/bgc_control_blast_results.tsv
#
# Run inside a tmux session so it survives disconnects:
#   tmux new -s bgc_control_blast
#   bash run_bgc_control_blast_parallel.sh
#   (detach with Ctrl+b then d; reattach later with: tmux attach -t bgc_control_blast)
# ==============================================================================
set -euo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate antismash_env   # needs diamond + biopython

# ------------------------------------------------------------------------------
# CONFIG
# ------------------------------------------------------------------------------
BASE_DIR="/data/kilian/stockholm_internship/paper_run/phylogeny_part"
GENOME_LIST="$BASE_DIR/bgc_control/bgc_control_genomes.txt"   # from 13_00_build_bgc_control_fastas.py
LOG_DIR="$BASE_DIR/bgc_control/logs"

THREADS_PER_JOB=8        # matches the original --cpus-per-task=8
MEM_PER_JOB="16G"        # matches the original --mem=16G
N_PARALLEL_JOBS=28       # adjust to your actual `nproc`; 28 x 8 = 224 cores, headroom left over

mkdir -p "$LOG_DIR"

if [ ! -f "$GENOME_LIST" ]; then
    echo "❌ Genome list not found at $GENOME_LIST -- run 13_00_build_bgc_control_fastas.py first."
    exit 1
fi

# ------------------------------------------------------------------------------
# Per-genome worker function (equivalent of the SLURM array task body)
# ------------------------------------------------------------------------------
process_one() {
    GENOME="$1"

    LOG_FILE="$LOG_DIR/${GENOME}.log"
    {
        echo "================================================="
        echo "Processing: $GENOME"
        echo "================================================="

        GENOME_DIR="$BASE_DIR/species_trees/$GENOME"
        DB_FILE="$GENOME_DIR/universe.dmnd"
        UNIVERSE_FAA="$GENOME_DIR/universe.faa"
        QUERY_FAA="$BASE_DIR/bgc_control/$GENOME/${GENOME}_control_proteins.faa"
        OUT_DIR="$BASE_DIR/cleaned_bgc_control_data/$GENOME/Targeted_Gene_Families"
        mkdir -p "$OUT_DIR"

        if [ ! -f "$DB_FILE" ]; then
            echo "SKIP: DB_FILE not found at $DB_FILE"
            return 0
        fi
        if [ ! -f "$UNIVERSE_FAA" ]; then
            echo "SKIP: UNIVERSE_FAA not found at $UNIVERSE_FAA"
            return 0
        fi
        if [ ! -f "$QUERY_FAA" ]; then
            echo "SKIP: QUERY_FAA not found at $QUERY_FAA"
            return 0
        fi

        TMPDIR=$(mktemp -d "$BASE_DIR/bgc_control/tmp_${GENOME}_XXXXXX")
        mkdir -p "$TMPDIR/out_fa"
        trap "rm -rf $TMPDIR" EXIT

        RUN="systemd-run --user --scope --quiet -p MemoryMax=${MEM_PER_JOB} -p MemorySwapMax=0 -p CPUQuota=$((THREADS_PER_JOB * 100))% --"

        echo "$(date) | Running DIAMOND (300 hits, Sensitive)..."
        $RUN diamond blastp \
            -d "$DB_FILE" \
            -q "$QUERY_FAA" \
            -o "$TMPDIR/hits.tsv" \
            --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle \
            --max-target-seqs 300 \
            --evalue 1e-5 \
            --sensitive \
            --threads "$THREADS_PER_JOB" --quiet

        echo "$(date) | Robust extraction..."
        python3 - "$TMPDIR/hits.tsv" "$UNIVERSE_FAA" "$TMPDIR/out_fa" <<'PYEOF'
import os, sys, re
from Bio import SeqIO

hits_tsv, universe_faa, out_fa_dir = sys.argv[1], sys.argv[2], sys.argv[3]

def get_variants(sid):
    sid = sid.strip()
    v = {sid, re.split(r'\||__', sid)[-1], sid.split()[0]}
    for x in list(v):
        if '|' not in x and '__' not in x and '.' in x:
            v.add(x.rsplit('.', 1)[0])
    return v

family_map = {}
family_hits = {}
required_variants = set()

with open(hits_tsv) as f:
    for line in f:
        line_strip = line.strip()
        if not line_strip:
            continue
        cols = line_strip.split('\t')
        q_id = cols[0]
        s_id = cols[1]
        q_locus = re.split(r'\||__', q_id)[-1]
        if q_locus not in family_map:
            family_map[q_locus] = set()
            family_hits[q_locus] = []
        family_map[q_locus].add(s_id)
        family_map[q_locus].add(q_id)
        family_hits[q_locus].append(line_strip)
        required_variants.update(get_variants(s_id))
        required_variants.update(get_variants(q_id))

if not family_map:
    sys.exit(0)

seq_store = {}
for rec in SeqIO.parse(universe_faa, "fasta"):
    vars_ = get_variants(rec.id)
    if vars_ & required_variants:
        for v in vars_:
            if v not in seq_store:
                seq_store[v] = rec

for q_locus, subjects in family_map.items():
    extracted = {}
    for s_id in subjects:
        for v in get_variants(s_id):
            if v in seq_store:
                extracted[id(seq_store[v])] = seq_store[v]
                break
    out_path = os.path.join(out_fa_dir, f"{q_locus}.fa")
    with open(out_path, 'w') as f_out:
        SeqIO.write(list(extracted.values()), f_out, "fasta")
    tsv_path = os.path.join(out_fa_dir, f"{q_locus}_blast.tsv")
    with open(tsv_path, 'w') as f_out:
        f_out.write("\n".join(family_hits[q_locus]) + "\n")
    print(f"  -> {q_locus}.fa: {len(extracted)} seqs, {len(family_hits[q_locus])} blast hits")
PYEOF

        if [ -n "$(ls -A "$TMPDIR/out_fa" 2>/dev/null)" ]; then
            cp "$TMPDIR"/out_fa/* "$OUT_DIR/"
        fi
        cp "$TMPDIR/hits.tsv" "$GENOME_DIR/bgc_control_blast_results.tsv"

        echo "SUCCESS: Finished $GENOME on $(date)"
    } &> "$LOG_FILE"
}
export -f process_one
export BASE_DIR LOG_DIR THREADS_PER_JOB MEM_PER_JOB

# ------------------------------------------------------------------------------
# Run all genomes in parallel
# ------------------------------------------------------------------------------
N_GENOMES=$(wc -l < "$GENOME_LIST")
echo "Found $N_GENOMES genomes in $GENOME_LIST"
echo "Running $N_PARALLEL_JOBS concurrent jobs x $THREADS_PER_JOB threads each"
echo "(= $((N_PARALLEL_JOBS * THREADS_PER_JOB)) cores used at once)"

if command -v parallel &> /dev/null; then
    parallel --jobs "$N_PARALLEL_JOBS" --joblog "$LOG_DIR/parallel_joblog.txt" \
        process_one :::: "$GENOME_LIST"
else
    echo "GNU parallel not found -- falling back to xargs -P"
    cat "$GENOME_LIST" | \
        xargs -P "$N_PARALLEL_JOBS" -I {} bash -c 'process_one "$@"' _ {}
fi

echo "All jobs submitted. Check $LOG_DIR/parallel_joblog.txt for a summary,"
echo "and $LOG_DIR/<GENOME>.log for per-genome logs."
