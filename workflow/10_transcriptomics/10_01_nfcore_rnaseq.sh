#!/bin/bash
# ==============================================================================
# submit_rnaseq_inefficax.sh
# Runs nf-core/rnaseq solely for GCF_000166135.1 (Pseudofrankia inefficax)
# ==============================================================================
set -euo pipefail

# Conda activation
if [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]; then
    source "$HOME/miniconda3/etc/profile.d/conda.sh"
elif [ -f "$HOME/miniforge3/etc/profile.d/conda.sh" ]; then
    source "$HOME/miniforge3/etc/profile.d/conda.sh"
fi
conda activate nextflow_env
export NXF_SYNTAX_PARSER=v1

# --- PATHS CONFIGURATION ---
BASE_DIR="/data/kilian/stockholm_internship/paper_run/rna_quantification"
BAKTA_DIR="/data/kilian/stockholm_internship/paper_run/database/bakta_output"
SHEETS_DIR="${BASE_DIR}/samplesheets"
RESULTS_DIR="${BASE_DIR}/results"
LOG_DIR="${BASE_DIR}/logs_rnaseq"

export NXF_SINGULARITY_CACHEDIR="/data/kilian/nextflow_cache/singularity"
export NXF_TEMP="/data/kilian/nextflow_cache/tmp"

mkdir -p "${RESULTS_DIR}" "${LOG_DIR}" "${NXF_SINGULARITY_CACHEDIR}" "${NXF_TEMP}"

# --- CONCURRENCY CONFIG ---
N_PARALLEL_RUNS=3       # 3 concurrent pipelines (one for each condition/bioproject)
MAX_CPUS_PER_RUN=16     # Cores per pipeline
MAX_MEMORY_PER_RUN="32.GB"

echo "=========================================================================="
echo "Running RNA-seq quantification solely for GCF_000166135.1"
echo "Available cores: $(nproc) | Concurrent runs: ${N_PARALLEL_RUNS}"
echo "=========================================================================="

# ------------------------------------------------------------------------------
# Jobs for GCF_000166135.1 only
# ------------------------------------------------------------------------------
JOB_LIST="${LOG_DIR}/rnaseq_inefficax_jobs.txt"
cat << 'EOF' > "${JOB_LIST}"
PRJNA738535_GCF_000166135.1|samplesheet_PRJNA738535_GCF_000166135.1.csv|GCF_000166135.1
PRJNA736046_GCF_000166135.1|samplesheet_PRJNA736046_GCF_000166135.1.csv|GCF_000166135.1
PRJNA271168_inefficax_GCF_000166135.1|samplesheet_PRJNA271168_inefficax_GCF_000166135.1.csv|GCF_000166135.1
EOF

process_one_pipeline() {
    local JOB_LINE="$1"
    [ -z "$JOB_LINE" ] && return 0

    local RUN_NAME=$(echo "$JOB_LINE" | cut -d'|' -f1)
    local SHEET_FILE=$(echo "$JOB_LINE" | cut -d'|' -f2)
    local GENOME=$(echo "$JOB_LINE" | cut -d'|' -f3)

    local SAMPLESHEET="${SHEETS_DIR}/${SHEET_FILE}"
    local FASTA="${BAKTA_DIR}/${GENOME}/${GENOME}.fna"
    local GFF="/data/kilian/stockholm_internship/paper_run/database/bakta_output_gff_fixed/${GENOME}.gff"
    local OUTDIR="${RESULTS_DIR}/${RUN_NAME}"
    local LOG_FILE="${LOG_DIR}/${RUN_NAME}.log"
    local RUN_DIR="${BASE_DIR}/nf_launch/${RUN_NAME}"

    mkdir -p "${RUN_DIR}"

    echo "🚀 [Starting] ${RUN_NAME} -> Logging to ${LOG_FILE}"

    {
        echo "================================================="
        echo "$(date) | Starting Pipeline: ${RUN_NAME}"
        echo "Samplesheet : ${SAMPLESHEET}"
        echo "Genome FASTA: ${FASTA}"
        echo "Genome GFF  : ${GFF}"
        echo "Outdir      : ${OUTDIR}"
        echo "================================================="

        if [ ! -f "${SAMPLESHEET}" ]; then
            echo "❌ ERROR: Samplesheet ${SAMPLESHEET} does not exist. Aborting."
            exit 1
        fi

        if [ ! -f "${FASTA}" ] || [ ! -f "${GFF}" ]; then
            echo "❌ ERROR: Reference genome files for ${GENOME} not found. Aborting."
            exit 1
        fi

        cd "${RUN_DIR}"

        nextflow run nf-core/rnaseq \
            -r 3.14.0 \
            -profile singularity \
            --input "${SAMPLESHEET}" \
            --fasta "${FASTA}" \
            --gtf "/data/kilian/stockholm_internship/paper_run/database/bakta_output_gff_fixed/GCF_000166135.1.complete.gtf" \
            --aligner star_salmon \
            --min_trimmed_reads 0 \
	    --skip_biotype_qc \
            --skip_stringtie \
            --skip_dupradar \
            --max_cpus "${MAX_CPUS_PER_RUN}" \
            --max_memory "${MAX_MEMORY_PER_RUN}" \
            --outdir "${OUTDIR}" 

        echo "================================================="
        echo "$(date) | ✅ SUCCESS: Finished ${RUN_NAME}"
        echo "================================================="

    } > "${LOG_FILE}" 2>&1

    echo "✅ [Finished] ${RUN_NAME}"
}

export -f process_one_pipeline
export BASE_DIR BAKTA_DIR SHEETS_DIR RESULTS_DIR LOG_DIR MAX_CPUS_PER_RUN MAX_MEMORY_PER_RUN

if command -v parallel &> /dev/null; then
    parallel --jobs "${N_PARALLEL_RUNS}" --joblog "${LOG_DIR}/parallel_inefficax_joblog.txt" \
        process_one_pipeline :::: "${JOB_LIST}"
else
    cat "${JOB_LIST}" | xargs -n 1 -P "${N_PARALLEL_RUNS}" bash -c 'process_one_pipeline "$0"'
fi

echo ""
echo "🎉 All pipelines for GCF_000166135.1 finished successfully!"
