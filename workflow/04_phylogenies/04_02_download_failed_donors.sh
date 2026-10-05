#!/bin/bash
# download_failed_fna.sh

BASE_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part"
FAILED_LOG="$BASE_DIR/donor_genomes/failed_downloads.txt"
FNA_OUT_DIR="$BASE_DIR/missing_genomes"
FAA_OUT_DIR="$BASE_DIR/donor_genomes"
STILL_FAILED="$FNA_OUT_DIR/still_failed.txt"

MAX_RETRIES=2
mkdir -p "$FNA_OUT_DIR" "$FAA_OUT_DIR"
> "$STILL_FAILED"

TOTAL=$(wc -l < "$FAILED_LOG")
COUNT=1

download_faa() {
    local ACC=$1
    local LABEL=$2
    for ATTEMPT in $(seq 1 $MAX_RETRIES); do
        datasets download genome accession "$ACC" --include protein --filename "${FNA_OUT_DIR}/tmp_${ACC}.zip" > /dev/null 2>&1
        if [ -f "${FNA_OUT_DIR}/tmp_${ACC}.zip" ]; then
            unzip -q "${FNA_OUT_DIR}/tmp_${ACC}.zip" -d "${FNA_OUT_DIR}/temp_$ACC"
            FAA_PATH=$(find "${FNA_OUT_DIR}/temp_$ACC" -name "protein.faa" | head -1)
            rm "${FNA_OUT_DIR}/tmp_${ACC}.zip"
            if [ -n "$FAA_PATH" ] && [ -s "$FAA_PATH" ]; then
                mv "$FAA_PATH" "${FAA_OUT_DIR}/${LABEL}.faa"
                rm -rf "${FNA_OUT_DIR}/temp_$ACC"
                return 0
            fi
            rm -rf "${FNA_OUT_DIR}/temp_$ACC"
        fi
        sleep 1
    done
    return 1
}

download_fna() {
    local ACC=$1
    local LABEL=$2
    for ATTEMPT in $(seq 1 $MAX_RETRIES); do
        datasets download genome accession "$ACC" --include genome --filename "${FNA_OUT_DIR}/tmp_${ACC}.zip" > /dev/null 2>&1
        if [ -f "${FNA_OUT_DIR}/tmp_${ACC}.zip" ]; then
            unzip -q "${FNA_OUT_DIR}/tmp_${ACC}.zip" -d "${FNA_OUT_DIR}/temp_$ACC"
            FNA_PATH=$(find "${FNA_OUT_DIR}/temp_$ACC" -name "*.fna" | head -1)
            rm "${FNA_OUT_DIR}/tmp_${ACC}.zip"
            if [ -n "$FNA_PATH" ] && [ -s "$FNA_PATH" ]; then
                mv "$FNA_PATH" "${FNA_OUT_DIR}/${LABEL}.fna"
                rm -rf "${FNA_OUT_DIR}/temp_$ACC"
                return 0
            fi
            rm -rf "${FNA_OUT_DIR}/temp_$ACC"
        fi
        sleep 1
    done
    return 1
}

for ACC in $(cat "$FAILED_LOG"); do
    echo "[$COUNT/$TOTAL] Processing $ACC..."

    if [ -s "${FAA_OUT_DIR}/${ACC}.faa" ]; then
        echo "  ✅ FAA already exists, skipping."
        ((COUNT++))
        continue
    fi
    if [ -s "${FNA_OUT_DIR}/${ACC}.fna" ]; then
        echo "  ✅ FNA already exists, skipping."
        ((COUNT++))
        continue
    fi

    # Determine original and swapped prefixes
    if [[ "$ACC" == GCF_* ]]; then
        ORIG_ACC="$ACC"
        SWAP_ACC="GCA_${ACC#GCF_}"
    else
        ORIG_ACC="$ACC"
        SWAP_ACC="GCF_${ACC#GCA_}"
    fi

    # 1. Try FAA with Original Prefix
    if download_faa "$ORIG_ACC" "$ACC"; then
        echo "  ✅ FAA: ${ORIG_ACC}"
        ((COUNT++))
        continue
    fi
    # 2. Try FAA with Swapped Prefix
    if download_faa "$SWAP_ACC" "$ACC"; then
        echo "  ✅ FAA: ${SWAP_ACC}"
        ((COUNT++))
        continue
    fi
    # 3. Try FNA with Original Prefix
    if download_fna "$ORIG_ACC" "$ACC"; then
        echo "  ✅ FNA: ${ORIG_ACC} (needs bakta)"
        ((COUNT++))
        continue
    fi
    # 4. Try FNA with Swapped Prefix
    if download_fna "$SWAP_ACC" "$ACC"; then
        echo "  ✅ FNA: ${SWAP_ACC} (needs bakta)"
        ((COUNT++))
        continue
    fi

    echo "  ❌ All strategies failed for $ACC"
    echo "$ACC" >> "$STILL_FAILED"
    ((COUNT++))
done

echo "=================================================="
RESOLVED=$((TOTAL - $(wc -l < "$STILL_FAILED")))
echo "Resolved:      $RESOLVED / $TOTAL"
echo "Still failed:  $(wc -l < "$STILL_FAILED")"
echo "=================================================="

NEEDS_BAKTA=$(ls "$FNA_OUT_DIR"/*.fna 2>/dev/null | wc -l || echo "0")
echo "FNAs needing bakta: $NEEDS_BAKTA"
