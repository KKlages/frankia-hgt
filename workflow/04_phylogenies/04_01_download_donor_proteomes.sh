#!/bin/bash
BASE_DIR="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/stockholm_internship/paper_run/phylogeny_part"
OUT_DIR="$BASE_DIR/donor_genomes"
SUMMARY_FILE="/mnt/ceph-hdd/projects/scc_ubmg_devries/KKlages/results/paper_run/global_donor_species_summary_filtered.csv"
FAILED_LOG="$OUT_DIR/failed_downloads.txt"

mkdir -p "$OUT_DIR"
cd "$OUT_DIR" || exit

echo "Extracting unique GCF accessions..."
# This grep approach is safer than awk -F',' if species names contain commas
grep -o 'GC[FA]_[0-9.]*' "$SUMMARY_FILE" | sort -u > unique_gcfs.txt

TOTAL=$(wc -l < unique_gcfs.txt)
echo "Found $TOTAL unique NCBI genomes to download."

MAX_RETRIES=5
COUNT=1

for GCF in $(cat unique_gcfs.txt); do
    echo "[$COUNT/$TOTAL] Processing $GCF..."

    if [ -s "${GCF}.faa" ]; then
        echo "  Already exists, skipping."
        ((COUNT++))
        continue
    fi

    ATTEMPT=0
    SUCCESS=false
    while [ $ATTEMPT -lt $MAX_RETRIES ]; do
        # Use 'datasets' to download
        datasets download genome accession "$GCF" --include protein --filename "${GCF}.zip" > /dev/null 2>&1
        
        if [ -f "${GCF}.zip" ]; then
            SUCCESS=true
            break
        fi
        
        ((ATTEMPT++))
        echo "  Attempt $ATTEMPT failed. Retrying in 5s..."
        sleep 5
    done

    if [ "$SUCCESS" = true ]; then
        unzip -q "${GCF}.zip" -d "temp_$GCF"
        # Find the protein file (path can sometimes vary slightly inside the zip)
        PROTEIN_PATH=$(find "temp_$GCF" -name "protein.faa")
        
        if [ -n "$PROTEIN_PATH" ]; then
            mv "$PROTEIN_PATH" "./${GCF}.faa"
            echo "  Successfully downloaded ${GCF}.faa"
        else
            echo "  ❌ Protein file not found in zip for $GCF"
            echo "$GCF" >> "$FAILED_LOG"
        fi
        
        rm "${GCF}.zip"
        rm -rf "temp_$GCF"
    else
        echo "  ❌ Failed to download $GCF after $MAX_RETRIES attempts."
        echo "$GCF" >> "$FAILED_LOG"
    fi

    ((COUNT++))
done

rm unique_gcfs.txt
echo "✅ Done. Proteomes are in $OUT_DIR"
