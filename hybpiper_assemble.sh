#!/bin/bash

# =====================================================
# HybPiper Batch Assembly Script (8 CPUs)
# =====================================================

set -euo pipefail

THREADS=8

# PATHS
TRIMMED_DIR="/home/stuint/M.C.L_A_26/EMK/TRIMMED_READS"
TARGET="/mnt/nas1/GraduatedStudentsData/LEEZYFIVE/ALL_MYWKS/TARGET_REFERENCE/mega353.fasta"
OUTDIR="/home/stuint/M.C.L_A_26/EMK/HYBPIPER_OUTPUT"

mkdir -p "$OUTDIR"

echo "====================================================="
echo " HybPiper assembly started"
echo " CPUs: $THREADS"
echo " Target: $TARGET"
echo " Output: $OUTDIR"
echo "====================================================="

# ==============================
# SAFE CONDA ACTIVATION
# ==============================
source /home/stuint/miniconda3/etc/profile.d/conda.sh
conda activate hybpiper_clean

# ==============================
# LOOP OVER SAMPLES
# ==============================
for R1_FILE in "$TRIMMED_DIR"/*_trimmed_R1.fq.gz; do

    [[ -f "$R1_FILE" ]] || continue

    SAMPLE=$(basename "$R1_FILE" | sed 's/_trimmed_R1.fq.gz//')
    R2_FILE="$TRIMMED_DIR/${SAMPLE}_trimmed_R2.fq.gz"

    if [[ ! -f "$R2_FILE" ]]; then
        echo "WARNING: Missing R2 for $SAMPLE — skipping"
        continue
    fi

    SAMPLE_OUT="$OUTDIR/$SAMPLE"
    mkdir -p "$SAMPLE_OUT"

    echo "---------------------------------------------------"
    echo "Processing: $SAMPLE"

    # skip if already done
    if [[ -f "$SAMPLE_OUT/${SAMPLE}.genes_with_seqs.txt" ]]; then
        echo "✔ Already done — skipping $SAMPLE"
        continue
    fi

    echo "▶ Running HybPiper..."

    cd "$SAMPLE_OUT"

    hybpiper assemble \
        --reads "$TRIMMED_DIR" \
        --targetfile "$TARGET" \
        --prefix "$SAMPLE" \
        --hybpiper_output "$SAMPLE_OUT" \
        --cpu "$THREADS" \
        --force_overwrite \
        > "${SAMPLE}.log" 2>&1

    echo "✔ Finished $SAMPLE"

done

echo "====================================================="
echo " ALL SAMPLES COMPLETED"
echo "====================================================="