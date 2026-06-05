#!/bin/bash

# Set paths
RAW_BASE_PATH="/home/stuint/M.C.L_A_26/EMK"
OUTPUT_PATH="/home/stuint/VEPRIS_EMK"
ADAPTERS_PATH="/mnt/nas1/GraduatedStudentsData/LEEZY/Trimmomatic-0.39/adapters"
TRIMMO="java -jar /mnt/nas1/GraduatedStudentsData/LEEZY/Trimmomatic-0.39/trimmomatic-0.39.jar"

# Create output directory
mkdir -p $OUTPUT_PATH

# Set adapter file for paired-end
ADAPTER_FILE="${ADAPTERS_PATH}/TruSeq2-PE.fa"

# Process each EMK folder
for FOLDER in ${RAW_BASE_PATH}/EMK_*/; do
  # Check if it's a directory
  [ -d "$FOLDER" ] || continue
  
  # Get folder name (e.g., EMK_023)
  FOLDER_NAME=$(basename "$FOLDER")
  
  # Define R1 and R2 files (matching the pattern inside folder)
  R1="${FOLDER}${FOLDER_NAME}_1.fq.gz"
  R2="${FOLDER}${FOLDER_NAME}_2.fq.gz"
  
  # Check if both files exist
  if [ ! -f "$R1" ]; then
    echo "WARNING: $R1 not found - skipping $FOLDER_NAME"
    continue
  fi
  
  if [ ! -f "$R2" ]; then
    echo "WARNING: $R2 not found - skipping $FOLDER_NAME"
    continue
  fi
  
  # Define output files
  OUTPUT_R1="${OUTPUT_PATH}/${FOLDER_NAME}_trimmed_R1.fq.gz"
  OUTPUT_R2="${OUTPUT_PATH}/${FOLDER_NAME}_trimmed_R2.fq.gz"
  UNPAIRED_R1="${OUTPUT_PATH}/${FOLDER_NAME}_unpaired_R1.fq.gz"
  UNPAIRED_R2="${OUTPUT_PATH}/${FOLDER_NAME}_unpaired_R2.fq.gz"
  
  echo "========================================"
  echo "Processing: $FOLDER_NAME"
  echo "  R1: $(basename $R1)"
  echo "  R2: $(basename $R2)"
  echo "========================================"
  
  # Run Trimmomatic for paired-end data
  $TRIMMO PE -phred33 \
    $R1 $R2 \
    $OUTPUT_R1 $UNPAIRED_R1 \
    $OUTPUT_R2 $UNPAIRED_R2 \
    ILLUMINACLIP:$ADAPTER_FILE:2:30:10 \
    SLIDINGWINDOW:4:20 \
    MINLEN:36
  
  # Check if successful
  if [ $? -eq 0 ]; then
    echo "✓ Success: $FOLDER_NAME"
  else
    echo "✗ Failed: $FOLDER_NAME"
  fi
  echo ""
done

echo "ALL TRIMMING COMPLETE!"
