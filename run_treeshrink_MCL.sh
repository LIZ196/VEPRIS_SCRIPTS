#!/bin/bash

# Directories for your MCL analysis
TREE_DIR="/home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs/GENE_TREES_ROOTED/UNROOTED_TREES"
ALIGN_DIR="/home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs/MAFFT_ALIGNMENT"
OUTPUT_DIR="/home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs/GENE_TREES_ROOTED/SHRINK_GENES"

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Create a log file
LOG_FILE="$OUTPUT_DIR/treeshrink_processing_log.txt"
echo "TreeShrink batch processing started at $(date)" > "$LOG_FILE"
echo "==============================================" >> "$LOG_FILE"

# Count total files - looking for *.unrooted.tre files
total=$(ls "$TREE_DIR"/*.unrooted.tre 2>/dev/null | wc -l)
processed=0
failed=0
not_found=0

echo "Found $total gene trees to process..."
echo "Found $total gene trees to process..." >> "$LOG_FILE"

# Process each tree
for tree in "$TREE_DIR"/*.unrooted.tre; do
    if [ -f "$tree" ]; then
        # Extract the numeric ID from the tree filename
        # e.g., "4527.final.unrooted.tre" -> "4527"
        tree_basename=$(basename "$tree" .unrooted.tre)
        gene_id=$(echo "$tree_basename" | cut -d'.' -f1)
        
        # Construct alignment filename: aligned_{gene_id}.FNA
        alignment="$ALIGN_DIR/aligned_${gene_id}.FNA"
        
        echo "Processing gene ID $gene_id (from $tree_basename) ($((processed+failed+not_found+1))/$total)..." | tee -a "$LOG_FILE"
        
        if [ -f "$alignment" ]; then
            echo "  Using alignment: $(basename "$alignment")" | tee -a "$LOG_FILE"
            
            # Create a temporary directory for this run
            temp_dir=$(mktemp -d -p /tmp treeshrink_XXXXXX)
            
            # Run TreeShrink
            run_treeshrink.py -t "$tree" -a "$alignment" -o "$temp_dir" -q 0.05
            
            # Check if TreeShrink ran successfully
            if [ $? -eq 0 ]; then
                # Rename and move all output files to the main output directory
                for file in "$temp_dir"/output*; do
                    if [ -f "$file" ]; then
                        filename=$(basename "$file")
                        # Extract the part after "output"
                        suffix=${filename#output}
                        # Create new filename with original tree basename (includes .final)
                        newname="${tree_basename}${suffix}"
                        cp "$file" "$OUTPUT_DIR/$newname"
                        echo "  Created: $newname" | tee -a "$LOG_FILE"
                    fi
                done
                ((processed++))
                echo "$(date): SUCCESS - $tree_basename processed" >> "$LOG_FILE"
            else
                echo "  ERROR: TreeShrink failed for $tree_basename" | tee -a "$LOG_FILE"
                ((failed++))
                echo "$(date): ERROR - TreeShrink failed for $tree_basename" >> "$LOG_FILE"
            fi
            
            # Clean up temporary directory
            rm -rf "$temp_dir"
        else
            echo "  WARNING: Alignment file for $gene_id not found!" | tee -a "$LOG_FILE"
            echo "  Looked for: $alignment" | tee -a "$LOG_FILE"
            ((not_found++))
            echo "$(date): WARNING - Alignment file for $gene_id not found" >> "$LOG_FILE"
        fi
    fi
done

# Summary
echo "==============================================" | tee -a "$LOG_FILE"
echo "Processing complete!" | tee -a "$LOG_FILE"
echo "Successfully processed: $processed genes" | tee -a "$LOG_FILE"
echo "Failed: $failed genes" | tee -a "$LOG_FILE"
echo "Alignments not found: $not_found genes" | tee -a "$LOG_FILE"
echo "Total output files in $OUTPUT_DIR:" | tee -a "$LOG_FILE"
ls -1 "$OUTPUT_DIR"/* 2>/dev/null | wc -l | tee -a "$LOG_FILE"

echo "$(date): Processing complete. Success: $processed, Failed: $failed, Missing alignments: $not_found" >> "$LOG_FILE"
