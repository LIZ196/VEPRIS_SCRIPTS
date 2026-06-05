#!/bin/bash
# Purpose: Filter trimmed genes based on taxon completeness and recovery per locus
# Run from: /home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs

INPUT_DIR="/home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs/FILTERED_GENES"
OUTPUT_DIR="/home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs/FINAL_FILTERED_GENES"
LOG_DIR="$OUTPUT_DIR/logs"
REPORT_DIR="$OUTPUT_DIR/reports"

# FILTERING PARAMETERS
GAP_THRESHOLD=0.9        # Remove columns with >90% gaps
MIN_SEQ_LENGTH=20        # Keep sequences with at least 20 bp of data
MIN_ALIGN_LENGTH=30      # Keep alignments with at least 30 bp
MAX_GAP_PROPORTION=0.8   # Remove sequences that are >80% gaps
MIN_TAXON_COVERAGE=0.5   # Keep genes present in >50% of taxa

mkdir -p "$OUTPUT_DIR"
mkdir -p "$LOG_DIR"
mkdir -p "$REPORT_DIR"

echo "=========================================="
echo "TAXON COMPLETENESS FILTERING"
echo "Input:  $INPUT_DIR"
echo "Output: $OUTPUT_DIR"
echo "=========================================="
echo "Parameters:"
echo "  Gap threshold: -gt $GAP_THRESHOLD"
echo "  Min sequence length: $MIN_SEQ_LENGTH bp"
echo "  Min alignment length: $MIN_ALIGN_LENGTH bp"
echo "  Max gap proportion: $MAX_GAP_PROPORTION"
echo "  Min taxon coverage: $MIN_TAXON_COVERAGE"
echo "=========================================="
echo

# Count input files
cd "$INPUT_DIR" || exit 1

# Check for filtered_*.FNA files (output from previous filtering step)
total_files=$(ls filtered_*.FNA 2>/dev/null | wc -l)
if [ $total_files -eq 0 ]; then
    echo "ERROR: No filtered_*.FNA files found in $INPUT_DIR"
    echo "Looking for alternative patterns..."
    
    # Try alternative naming patterns
    total_files=$(ls *.FNA 2>/dev/null | wc -l)
    if [ $total_files -gt 0 ]; then
        echo "Found $total_files .FNA files (will process all)"
        # Create symlinks with consistent naming
        for file in *.FNA; do
            if [[ ! "$file" =~ ^filtered_ ]]; then
                ln -sf "$file" "filtered_$file"
            fi
        done
        total_files=$(ls filtered_*.FNA 2>/dev/null | wc -l)
    else
        exit 1
    fi
fi

echo "Found $total_files gene files to process"
echo

echo "STEP 1: Running trimAl gap filtering..."
echo "----------------------------------------"

count=0
trim_success=0
trim_failed=0

for alignment in filtered_*.FNA; do
    # Extract gene name (remove 'filtered_' prefix and '.FNA' suffix)
    gene_name=$(basename "$alignment" .FNA | sed 's/filtered_//')
    count=$((count + 1))
    
    echo -n "[$count/$total_files] $gene_name: trimAl... "
    
    # Run trimAl with gap threshold
    trimal -in "$alignment" \
           -out "$OUTPUT_DIR/${gene_name}.trimmed.fasta" \
           -gt $GAP_THRESHOLD \
           -keepheader \
           > "$LOG_DIR/trimal_${gene_name}.log" 2>&1
    
    if [ $? -eq 0 ] && [ -s "$OUTPUT_DIR/${gene_name}.trimmed.fasta" ]; then
        echo "✓"
        trim_success=$((trim_success + 1))
    else
        echo "✗"
        trim_failed=$((trim_failed + 1))
    fi
done

echo
echo "trimAl complete: $trim_success successful, $trim_failed failed"
echo ""

echo "STEP 2: Getting all unique taxa..."
echo "----------------------------------"

> "$REPORT_DIR/all_taxa.txt"
for file in $OUTPUT_DIR/*.trimmed.fasta; do
    if [ -f "$file" ]; then
        grep "^>" "$file" | sed 's/>//' | awk '{print $1}' >> "$REPORT_DIR/all_taxa_temp.txt"
    fi
done

if [ -f "$REPORT_DIR/all_taxa_temp.txt" ]; then
    sort -u "$REPORT_DIR/all_taxa_temp.txt" > "$REPORT_DIR/all_taxa.txt"
    total_taxa=$(wc -l < "$REPORT_DIR/all_taxa.txt")
    rm -f "$REPORT_DIR/all_taxa_temp.txt"
else
    echo "WARNING: No taxa found in any alignment!"
    total_taxa=0
fi

echo "Total unique taxa: $total_taxa"
if [ $total_taxa -gt 0 ]; then
    min_taxa_required=$(echo "$total_taxa * $MIN_TAXON_COVERAGE" | bc | awk '{printf("%d\n", $1)}')
else
    min_taxa_required=0
fi
echo "Minimum taxa required per gene: $min_taxa_required"
echo ""

echo "STEP 3: Filtering sequences and checking taxon coverage..."
echo "----------------------------------------------------------"

total_genes_kept=0
total_seqs_removed=0
kept_list=()
declare -A gene_taxon_count
declare -A gene_seq_count
declare -A gene_length

for file in $OUTPUT_DIR/*.trimmed.fasta; do
    if [ -f "$file" ]; then
        gene_name=$(basename "$file" .trimmed.fasta)
        echo -n "Processing $gene_name... "
        
        tmp_file="$OUTPUT_DIR/${gene_name}.tmp"
        > "$tmp_file"
        
        current_seq=""
        current_header=""
        kept_count=0
        removed_count=0
        taxon_present=()
        
        while IFS= read -r line; do
            line=$(echo "$line" | tr -d '\r' | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')
            
            if [ -z "$line" ]; then
                continue
            fi
            
            if [[ $line == ">"* ]]; then
                if [ -n "$current_header" ] && [ -n "$current_seq" ]; then
                    clean_seq=$(echo "$current_seq" | sed 's/-//g')
                    clean_len=${#clean_seq}
                    total_len=${#current_seq}
                    gap_count=$(echo "$current_seq" | grep -o "-" | wc -l)
                    
                    if [ $total_len -gt 0 ]; then
                        gap_prop=$(echo "scale=2; $gap_count / $total_len" | bc 2>/dev/null || echo "1")
                    else
                        gap_prop=1
                    fi
                    
                    taxon_name=$(echo "$current_header" | sed 's/>//' | awk '{print $1}')
                    
                    if [ $clean_len -ge $MIN_SEQ_LENGTH ] && [ $(echo "$gap_prop < $MAX_GAP_PROPORTION" | bc 2>/dev/null || echo "0") -eq 1 ]; then
                        echo "$current_header" >> "$tmp_file"
                        echo "$current_seq" >> "$tmp_file"
                        kept_count=$((kept_count + 1))
                        taxon_present+=("$taxon_name")
                    else
                        removed_count=$((removed_count + 1))
                    fi
                fi
                current_header="$line"
                current_seq=""
            else
                current_seq="${current_seq}$(echo "$line" | sed 's/[[:space:]]//g')"
            fi
        done < "$file"
        
        # Handle last sequence
        if [ -n "$current_header" ] && [ -n "$current_seq" ]; then
            clean_seq=$(echo "$current_seq" | sed 's/-//g')
            clean_len=${#clean_seq}
            total_len=${#current_seq}
            gap_count=$(echo "$current_seq" | grep -o "-" | wc -l)
            
            if [ $total_len -gt 0 ]; then
                gap_prop=$(echo "scale=2; $gap_count / $total_len" | bc 2>/dev/null || echo "1")
            else
                gap_prop=1
            fi
            
            taxon_name=$(echo "$current_header" | sed 's/>//' | awk '{print $1}')
            
            if [ $clean_len -ge $MIN_SEQ_LENGTH ] && [ $(echo "$gap_prop < $MAX_GAP_PROPORTION" | bc 2>/dev/null || echo "0") -eq 1 ]; then
                echo "$current_header" >> "$tmp_file"
                echo "$current_seq" >> "$tmp_file"
                kept_count=$((kept_count + 1))
                taxon_present+=("$taxon_name")
            else
                removed_count=$((removed_count + 1))
            fi
        fi
        
        total_seqs_removed=$((total_seqs_removed + removed_count))
        unique_taxa=$(printf "%s\n" "${taxon_present[@]}" | sort -u | wc -l)
        gene_taxon_count["$gene_name"]=$unique_taxa
        gene_seq_count["$gene_name"]=$kept_count
        
        if [ $kept_count -gt 0 ] && [ $unique_taxa -ge $min_taxa_required ]; then
            first_seq=$(grep -v "^>" "$tmp_file" | head -1)
            align_len=${#first_seq}
            gene_length["$gene_name"]=$align_len
            
            if [ $align_len -ge $MIN_ALIGN_LENGTH ]; then
                mv "$tmp_file" "$OUTPUT_DIR/${gene_name}.final.fasta"
                total_genes_kept=$((total_genes_kept + 1))
                kept_list+=("$gene_name")
                echo "✓ kept $kept_count seqs ($unique_taxa taxa), length $align_len bp"
            else
                echo "✗ alignment too short ($align_len bp < $MIN_ALIGN_LENGTH)"
                rm -f "$tmp_file"
            fi
        else
            echo "✗ insufficient taxa ($unique_taxa/$min_taxa_required required) or no sequences"
            rm -f "$tmp_file"
        fi
        
        # Remove intermediate trimmed file to save space
        rm -f "$file"
    fi
done

echo ""
echo "=========================================="
echo "FILTERING SUMMARY"
echo "=========================================="
echo "Input genes:           $total_files"
echo "trimAl successful:      $trim_success"
echo "Genes kept:             $total_genes_kept"
echo "Genes filtered out:     $((total_files - total_genes_kept))"
echo "Short/poor sequences removed: $total_seqs_removed"
echo "Total taxa:             $total_taxa"
echo "Min taxa required:      $min_taxa_required"
echo "=========================================="

# Save detailed summary
{
    echo "=========================================="
    echo "TAXON COMPLETENESS FILTERING SUMMARY"
    echo "=========================================="
    echo "Date: $(date)"
    echo "Input directory: $INPUT_DIR"
    echo "Output directory: $OUTPUT_DIR"
    echo ""
    echo "FILTERING PARAMETERS:"
    echo "  trimAl gap threshold: -gt $GAP_THRESHOLD"
    echo "  Minimum sequence length: $MIN_SEQ_LENGTH bp"
    echo "  Minimum alignment length: $MIN_ALIGN_LENGTH bp"
    echo "  Maximum gap proportion per sequence: $MAX_GAP_PROPORTION"
    echo "  Minimum taxon coverage: ${MIN_TAXON_COVERAGE}%"
    echo ""
    echo "RESULTS:"
    echo "  Total input genes: $total_files"
    echo "  trimAl successful: $trim_success"
    echo "  Genes passing all filters: $total_genes_kept"
    echo "  Genes filtered out: $((total_files - total_genes_kept))"
    echo "  Sequences removed (short/gappy): $total_seqs_removed"
    echo "  Total unique taxa in dataset: $total_taxa"
    echo "  Minimum taxa required per gene: $min_taxa_required"
    echo ""
    echo "=========================================="
    echo "RETAINED GENES DETAILS"
    echo "=========================================="
    printf "%-15s %-12s %-12s %-10s\n" "Gene" "Sequences" "Taxa" "Length(bp)"
    echo "----------------------------------------"
    
    for gene in "${kept_list[@]}"; do
        printf "%-15s %-12s %-12s %-10s\n" "$gene" "${gene_seq_count[$gene]}" "${gene_taxon_count[$gene]}" "${gene_length[$gene]}"
    done
    
    echo ""
    echo "=========================================="
    echo "FILTERED OUT GENES (taxon coverage < $min_taxa_required)"
    echo "=========================================="
    
    # Report filtered out genes
    for gene in "${!gene_taxon_count[@]}"; do
        if [[ ! " ${kept_list[@]} " =~ " ${gene} " ]]; then
            if [ ${gene_taxon_count[$gene]} -gt 0 ]; then
                echo "  $gene (${gene_taxon_count[$gene]}/$total_taxa taxa)"
            fi
        fi
    done
    
    echo ""
    echo "=========================================="
    echo "RECOMMENDATIONS"
    echo "=========================================="
    echo "  Kept genes are ready for phylogenetic analysis"
    echo "  Consider running spruceup on concatenated matrix for final contamination check"
    echo "  Review individual genes in FINAL_FILTERED_GENES/ for manual inspection if needed"
    
} > "$OUTPUT_DIR/filtering_summary.txt"

echo ""
echo "Results saved to: $OUTPUT_DIR"
echo "Summary: $OUTPUT_DIR/filtering_summary.txt"
echo ""
echo "Final filtered files are named: *.final.fasta"
echo "=========================================="

# Create a quick concatenation script for the kept genes
cat > "$OUTPUT_DIR/concat_kept_genes.sh" << 'EOF'
#!/bin/bash
# Script to concatenate all kept genes for phylogenomic analysis
# Run from: FINAL_FILTERED_GENES directory

echo "Concatenating all kept genes..."
echo "Files to concatenate: $(ls *.final.fasta 2>/dev/null | wc -l) genes"

# Use AMAS for concatenation (recommended)
# amas.py concat -i *.final.fasta -f fasta -d dna -o concatenated.phy -t concatenated.partitions.txt

# Alternative using simple concatenation (requires sequences in same order)
# python3 ~/bin/concatenate_fasta.py *.final.fasta > all_genes_concat.fasta

echo "Use AMAS or a custom script for proper concatenation with partitions"
EOF

chmod +x "$OUTPUT_DIR/concat_kept_genes.sh"

echo "A helper script for concatenation has been created: $OUTPUT_DIR/concat_kept_genes.sh"
echo "=========================================="
