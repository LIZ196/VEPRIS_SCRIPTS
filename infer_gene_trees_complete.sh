#!/bin/bash
# ==================================================
# INFER ML GENE TREES - FOR M.C.L_A_26 STUDY
# ==================================================
# Input: /home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs/FINAL_FILTERED_GENES/TRIMMED
# Output: /home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs/GENE_TREES_ROOTED

INPUT_DIR="/home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs/FINAL_FILTERED_GENES/TRIMMED"
OUTPUT_DIR="/home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs/GENE_TREES_ROOTED"

# Create subdirectories for different tree types
UNROOTED_DIR="$OUTPUT_DIR/UNROOTED_TREES"           # Trees without outgroup (raw IQ-TREE output)
ROOTED_DIR="$OUTPUT_DIR/ROOTED_TREES_EM42"         # Trees rooted with EM42
ALL_TREES_DIR="$OUTPUT_DIR/ALL_GENE_TREES"         # All trees combined (both unrooted and rooted)

# Create output directories
echo "Creating output directories..."
mkdir -p "$UNROOTED_DIR"
mkdir -p "$ROOTED_DIR"
mkdir -p "$ALL_TREES_DIR"

if [ -d "$UNROOTED_DIR" ] && [ -d "$ROOTED_DIR" ] && [ -d "$ALL_TREES_DIR" ]; then
    echo "✓ Output folders created successfully"
    echo "  - UNROOTED_TREES: Raw gene trees (no outgroup)"
    echo "  - ROOTED_TREES_EM42: Trees rooted with EM42"
    echo "  - ALL_GENE_TREES: Combined collections"
else
    echo "✗ Failed to create output folders"
    exit 1
fi

echo "=================================================="
echo "INFERRING ML GENE TREES WITH IQ-TREE"
echo "=================================================="
echo "Input:  $INPUT_DIR"
echo "Output: $OUTPUT_DIR"
echo "Date:   $(date)"
echo "=================================================="
echo ""

# Check if input directory exists
if [ ! -d "$INPUT_DIR" ]; then
    echo "ERROR: Input directory not found: $INPUT_DIR"
    exit 1
fi

# Count input files
total_genes=$(ls "$INPUT_DIR"/*_trimmed.fasta 2>/dev/null | wc -l)
if [ $total_genes -eq 0 ]; then
    echo "ERROR: No *_trimmed.fasta files found in $INPUT_DIR"
    exit 1
fi
echo "Found $total_genes genes to process"
echo ""

# Process each gene
count=0
success=0
failed=0
rooted_success=0

for gene_file in "$INPUT_DIR"/*_trimmed.fasta; do
    gene_name=$(basename "$gene_file" _trimmed.fasta)
    count=$((count + 1))
    
    echo -n "[$count/$total_genes] $gene_name... "
    
    # Run IQ-TREE - gene tree inference with specified parameters
    iqtree2 -s "$gene_file" \
            -m MFP \
            -B 1000 \
            -T AUTO \
            --prefix "$UNROOTED_DIR/$gene_name" \
            > "$UNROOTED_DIR/${gene_name}.log" 2>&1
    
    # Check if tree was created successfully
    if [ -f "$UNROOTED_DIR/$gene_name.treefile" ]; then
        # Rename tree file for clarity (keep as unrooted)
        mv "$UNROOTED_DIR/$gene_name.treefile" "$UNROOTED_DIR/$gene_name.unrooted.tre"
        echo -n "✓ tree inferred "
        
        # Copy unrooted tree to ALL_GENE_TREES folder
        cp "$UNROOTED_DIR/$gene_name.unrooted.tre" "$ALL_TREES_DIR/${gene_name}.unrooted.tre"
        
        # Root the tree with EM42
        python3 << EOF > "$ROOTED_DIR/${gene_name}_rooting.log" 2>&1
try:
    from ete3 import Tree
    
    # Read the unrooted tree
    tree_file = "$UNROOTED_DIR/$gene_name.unrooted.tre"
    rooted_file = "$ROOTED_DIR/${gene_name}.rooted.tre"
    
    # Load the tree
    t = Tree(tree_file, format=1)
    
    # Check if EM42 exists in the tree
    leaf_names = [leaf.name for leaf in t.get_leaves()]
    
    if "EM42" in leaf_names:
        # Set EM42 as outgroup
        t.set_outgroup("EM42")
        t.write(outfile=rooted_file, format=1)
        print("✓ rooted with EM42")
    else:
        # EM42 not found, save unrooted tree
        t.write(outfile=rooted_file, format=1)
        print("⚠ EM42 not found - saved unrooted")
        print(f"  Available: {', '.join(leaf_names[:3])}...")
    
    # Also create a version with branch support
    if "EM42" in leaf_names:
        t2 = Tree(tree_file, format=1)
        t2.set_outgroup("EM42")
        t2.write(outfile="$ROOTED_DIR/${gene_name}.rooted_with_support.tre", format=1)
    
    # Also save a copy to ALL_GENE_TREES folder
    import shutil
    if "EM42" in leaf_names:
        shutil.copy(rooted_file, "$ALL_TREES_DIR/${gene_name}.rooted_EM42.tre")
    else:
        shutil.copy(tree_file, "$ALL_TREES_DIR/${gene_name}.unrooted.tre")
    
except ImportError:
    print("⚠ ete3 not installed - copying unrooted tree")
    import shutil
    shutil.copy("$UNROOTED_DIR/$gene_name.unrooted.tre", "$ROOTED_DIR/${gene_name}.rooted.tre")
    shutil.copy("$UNROOTED_DIR/$gene_name.unrooted.tre", "$ALL_TREES_DIR/${gene_name}.unrooted.tre")
except Exception as e:
    print(f"✗ rooting error: {e}")
    import shutil
    shutil.copy("$UNROOTED_DIR/$gene_name.unrooted.tre", "$ROOTED_DIR/${gene_name}.rooted.tre")
    shutil.copy("$UNROOTED_DIR/$gene_name.unrooted.tre", "$ALL_TREES_DIR/${gene_name}.unrooted.tre")
EOF
        
        # Check if rooting was successful
        if [ -f "$ROOTED_DIR/${gene_name}.rooted.tre" ]; then
            # Check if EM42 was found
            if grep -q "rooted with EM42" "$ROOTED_DIR/${gene_name}_rooting.log"; then
                echo "✓ rooted (EM42)"
                rooted_success=$((rooted_success + 1))
            else
                echo "⚠ unrooted (EM42 not found)"
            fi
        else
            echo "⚠ rooting failed"
        fi
        
        success=$((success + 1))
    else
        echo "✗ tree inference failed"
        failed=$((failed + 1))
    fi
done

echo ""
echo "=================================================="
echo "GENE TREE INFERENCE COMPLETE"
echo "=================================================="
echo "Total genes processed: $count"
echo "Successful trees:      $success"
echo "Failed genes:          $failed"
echo "Successfully rooted:   $rooted_success (with EM42)"
echo ""
echo "Output locations:"
echo "  Unrooted trees (no outgroup):     $UNROOTED_DIR"
echo "  Rooted trees (EM42 outgroup):     $ROOTED_DIR"
echo "  All trees combined:               $ALL_TREES_DIR"
echo ""
echo "Files created:"
echo "  In UNROOTED_TREES:"
echo "    - *.unrooted.tre:    Unrooted gene trees (raw IQ-TREE output)"
echo "    - *.log:             IQ-TREE log files"
echo "    - *.iqtree:          IQ-TREE report files"
echo ""
echo "  In ROOTED_TREES_EM42:"
echo "    - *.rooted.tre:                Trees rooted with EM42"
echo "    - *.rooted_with_support.tre:   Rooted trees with branch support"
echo "    - *_rooting.log:               Rooting process logs"
echo ""
echo "  In ALL_GENE_TREES:"
echo "    - *.unrooted.tre:      Unrooted trees (copy)"
echo "    - *.rooted_EM42.tre:   Rooted trees (copy)"
echo "=================================================="

# Create combined files for ASTRAL and other analyses
if [ $success -gt 0 ]; then
    echo ""
    echo "Creating combined files for downstream analyses..."
    
    # Combined unrooted trees
    cat "$UNROOTED_DIR"/*.unrooted.tre > "$ALL_TREES_DIR/all_unrooted_trees.tre" 2>/dev/null
    unrooted_count=$(grep -c ";" "$ALL_TREES_DIR/all_unrooted_trees.tre" 2>/dev/null || echo "0")
    echo "  ✓ Combined $unrooted_count unrooted trees: $ALL_TREES_DIR/all_unrooted_trees.tre"
    
    # Combined rooted trees (for ASTRAL)
    cat "$ROOTED_DIR"/*.rooted.tre > "$ALL_TREES_DIR/all_rooted_trees_EM42.tre" 2>/dev/null
    rooted_count=$(grep -c ";" "$ALL_TREES_DIR/all_rooted_trees_EM42.tre" 2>/dev/null || echo "0")
    echo "  ✓ Combined $rooted_count rooted trees (EM42): $ALL_TREES_DIR/all_rooted_trees_EM42.tre"
    
    # Also create a list of successful trees
    ls "$UNROOTED_DIR"/*.unrooted.tre > "$ALL_TREES_DIR/successful_unrooted_trees.txt" 2>/dev/null
    ls "$ROOTED_DIR"/*.rooted.tre > "$ALL_TREES_DIR/successful_rooted_trees.txt" 2>/dev/null
    
    echo "  ✓ Tree lists saved to: $ALL_TREES_DIR/successful_*_trees.txt"
fi

echo ""
echo "=================================================="
echo "FOLDER STRUCTURE SUMMARY"
echo "=================================================="
echo "$OUTPUT_DIR/"
echo "├── UNROOTED_TREES/          # Raw gene trees (no outgroup)"
echo "│   ├── *.unrooted.tre"
echo "│   ├── *.log"
echo "│   └── *.iqtree"
echo "├── ROOTED_TREES_EM42/       # Trees rooted with EM42"
echo "│   ├── *.rooted.tre"
echo "│   ├── *.rooted_with_support.tre"
echo "│   └── *_rooting.log"
echo "└── ALL_GENE_TREES/          # Combined collections"
echo "    ├── all_unrooted_trees.tre"
echo "    ├── all_rooted_trees_EM42.tre"
echo "    ├── *.unrooted.tre"
echo "    └── *.rooted_EM42.tre"
echo "=================================================="

echo ""
echo "=================================================="
echo "NEXT STEPS: Run ASTRAL species tree inference"
echo "=================================================="
echo "Using rooted trees (EM42 as outgroup):"
echo "  java -jar /home/stuint/software/Astral/astral.5.7.8.jar -i $ALL_TREES_DIR/all_rooted_trees_EM42.tre -o species_tree.tre"
echo ""
echo "Or using unrooted trees (ASTRAL will handle unrooted):"
echo "  java -jar /home/stuint/software/Astral/astral.5.7.8.jar -i $ALL_TREES_DIR/all_unrooted_trees.tre -o species_tree_unrooted.tre"
echo ""
echo "To monitor progress while running:"
echo "  tail -f $UNROOTED_DIR/*.log"
echo "=================================================="
