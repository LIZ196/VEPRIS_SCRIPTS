#!/bin/bash

cd /home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs/GENE_TREES/TREESHRINK_OUTPUT

echo "=== ASTRAL Species Tree Inference ==="
echo "Working directory: $(pwd)"
echo ""

# Combine trees
echo "Combining gene trees..."
cat *.tre > all_gene_trees.tre
TREE_COUNT=$(grep -c ';' all_gene_trees.tre)
echo "Combined $TREE_COUNT gene trees"
echo ""

# Run ASTRAL
echo "Running ASTRAL..."
java -jar /home/stuint/software/Astral/astral.jar -i all_gene_trees.tre -o species_tree.tre

echo ""
echo "=== Species Tree ==="
cat species_tree.tre
echo ""

# Run with support
echo "Running ASTRAL with branch support..."
java -jar /home/stuint/software/Astral/astral.jar -i all_gene_trees.tre -o species_tree_with_support.tre -b 100

# Save results
mkdir -p ../SPECIES_TREE
cp species_tree.tre species_tree_with_support.tre all_gene_trees.tre ../SPECIES_TREE/

echo ""
echo "=== Results saved to ==="
echo "/home/stuint/M.C.L_A_26/FOUR_FOLDER_ANALYSIS/ALL_FNAs/SPECIES_TREE/"
ls -la ../SPECIES_TREE/

echo ""
echo "Done!"
