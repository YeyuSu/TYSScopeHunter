#!/bin/bash
# Example usage scripts for BindCraft Filter

# Example 1: Skeleton filter (fast screening)
echo "Example 1: Skeleton filter for UNK residues"
python skeleton_filter.py \
    -i designs/ \
    --residue-name UNK \
    --distance 6.0 \
    -o skeleton_results.csv

# Example 2: Full analysis with fast mode
echo "Example 2: Full analysis with fast mode and iptm pre-filtering"
python bindcraft_filter.py \
    -i binders/ \
    -o results.csv \
    --fast \
    --iptm-threshold 0.5 \
    --processes 20

# Example 3: Two-step filtering workflow
echo "Example 3: Two-step filtering workflow"
# Step 1: Skeleton filter
python skeleton_filter.py -i all_designs/ --residue-name UNK -o step1_skeleton.csv

# Step 2: Full analysis on passed designs
python bindcraft_filter.py \
    -i selected_designs/ \
    --fast \
    --iptm-threshold 0.0 \
    -o step2_full_analysis.csv

