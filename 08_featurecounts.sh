#!/bin/bash
# 08_featureCounts.sh

# Directories
ALIGN_DIR="/home1/amr31/transcriptomics/alignments"
COUNT_DIR="/home1/amr31/transcriptomics/counts"
ANNOTATION="/home1/amr31/transcriptomics/a_thaliana.gtf"

# Create output directory
mkdir -p "$COUNT_DIR"

# Run featureCounts on all BAM files
featureCounts -T 8 -t exon -g gene_id \
  -a "$ANNOTATION" \
  -o "$COUNT_DIR/gene_counts.txt" \
  "$ALIGN_DIR"/*.bam

echo " Gene-level read counting complete."

