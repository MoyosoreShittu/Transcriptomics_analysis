#!/bin/bash
# 07_hisat2_align.sh
# Align single-end reads to the reference genome using HISAT2

# Define directories
TRIMMED_DIR="/home1/amr31/transcriptomics/trimmed"
OUT_DIR="/home1/amr31/transcriptomics/alignments"
INDEX="/home1/amr31/transcriptomics/genomeIndex/a_thaliana_index"

mkdir -p $OUT_DIR
# Build HISAT2 index if missing
if [ ! -f "${INDEX}.1.ht2" ]; then
    echo "HISAT2 genome index not found. Building now..."
    hisat2-build /home1/amr31/transcriptomics/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa $INDEX
    echo "Index built successfully."
fi


# Loop over single-end FASTQ files
for fq in ${TRIMMED_DIR}/*_trimmed.fastq.gz
do
    sample=$(basename $fq _trimmed.fastq.gz)
    bam_file="${OUT_DIR}/${sample}_sorted.bam"

  # Skip if BAM already exists
    if [ -f "$bam_file" ]; then
        echo "Skipping ${sample}: already aligned."
        continue
    fi

    echo "Aligning sample: $sample"

    hisat2 -x $INDEX -U $fq -S ${OUT_DIR}/${sample}.sam

    # Convert SAM to BAM, sort, and index
    samtools view -@ 4 -bS ${OUT_DIR}/${sample}.sam | samtools sort -@ 4 -o ${OUT_DIR}/${sample}_sorted.bam
    samtools index ${OUT_DIR}/${sample}_sorted.bam

    # Remove SAM file to save space
    rm ${OUT_DIR}/${sample}.sam

    echo "Sample ${sample} aligned and sorted successfully."
done

echo " All single-end samples have been aligned and sorted successfully."

  
