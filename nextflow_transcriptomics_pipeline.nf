#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// -----------------------------
// Process 1: DownloadReads
// -----------------------------
process DownloadReads {

    tag "DownloadReads"

    output:
    path "raw_fastq/*.fastq.gz"

    script:
    """
    mkdir -p raw_fastq

    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/027/SRR12808527/SRR12808527.fastq.gz -o raw_fastq/ctl_1.fastq.gz
    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/028/SRR12808528/SRR12808528.fastq.gz -o raw_fastq/ctl_2.fastq.gz
    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/029/SRR12808529/SRR12808529.fastq.gz -o raw_fastq/ctl_3.fastq.gz
    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/097/SRR12808497/SRR12808497.fastq.gz -o raw_fastq/uvc_1.fastq.gz
    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/098/SRR12808498/SRR12808498.fastq.gz -o raw_fastq/uvc_2.fastq.gz
    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/099/SRR12808499/SRR12808499.fastq.gz -o raw_fastq/uvc_3.fastq.gz
    """
}

// -----------------------------
// Process 2: FastQC
// -----------------------------
process FastQC {

    tag { fastq_file.baseName }

    input:
    path fastq_file

    output:
    path "fastqc_reports/*"

    script:
    """
    mkdir -p fastqc_reports
    fastqc $fastq_file --outdir fastqc_reports --threads 4 --quiet
    multiqc fastqc_reports --outdir fastqc_reports --filename multiqc_report_raw.html --quiet
    """
}

// -----------------------------
// Process 3: TrimReads (fastp)
// -----------------------------
process TrimReads {

    tag { fastq_file.baseName }

    input:
    path fastq_file

    output:
    path "trimmed/*"

    script:
    """
    mkdir -p trimmed fastp_reports trimmed_fastqc_reports

    sample=\$(basename $fastq_file .fastq.gz)

    fastp -i $fastq_file -o trimmed/\${sample}_trimmed.fastq.gz \
        --html fastp_reports/\${sample}_fastp.html \
        --json fastp_reports/\${sample}_fastp.json \
        --thread 4

    fastqc trimmed/\${sample}_trimmed.fastq.gz --outdir trimmed_fastqc_reports --threads 4 --quiet
    multiqc trimmed_fastqc_reports --outdir trimmed_fastqc_reports --filename multiqc_report_trimmed.html --quiet
    """
}

// -----------------------------
// Process 4: DownloadGenome
// -----------------------------
process DownloadGenome {

    tag "DownloadGenome"

    output:
    path "genome/a_thaliana.fa"

    script:
    """
    mkdir -p genome
    wget -O genome/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz \
        https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-62/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz
    gunzip -f genome/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz
    mv genome/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa genome/a_thaliana.fa
    """
}

// -----------------------------
// Process 5: BuildHISAT2Index
// -----------------------------
process BuildHISAT2Index {

    tag "BuildHISAT2Index"

    input:
    path genome_fa

    output:
    path "genomeIndex/*"

    script:
    """
    mkdir -p genomeIndex
    hisat2-build ${genome_fa} genomeIndex/a_thaliana_index
    echo "HISAT2 genome indexing complete."
    """
}

// -----------------------------
// Process 6: DownloadGTF
// -----------------------------
process DownloadGTF {

    tag "DownloadGTF"

    output:
    path "genome/a_thaliana.gtf"

    script:
    """
    mkdir -p genome
    wget -O genome/Arabidopsis_thaliana.TAIR10.62.gtf.gz \
        https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-62/gtf/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.62.gtf.gz
    gunzip -f genome/Arabidopsis_thaliana.TAIR10.62.gtf.gz
    mv genome/Arabidopsis_thaliana.TAIR10.62.gtf genome/a_thaliana.gtf
    """
}

// -----------------------------
// Process 7: HISAT2Align
// -----------------------------
process HISAT2Align {

    tag { trimmed_fastq.baseName }

    input:
    path trimmed_fastq
    path genome_index

    output:
    path "alignments/*_sorted.bam"

    script:
    """
    mkdir -p alignments
    sample=\$(basename ${trimmed_fastq} _trimmed.fastq.gz)
    bam_file=alignments/\${sample}_sorted.bam

    hisat2 -x ${genome_index} -U ${trimmed_fastq} -S alignments/\${sample}.sam
    samtools view -@ 4 -bS alignments/\${sample}.sam | samtools sort -@ 4 -o \$bam_file
    samtools index \$bam_file
    rm alignments/\${sample}.sam
    """
}

// -----------------------------
// Process 8: FeatureCounts
// -----------------------------
process FeatureCounts {

    tag "FeatureCounts"

    input:
    path bam_files
    path gtf_file

    output:
    path "counts/*"

    script:
    """
    mkdir -p counts
    featureCounts -T 8 -t exon -g gene_id -a ${gtf_file} -o counts/gene_counts.txt ${bam_files.join(' ')}
    """
}

// -----------------------------
// Workflow definition
// -----------------------------
workflow {

    // Step 1: Download raw FASTQ files
    raw_fastq_ch = DownloadReads()

    // Step 2: FastQC on raw reads
    fastqc_ch = FastQC(raw_fastq_ch)

    // Step 3: Trim reads
    trimmed_fastq_ch = TrimReads(raw_fastq_ch)

    // Step 4: Download genome fasta
    genome_fa_ch = DownloadGenome()

    // Step 5: Build HISAT2 index
    genome_index_ch = BuildHISAT2Index(genome_fa_ch)

    // Step 6: Download GTF annotation
    gtf_ch = DownloadGTF()

    // Step 7: Align trimmed reads
    bam_ch = HISAT2Align(trimmed_fastq_ch, genome_index_ch)

    // Step 8: Generate gene counts
    FeatureCounts(bam_ch, gtf_ch)
}

