nextflow.enable.dsl=2

// process 1: DownloadReads
process DownloadReads {

    tag "RNAseq_FASTQ_download"

    output:
    path "raw_fastq/*.fastq.gz"

    script:
    """
    echo "### Downloading samples"

    mkdir -p raw_fastq

    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/027/SRR12808527/SRR12808527.fastq.gz -o raw_fastq/ctl_1.fastq.gz
    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/028/SRR12808528/SRR12808528.fastq.gz -o raw_fastq/ctl_2.fastq.gz
    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/029/SRR12808529/SRR12808529.fastq.gz -o raw_fastq/ctl_3.fastq.gz

    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/097/SRR12808497/SRR12808497.fastq.gz -o raw_fastq/uvc_1.fastq.gz
    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/098/SRR12808498/SRR12808498.fastq.gz -o raw_fastq/uvc_2.fastq.gz
    curl -L ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR128/099/SRR12808499/SRR12808499.fastq.gz -o raw_fastq/uvc_3.fastq.gz
    """
}

workflow {
    DownloadReads()
}

// process 2 FastQC
process FastQC {

    tag { sample }

    input:
    path fastq_file

    output:
    path "fastqc_reports/*"

    script:
    // Extract sample name from file
    sample = fastq_file.baseName

    """
    mkdir -p fastqc_reports
    fastqc $fastq_file --outdir fastqc_reports --threads 4 --quiet
    multiqc fastqc_reports --outdir fastqc_reports --filename multiqc_report_raw.html --quiet
    """
}

// -------------------
// Workflow
// -------------------
workflow {

    // Channel from DownloadReads outputs
    raw_fastq_ch = Channel.fromPath('raw_fastq/*.fastq.gz')

    // Run FastQC on all downloaded files
    FastQC(raw_fastq_ch)
}

// Process 3: TrimReads
process TrimReads {

    tag { sample }

    input:
    path fastq_file

    output:
    path "trimmed/*"

    script:
    // Extract sample name
    sample = fastq_file.baseName

    """
    mkdir -p trimmed fastp_reports trimmed_fastqc_reports

    # Run fastp
    fastp -i $fastq_file \
          -o trimmed/${sample}_trimmed.fastq.gz \
          --html fastp_reports/${sample}_fastp.html \
          --json fastp_reports/${sample}_fastp.json \
          --thread 4

    # Run FastQC on trimmed reads
    fastqc trimmed/${sample}_trimmed.fastq.gz \
           --outdir trimmed_fastqc_reports \
           --threads 4 \
           --quiet

    multiqc trimmed_fastqc_reports \
           --outdir trimmed_fastqc_reports \
           --filename multiqc_report_trimmed.html \
           --quiet
    """
}

// Process 4: DownloadGenome
process DownloadGenome {

    tag "DownloadGenome"

    output:
    path "genome/a_thaliana.fa"

    script:
    """
    mkdir -p genome

    # Download reference genome
    wget -O genome/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz \
        https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-62/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz

    # Unzip
    gunzip -f genome/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz

    # Rename for convenience
    mv genome/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa genome/a_thaliana.fa
    """
}

// Process 5: BuildHISAT2Index
process BuildHISAT2Index {

    tag "BuildHISAT2Index"

    input:
    path genome_fa from DownloadGenome.out

    output:
    path "genomeIndex/*"

    script:
    """
    mkdir -p genomeIndex

    # Build HISAT2 index
    hisat2-build ${genome_fa} genomeIndex/a_thaliana_index

    echo "HISAT2 genome indexing complete."
    """
}

// Process 6: DownloadGTF
process DownloadGTF {

    tag "DownloadGTF"

    output:
    path "genome/a_thaliana.gtf"

    script:
    """
    mkdir -p genome

    # Download the GTF annotation file
    wget -O genome/Arabidopsis_thaliana.TAIR10.62.gtf.gz \
        https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-62/gtf/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.62.gtf.gz

    # Unzip
    gunzip -f genome/Arabidopsis_thaliana.TAIR10.62.gtf.gz

    # Rename for convenience
    mv genome/Arabidopsis_thaliana.TAIR10.62.gtf genome/a_thaliana.gtf
    """
}

// Process 7: HISAT2Align 
process HISAT2Align {

    tag "$sample"

    input:
    path trimmed_fastq from trimmed_fastq_ch       // channel from trimming step
    path genome_index from genome_index_ch         // channel from BuildHISAT2Index process

    output:
    path "alignments/*_sorted.bam"                // output sorted BAM files
    path "alignments/*_sorted.bam.bai"            // BAM index files

    script:
    """
    mkdir -p alignments

    sample=\$(basename ${trimmed_fastq} _trimmed.fastq.gz)
    bam_file=alignments/\${sample}_sorted.bam

    # Skip if BAM already exists
    if [ -f "\$bam_file" ]; then
        echo "Skipping \${sample}: already aligned."
        exit 0
    fi

    echo "Aligning sample: \$sample"

    # Run HISAT2 alignment
    hisat2 -x ${genome_index} -U ${trimmed_fastq} -S alignments/\${sample}.sam

    # Convert SAM to BAM, sort and index
    samtools view -@ 4 -bS alignments/\${sample}.sam | samtools sort -@ 4 -o \$bam_file
    samtools index \$bam_file

    # Remove intermediate SAM file
    rm alignments/\${sample}.sam

    echo "Sample \$sample aligned and sorted successfully."
    """
}


nextflow.enable.dsl=2

workflow {

    // Step 1: Download raw FASTQ files
    raw_fastq_ch = DownloadReads()

    // Step 2: Run FastQC on raw reads
    fastqc_ch = FastQC(raw_fastq_ch)

    // Step 3: Trim reads
    trimmed_fastq_ch = TrimReads(raw_fastq_ch)

    // Step 4: Download genome
    genome_fa_ch = DownloadGenome()

    // Step 5: Build HISAT2 index
    genome_index_ch = BuildHISAT2Index(genome_fa_ch)

    // Step 6: Download GTF annotation
    gtf_ch = DownloadGTF()

    // Step 7: Align trimmed reads
    bam_ch = HISAT2Align(trimmed_fastq_ch, genome_index_ch)

    // Step 8: Generate gene counts
    FeatureCounts(bam_ch.collect(), gtf_ch)
}

