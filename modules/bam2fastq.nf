#!/usr/bin/env nextflow

/*
 * Run bam2fastq to convert .bam inputs to .fastq
 */

process BAM2FASTQ {

    tag "$sample"

    publishDir "results/fastq/forward", mode: 'copy', pattern: "*_R1.fastq.gz"
    publishDir "results/fastq/reverse", mode: 'copy', pattern: "*_R2.fastq.gz"

    container 'community.wave.seqera.io/library/samtools:1.23.1--d76a06ff3aefee52'

    input:
        // stageAs stops an input called <sample>_sorted.bam from being overwritten
        tuple val(sample), path(bam, stageAs: 'input/*'), path(maf)

    output:
        tuple val(sample), path("${sample}_R1.fastq.gz"), path("${sample}_R2.fastq.gz"), emit: pe_fastq
        tuple val("${task.process}"), val('samtools'), eval('samtools --version | sed -n 1p'), emit: versions_samtools, topic: versions

    script:
    def sorted_bam = "${sample}_sorted.bam"
    """
    samtools sort -n ${bam} -o ${sorted_bam} -@ ${task.cpus}
    samtools fastq ${sorted_bam} \
        -1 ${sample}_R1.fastq.gz \
        -2 ${sample}_R2.fastq.gz \
        -0 /dev/null -s /dev/null -n \
        -@ ${task.cpus}
    """
}
