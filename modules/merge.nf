#!/usr/bin/env nextflow

/*
 * Merge each sample VCF with the prepared 1000 Genomes sites
 */

process MERGE {

    tag "$sample"

    container 'community.wave.seqera.io/library/bcftools:1.23.1--4d193a5f61d4aed7'

    input:
        tuple val(sample), path(bam), path(vcf)
        tuple path(panel), path(panel_tbi)

    output:
        tuple val(sample), path(bam), path("${sample}_merged.vcf.gz"), emit: merged_vcf
        tuple val("${task.process}"), val('bcftools'), eval('bcftools --version'), emit: versions_bcftools, topic: versions

    script:
    """
    set -o pipefail

    bcftools index -t ${vcf}
    # Sites where sample and panel disagree on ALT become multiallelic here, so drop them
    bcftools merge -m snps -Ou ${vcf} ${panel} \
        | bcftools view -m2 -M2 -Oz -o ${sample}_merged.vcf.gz
    """
}
