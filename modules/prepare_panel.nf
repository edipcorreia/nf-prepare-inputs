#!/usr/bin/env nextflow

/*
 * Prepare the 1000 Genomes VCF once for all samples: biallelic SNPs, sites only
 */

process PREPARE_PANEL {

    container 'community.wave.seqera.io/library/bcftools:1.23.1--4d193a5f61d4aed7'

    input:
        path thousand_genomes

    output:
        tuple path("panel.sites.vcf.gz"), path("panel.sites.vcf.gz.tbi"), emit: panel

    script:
    """
    set -o pipefail

    for c in {1..22} X Y; do echo "chr\$c \$c"; done > chr_map.txt
    echo "chrM MT" >> chr_map.txt

    bcftools view -G -v snps -Ou ${thousand_genomes} \
        | bcftools annotate --rename-chrs chr_map.txt -Ou \
        | bcftools norm -m +snps -Ou \
        | bcftools view -m2 -M2 -Oz -o panel.sites.vcf.gz
    bcftools index -t panel.sites.vcf.gz
    """
}
