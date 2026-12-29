#!/usr/bin/env nextflow

/*
 * Keep biallelic, heterozygous SNPs and unphase the genotypes
 */

process SNPFILTER {

    tag "$sample"
    debug true

    publishDir "results/snp", mode: 'copy', pattern: "*.filtered.vcf.gz"

    container 'community.wave.seqera.io/library/bcftools:1.23.1--4d193a5f61d4aed7'

    input:
        tuple val(sample), path(bam), path(vcf), val(from_maf)

    output:
        tuple val(sample), path(bam), path("${sample}.filtered.vcf.gz"), emit: snp_vcf

    script:
    def expected = from_maf ? 2 : 1
    """
    set -o pipefail

    n=\$(bcftools query -l ${vcf} | wc -l)
    if [ "\$n" -ne ${expected} ]; then
        echo "ERROR: ${sample}: expected ${expected} sample column(s) in ${vcf}, found \$n" >&2
        exit 1
    fi

    # One column for .vcf inputs; for MAF-derived VCFs the first column is the tumor
    column=\$(bcftools query -l ${vcf} | awk 'NR==1')

    for c in {1..22} X Y; do echo "chr\$c \$c"; done > chr_map.txt
    echo "chrM MT" >> chr_map.txt

    # indels out -> join records sharing a position -> biallelic only -> het only -> unphase
    bcftools view -s "\$column" -Ou ${vcf} \\
        | bcftools annotate --rename-chrs chr_map.txt -Ou \\
        | bcftools view -v snps -Ou \\
        | bcftools norm -m +snps -Ou \\
        | bcftools view -m2 -M2 -v snps -g het -Ou \\
        | bcftools +setGT -Oz -o ${sample}.filtered.vcf.gz -- -t a -n u

    kept=\$(bcftools view -H ${sample}.filtered.vcf.gz | wc -l)
    echo "[SNPFILTER] ${sample}: \$kept heterozygous SNPs kept"
    """
}
