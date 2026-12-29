#!/usr/bin/env nextflow

/*
 * Run vcf2maf to convert .maf inputs to .vcf
 */
process MAF2VCF {
    //stageInMode 'copy'

    //container 'community.wave.seqera.io/library/vcf2maf:1.6.22--77c79f05b3a5751b'
    container 'community.wave.seqera.io/library/samtools_vcf2maf:ea09bf04c68e5d0d'

    input:
      tuple val(sample), path(input)
      tuple path(ref), path(dict)

    output:
      tuple val(sample), path("${input.maf.simpleName}.vcf.gz"), emit: vcf
      tuple path(ref), path("*.fai"), path(dict), emit: index

    script:
    """
    perl /opt/conda/bin/maf2vcf.pl --input-maf ${input} \
      --output-dir . \
      --ref-fasta ${ref} \
      --tum-depth-col "t_depth" \
      --tum-rad-col "t_ref_count" \
      --tum-vad-col "t_alt_count" \
      --nrm-depth-col "n_depth"
    """
    

}