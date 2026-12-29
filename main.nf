#!/usr/bin/env nextflow

// Workflow include statements
include { PREPARE_INPUTS } from './workflows/prepare_inputs.nf'

workflow {

    main:
    ref_genome_ch = channel.value([file(params.ref_genome), file(params.ref_fai), file(params.ref_dict)])
    
    thousand_genomes_ch = channel.fromPath(params.thousand_genomes).first()

    PREPARE_INPUTS(params.input, ref_genome_ch, thousand_genomes_ch)

    channel.topic('versions')
        .toList()
        .map{ entries ->
            entries
                .collect{ proc, tool, ver -> [proc, tool, ver.toString().trim()] }
                .unique()
                .groupBy{ it[0] }
                .collectEntries { proc, rows ->
                    [ (proc): rows.collectEntries { [ (it[1]): it[2] ] } ]
                }
        }
        .map { versionsMap ->
            def sb = new StringBuilder()
            versionsMap.sort().each { proc, tools ->
                sb << "\"${proc}\":\n"
                tools.sort().each { tool, ver ->
                    sb << " ${tool}: \"${ver}\"\n"
                }
            }
            sb.toString()
        }
        .collectFile(name: 'versions.yml', storeDir: ".")

    publish:
    vcf   = PREPARE_INPUTS.out.snp_files
    fastq = PREPARE_INPUTS.out.pe_fastq

}

output {

    vcf {
        path 'vcf'
        mode 'copy'
    }
    fastq {
        path 'fastq'
        mode 'copy'
    }
}
