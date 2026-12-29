#!/usr/bin/env nextflow

/*
 * Decompress a MAF (if needed) and remove the "chr" prefix
 */
process GUNZIP {

    input:
        // stageAs stops an input already called <sample>.maf from being overwritten
        tuple val(sample), path(bam), path(maf, stageAs: 'input/*')

    output:
        tuple val(sample), path(bam), path("${sample}.maf"), emit: unzipped
        tuple val("${task.process}"), val('gunzip'), eval('gunzip --version'), emit: gunzip_versions, topic: versions

    script:
    """
    gunzip -cf ${maf} | awk -F'\\t' '
        BEGIN { OFS = "\\t"; found=0 }
        /^#/ { print; next } # print unchanged header lines
        !found {
            for (i = 1; i <= NF; i++)
                if (\$i == "Chromosome") col = i # Find the column index for "Chromosome"
            found = 1
            hdr = NF # number of columns in the header
            print # print header
            next
        }
        {
            if (NF == hdr - 1) { # if number of fields is one less than header, shift fields to the right, fill the 15th column with an empty string
                for (i = NF; i >= 15; i--) \$(i+1) = \$i
                \$15 = ""
            }
            sub(/^chr/, "", \$col) #  Remove "chr" prefix if present in the beginning
            if (\$col == "M") \$col = "MT" # Change "M" to "MT"
            print
        }
    ' > ${sample}.maf
    """
}
