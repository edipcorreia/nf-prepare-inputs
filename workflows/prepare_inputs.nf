#!/usr/bin/env nextflow

/*
 * Input validation -> conversion (.maf to .vcf / .bam to .fastq) -> VCF filtering -> 1000 Genomes merge
 *
 * Samplesheet: header "sample_id,sequencing_reads_r1,sequencing_reads_r2,simple_nucleotide_variation"
 * Each sample needs exactly one variant file (.vcf/.maf, optionally .gz) and two .bam or .fastq[.gz] files.
 * Relative paths are resolved against the samplesheet's folder.
 */

include { GUNZIP        } from '../modules/gunzip.nf'
include { MAF2VCF       } from '../modules/maf2vcf.nf'
include { BAM2FASTQ     } from '../modules/bam2fastq.nf'
include { SNPFILTER     } from '../modules/snpfilter.nf'
include { PREPARE_PANEL } from '../modules/prepare_panel.nf'
include { MERGE         } from '../modules/merge.nf'

def fileType(String name) {
    if( name ==~ /(?i).+\.vcf(\.gz)?/   )   return 'vcf'
    if( name ==~ /(?i).+\.maf(\.gz)?/   )   return 'maf'
    if( name ==~ /(?i).+\.bam/          )   return 'bam'
    if( name ==~ /(?i).+\.fastq(\.gz)?/ )   return 'fastq'
    return null
}

// Checks the whole samplesheet and reports every problem at once, before any task starts
def validateSamplesheet(sheet) {
    if( !sheet.exists() )
        error "Samplesheet not found: ${sheet}"

    def lines = sheet.readLines().collect { line -> line.replace('\uFEFF', '').trim() }
    if( !lines || lines[0].split(',', -1).collect { col -> col.trim() } != ['sample_id', 'sequencing_reads_r1', 'sequencing_reads_r2', 'simple_nucleotide_variation'] )
        error "Samplesheet ${sheet}: the first line must be exactly 'sample_id,sequencing_reads_r1,sequencing_reads_r2,simple_nucleotide_variation'"

    def errors = []
    def rows   = []

    lines.drop(1).eachWithIndex { line, i ->
        if( !line ) return
        def where = "line ${i + 2}"
        def cols  = line.split(',', -1).collect { col -> col.trim() }
        if( cols.size() != 4 || !cols[0] || !cols[1] || !cols[2] || !cols[3] ) {
            errors << "${where}: expected 'sample_id,sequencing_reads_r1,sequencing_reads_r2,simple_nucleotide_variation', got '${line}'"
            return
        }
        def id   = cols[0]
        def reads = cols[1,2]
        def variant = cols[3]
        def variant_type = fileType(variant)

        // Check if the paired-end reads exist and are non-empty and file formats match
        if( reads.any { read -> !read } ) {
            errors << "${where}: both sequencing_reads_r1 and sequencing_reads_r2 must be specified"
            return
        }

        if( reads.each { read -> fileType(read) != 'fastq' && fileType(read) != 'bam' } ) {
            errors << "${where}: sequencing_reads_r1 and sequencing_reads_r2 must both be either .fastq[.gz] or .bam"
            return
        }

        // Need to add the step that resolves relative paths
        // ...

        // Downstream steps name files with simpleName, which cuts at the first dot
        if( !(id ==~ /[A-Za-z0-9_-]+/) )
            errors << "${where}: sample_id '${id}' may only contain letters, digits, '_' and '-'"

        if( !variant_type ) {
            errors << "${where}: unsupported extension '${variant}' (use .vcf[.gz] or .maf[.gz])"
            return
        }

        // Need to resolve the path if it's relative, add startswith('.') or startswith('..') to allow relative paths that don't start with a slash
        def path = variant.startsWith('/') || variant.contains('://') ? file(variant) : sheet.parent.resolve(variant)
        if( !path.exists() )
            errors << "${where}: file not found: ${path}"
        else if( path.size() == 0 )
            errors << "${where}: file is empty: ${path}"

        rows << [id: id, type: variant_type, path: path]
    }

    if( !rows && !errors )
        errors << "the samplesheet has no samples"

    rows.groupBy { row -> row.id }.each { id, group ->
        def nVariants = group.count { row -> row.type != 'bam' }
        def nBams     = group.count { row -> row.type == 'bam' }
        if( nVariants != 1 )
            errors << "sample '${id}': needs exactly one .vcf or .maf, found ${nVariants}"
        if( nBams != 1 )
            errors << "sample '${id}': needs exactly one .bam, found ${nBams}"
    }

    if( errors )
        error "Invalid samplesheet ${sheet}:\n  - " + errors.join('\n  - ')

    return rows
}

workflow PREPARE_INPUTS {

    take:
        samplesheet       // path to the samplesheet
        ref_genome_ch     // value channel: [fasta, fai, dict]
        thousand_genomes  // value channel: 1000 Genomes VCF

    main:
        rows_ch = channel.fromList(validateSamplesheet(file(samplesheet)))

        by_type = rows_ch.branch { row ->
            vcf  : row.type == 'vcf'
            maf  : row.type == 'maf'
            bam  : row.type == 'bam'
            fastq: row.type == 'fastq'
        }

        // .maf -> .vcf (GUNZIP also removes the "chr" prefix so it matches the reference)
        GUNZIP(by_type.maf.map { row -> tuple(row.id, row.path) })

        MAF2VCF(
            GUNZIP.out.unzipped,
            ref_genome_ch.map { fasta, _fai, dict -> tuple(fasta, dict) }
        )

        // .bam -> paired .fastq.gz
        BAM2FASTQ(by_type.bam.map { row -> tuple(row.id, row.path) })

        // The last element says whether the VCF came from a MAF (tumor + normal columns)
        vcf_ch = by_type.vcf
            .map { row -> tuple(row.id, row.path, false) }
            .mix(MAF2VCF.out.vcf.map { id, bam, vcf -> tuple(id, bam, vcf, true) })

        SNPFILTER(vcf_ch)

        PREPARE_PANEL(thousand_genomes)

        MERGE(SNPFILTER.out.snp_vcf, PREPARE_PANEL.out.panel)

    emit:
        snp_files = MERGE.out.merged_vcf    // [sample, placeholder, vcf]
        fastq     = BAM2FASTQ.out.pe_fastq  // [sample, R1, R2]
}
