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
    if( name ==~ /(?i).+\.vcf(\.gz)?/                                   )   return 'vcf'
    if( name ==~ /(?i).+\.maf(\.gz)?/                                   )   return 'maf'
    if( name ==~ /(?i).+\.bam/                                          )   return 'bam'
    if( name ==~ /(?i).+\.fastq(\.gz)?/ || name ==~ /(?i).+\.fq(\.gz)?/ )   return 'fastq'
    return null
}

// Absolute paths and URLs are used as they are. Everything else, including ./ and ../, is resolved relative to the samplesheet's folder.
def resolvePath(sheet, String name) {
    if( name.startsWith('/') || name.contains('://') ) return file(name)
    return sheet.parent.resolve(name).normalize()
}

// Checks the whole samplesheet and reports every problem at once, before any task starts
def validateSamplesheet(sheet) {
    if( !sheet.exists() )
        error "Samplesheet not found: ${sheet}"

    def header = ['sample_id', 'sequencing_reads_r1', 'sequencing_reads_r2', 'simple_nucleotide_variation']
    def lines = sheet.readLines().collect { line -> line.replace('\uFEFF', '').trim() }
    if( !lines || lines[0].split(',', -1).collect { col -> col.trim() } != header )
        error "Samplesheet ${sheet}: the first line must be exactly '${header.join(',')}'"

    def errors = []
    def rows   = []
    def seen   = []

    lines.drop(1).eachWithIndex { line, i ->
        if( !line ) return
        def where = "line ${i + 2}"
        def cols  = line.split(',', -1).collect { col -> col.trim() }
        if( cols.size() != 4 || cols.any { col -> !col } ) {
            errors << "${where}: expected '${header.join(',')}', got '${line}'"
            return
        }
        def (id, r1, r2, variant)   = cols

        // Downstream steps name files with simpleName, which cuts at the first dot
        if( !(id ==~ /[A-Za-z0-9_-]+/) )
            errors << "${where}: sample_id '${id}' may only contain letters, digits, '_' and '-'"
        if( id in seen )
            errors << "${where}: sample_id '${id}' appears more than once"
        seen << id

        // Both reads must be .bam, or both .fastq[.gz] (.fastq with .fastq.gz is fine)
        def r1_type = fileType(r1)
        def r2_type = fileType(r2)
        if ( !(r1_type in ['bam', 'fastq']) || !(r2_type in ['bam', 'fastq']) )
            errors << "${where}: reads must be .bam or .fastq[.gz], got '${r1}' and '${r2}'"
        else if( r1_type != r2_type )
            errors << "${where}: cannot mix .bam and .fastq reads, got '${r1}' and '${r2}'"

        def variant_type = fileType(variant)
        if( !(variant_type in ['vcf', 'maf']) )
            errors << "${where}: unsupported extension '${variant}' (use .vcf[.gz] or .maf[.gz])"

        def paths = [r1, r2, variant].collect { name -> resolvePath(sheet, name) }
        paths.each { path ->
            if( !path.exists() )
                errors << "${where}: file not found: ${path}"
            else if( path.size() == 0 )
                errors << "${where}: file is empty: ${path}"
        }
        if( paths[0] == paths[1] )
            errors << "${where}: R1 and R2 are the same file: ${paths[0]}"
        
        rows << [id: id, reads_type: r1_type, r1: paths[0], r2: paths[1],
                 variant_type: variant_type, variant: paths[2]]
    }

    if( !rows && !errors )
        errors << "the samplesheet has no samples"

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
