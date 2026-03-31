#!/usr/bin/env nextflow

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    lncrna-nf: Dual-track lncRNA Analysis Pipeline
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Track A (known):  Known lncRNA quantification for human/mouse
    Track B (novel):  Novel lncRNA discovery for agricultural/non-model organisms
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.dsl = 2

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { KNOWN_LNCRNA } from './workflows/known_lncrna'
include { NOVEL_LNCRNA } from './workflows/novel_lncrna'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    UTILITY PROCESSES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process GUNZIP_GTF {
    tag "${gtf_gz.name}"

    input:
    path gtf_gz

    output:
    path "*.gtf", emit: gtf

    script:
    """
    gunzip -c ${gtf_gz} \
        | awk 'BEGIN{OFS="\\t"} /transcript_id ""/ {
            if(\$3=="gene") { gsub(/ *transcript_id "";?/, ""); print; next }
            else next
          } {print}' \
        > ${gtf_gz.baseName}
    """
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VALIDATE PARAMETERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def validateParams() {
    assert params.mode in ['known', 'novel'] :
        "ERROR: --mode must be 'known' or 'novel', got '${params.mode}'"

    assert params.input :
        "ERROR: --input samplesheet is required"

    assert params.genome_fasta :
        "ERROR: --genome_fasta is required"

    assert params.gtf :
        "ERROR: --gtf annotation file is required"

    if (params.mode == 'known') {
        log.info """
        =============================================
        lncrna-nf  |  Track A: Known lncRNA Quant
        =============================================
        input     : ${params.input}
        genome    : ${params.genome_fasta}
        gtf       : ${params.gtf}
        outdir    : ${params.outdir}
        aligner   : ${params.aligner}
        =============================================
        """.stripIndent()
    } else {
        log.info """
        =============================================
        lncrna-nf  |  Track B: Novel lncRNA Discovery
        =============================================
        input     : ${params.input}
        genome    : ${params.genome_fasta}
        gtf       : ${params.gtf}
        outdir    : ${params.outdir}
        aligner   : ${params.aligner}
        min_vote  : ${params.min_vote}
        =============================================
        """.stripIndent()
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PARSE SAMPLESHEET
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def parseSamplesheet(samplesheet) {
    Channel
        .fromPath(samplesheet)
        .splitCsv(header: true)
        .map { row ->
            def has_r2 = row.fastq_2 && row.fastq_2.trim()
            def meta = [id: row.sample, single_end: !has_r2]
            if (row.condition && row.condition.trim()) meta.condition = row.condition.trim()
            if (row.replicate && row.replicate.trim()) meta.replicate = row.replicate.trim()
            def reads = has_r2 ?
                [file(row.fastq_1), file(row.fastq_2)] :
                [file(row.fastq_1)]
            [meta, reads]
        }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    validateParams()

    ch_reads = parseSamplesheet(params.input)

    ch_genome = Channel.value(file(params.genome_fasta))

    // Decompress GTF once if gzipped; all downstream processes receive plain .gtf
    ch_gtf_raw = Channel.value(file(params.gtf))
    ch_gtf = params.gtf.endsWith('.gz')
        ? GUNZIP_GTF(ch_gtf_raw).gtf
        : ch_gtf_raw

    if (params.mode == 'known') {
        KNOWN_LNCRNA(ch_reads, ch_genome, ch_gtf)
    } else {
        NOVEL_LNCRNA(ch_reads, ch_genome, ch_gtf)
    }
}
