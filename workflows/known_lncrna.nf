/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW: Track A — Known lncRNA Quantification (human/mouse)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Input:  FASTQ + GENCODE genome + GENCODE GTF
    Output: lncRNA expression matrix + DE results + visualizations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { FASTQ_QC_TRIM       } from '../subworkflows/local/fastq_qc_trim'
include { ALIGN_STAR          } from '../subworkflows/local/align_star'
include { QUANTIFY_SALMON     } from '../subworkflows/local/quantify_salmon'
include { DIFFERENTIAL_EXPR   } from '../subworkflows/local/differential_expr'
include { MULTIQC             } from '../modules/local/multiqc/main'

workflow KNOWN_LNCRNA {

    take:
    ch_reads    // channel: [ val(meta), [ reads ] ]
    ch_genome   // channel: /path/to/genome.fa
    ch_gtf      // channel: /path/to/annotation.gtf

    main:

    ch_versions = Channel.empty()

    //
    // SUBWORKFLOW: QC and trimming
    //
    FASTQ_QC_TRIM(ch_reads)
    ch_trimmed = FASTQ_QC_TRIM.out.reads
    ch_versions = ch_versions.mix(FASTQ_QC_TRIM.out.versions)

    //
    // SUBWORKFLOW: STAR alignment
    //
    ALIGN_STAR(ch_trimmed, ch_genome, ch_gtf)
    ch_bam = ALIGN_STAR.out.bam
    ch_versions = ch_versions.mix(ALIGN_STAR.out.versions)

    //
    // SUBWORKFLOW: Salmon quantification
    //
    QUANTIFY_SALMON(
        ALIGN_STAR.out.bam_transcript,
        ch_genome,
        ch_gtf
    )
    ch_versions = ch_versions.mix(QUANTIFY_SALMON.out.versions)

    //
    // SUBWORKFLOW: DESeq2 differential expression (lncRNA filtered)
    //
    DIFFERENTIAL_EXPR(
        QUANTIFY_SALMON.out.quant_results.map{ it[1] }.collect(),
        ch_gtf,
        'known'
    )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = Channel.empty()
    ch_multiqc_files = ch_multiqc_files
        .mix(FASTQ_QC_TRIM.out.json.collect{ it[1] })
        .mix(ALIGN_STAR.out.log_final.collect{ it[1] })
        .mix(QUANTIFY_SALMON.out.quant_results.collect{ it[1] })
        .collect()

    ch_multiqc_config = params.multiqc_config ?
        Channel.value(file(params.multiqc_config)) :
        Channel.value(file("${projectDir}/assets/NO_FILE_MULTIQC"))

    MULTIQC(ch_multiqc_files, ch_multiqc_config)

    emit:
    bam              = ch_bam
    quant            = QUANTIFY_SALMON.out.quant_results
    de_results       = DIFFERENTIAL_EXPR.out.results
    multiqc_report   = MULTIQC.out.report
    versions         = ch_versions
}
