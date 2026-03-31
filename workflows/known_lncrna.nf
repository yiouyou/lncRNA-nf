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
// include { MULTIQC          } from '../modules/nf-core/multiqc/main'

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

    emit:
    bam              = ch_bam
    quant            = QUANTIFY_SALMON.out.quant_results
    de_results       = DIFFERENTIAL_EXPR.out.results
    versions         = ch_versions
}
