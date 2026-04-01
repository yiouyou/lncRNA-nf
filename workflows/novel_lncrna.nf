/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW: Track B — Novel lncRNA Discovery (agricultural/non-model organisms)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Input:  FASTQ + reference genome + GTF annotation
    Output: Novel lncRNA FASTA/GTF + classification + DE results
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { FASTQ_QC_TRIM            } from '../subworkflows/local/fastq_qc_trim'
include { ALIGN_STAR               } from '../subworkflows/local/align_star'
include { ALIGN_HISAT2             } from '../subworkflows/local/align_hisat2'
include { ASSEMBLY_STRINGTIE       } from '../subworkflows/local/assembly_stringtie'
include { CODING_POTENTIAL         } from '../subworkflows/local/coding_potential'
include { LNCRNA_FILTER_CLASSIFY   } from '../subworkflows/local/lncrna_filter_classify'
include { DIFFERENTIAL_EXPR        } from '../subworkflows/local/differential_expr'
include { MULTIQC                  } from '../modules/local/multiqc/main'

workflow NOVEL_LNCRNA {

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
    // SUBWORKFLOW: Alignment (STAR or HISAT2)
    //
    ch_align_logs = Channel.empty()
    if (params.aligner == 'star') {
        ALIGN_STAR(ch_trimmed, ch_genome, ch_gtf)
        ch_bam = ALIGN_STAR.out.bam
        ch_align_logs = ALIGN_STAR.out.log_final.collect{ it[1] }
        ch_versions = ch_versions.mix(ALIGN_STAR.out.versions)
    } else {
        ALIGN_HISAT2(ch_trimmed, ch_genome, ch_gtf)
        ch_bam = ALIGN_HISAT2.out.bam
        ch_align_logs = ALIGN_HISAT2.out.summary.collect{ it[1] }
        ch_versions = ch_versions.mix(ALIGN_HISAT2.out.versions)
    }

    //
    // SUBWORKFLOW: Transcript assembly + GffCompare + novel filtering
    //
    ASSEMBLY_STRINGTIE(ch_bam, ch_gtf)
    ch_versions = ch_versions.mix(ASSEMBLY_STRINGTIE.out.versions)

    //
    // SUBWORKFLOW: Coding potential assessment (5 tools parallel + voting + Pfam)
    //   Skippable for testing or when tools are unavailable via conda
    //
    if (!params.skip_coding_potential) {
        CODING_POTENTIAL(
            ASSEMBLY_STRINGTIE.out.novel_fasta,
            ASSEMBLY_STRINGTIE.out.novel_gtf,
            ch_genome,
            ch_gtf
        )
        ch_versions = ch_versions.mix(CODING_POTENTIAL.out.versions)
        ch_confirmed_fasta = CODING_POTENTIAL.out.confirmed_lncrna_fasta
        ch_confirmed_gtf   = CODING_POTENTIAL.out.confirmed_lncrna_gtf
    } else {
        // Skip coding potential: treat all novel candidates as confirmed
        ch_confirmed_fasta = ASSEMBLY_STRINGTIE.out.novel_fasta
        ch_confirmed_gtf   = ASSEMBLY_STRINGTIE.out.novel_gtf
    }

    //
    // SUBWORKFLOW: lncRNA filtering and FEELnc classification
    //
    LNCRNA_FILTER_CLASSIFY(
        ch_confirmed_gtf,
        ch_confirmed_fasta,
        ch_gtf
    )
    ch_versions = ch_versions.mix(LNCRNA_FILTER_CLASSIFY.out.versions)

    //
    // SUBWORKFLOW: Quantification + DESeq2
    //
    DIFFERENTIAL_EXPR(
        ch_bam.collect{ it[1] },
        LNCRNA_FILTER_CLASSIFY.out.final_gtf,
        'novel'
    )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = Channel.empty()
    ch_multiqc_files = ch_multiqc_files
        .mix(FASTQ_QC_TRIM.out.json.collect{ it[1] })
        .mix(ch_align_logs)
        .collect()

    ch_multiqc_config = params.multiqc_config ?
        Channel.value(file(params.multiqc_config)) :
        Channel.value(file("${projectDir}/assets/NO_FILE_MULTIQC"))

    MULTIQC(ch_multiqc_files, ch_multiqc_config)

    emit:
    lncrna_fasta     = ch_confirmed_fasta
    lncrna_gtf       = LNCRNA_FILTER_CLASSIFY.out.final_gtf
    classification   = LNCRNA_FILTER_CLASSIFY.out.classification
    de_results       = DIFFERENTIAL_EXPR.out.results
    multiqc_report   = MULTIQC.out.report
    versions         = ch_versions
}
