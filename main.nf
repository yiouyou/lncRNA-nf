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
    HELP MESSAGE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def helpMessage() {
    log.info """
    ============================================================
      lncrna-nf  v${workflow.manifest.version ?: '0.1.0'}
      Dual-track lncRNA analysis (known quantification + novel discovery)
    ============================================================

    Usage:
      nextflow run main.nf --mode <known|novel> --input samplesheet.csv \\
          --genome_fasta genome.fa --gtf annotation.gtf -profile <conda|docker|singularity>

    REQUIRED
      --mode                 Pipeline mode: 'known' or 'novel'
      --input                Samplesheet CSV (sample, fastq_1, fastq_2, condition, replicate)
      --genome_fasta         Reference genome FASTA
      --gtf                  Reference annotation GTF (or .gtf.gz)

    OUTPUT
      --outdir               Output directory                    [default: ./results]
      --publish_dir_mode     'copy' | 'symlink' | 'move'          [default: copy]

    ALIGNMENT (shared)
      --aligner              'star' or 'hisat2'                   [default: star]
      --star_index           Pre-built STAR index (optional)
      --hisat2_index         Pre-built HISAT2 index (optional)

    TRACK A — Known lncRNA quantification
      --transcript_fasta     Transcriptome FASTA for Salmon
      --salmon_index         Pre-built Salmon index (optional)
      --gencode              Set true for GENCODE GTF format     [default: false]
      --biotype_field        GTF field for biotype filtering     [default: gene_biotype]
      --lncrna_biotypes      Comma-separated lncRNA biotypes

    TRACK B — Novel lncRNA discovery
      --min_transcript_length     Minimum novel transcript length [default: 200]
      --min_exon_count            Minimum exon count              [default: 2]
      --class_codes               GffCompare class codes to keep  [default: u,i,o,x]

      Coding potential voting:
      --min_vote                  Min tools calling 'noncoding'   [default: 2]
      --skip_coding_potential     Skip all coding potential tools [default: false]
      --skip_feelnc               Skip FEELnc                     [default: false]
      --skip_lncfinder            Skip LncFinder                  [default: true]  (deprecated)

      CPAT models (one of these two routes):
        Route 1 — explicit files:
          --cpat_hexamer          Path to species hexamer table
          --cpat_model            Path to species logit model RData
          --cpat_cutoff           Path to species cutoff text file
        Route 2 — by species (auto-resolves files under cpat_models_dir):
          --cpat_species          human | mouse | fly | zebrafish | plant
          --cpat_models_dir       Where CPAT model files live
                                  [default: \${projectDir}/refs/cpat_models]

      FEELnc training caps:
      --feelnc_numtx              -n flag, e.g. '5000,5000'       [default: 5000,5000]
      --feelnc_spethres           --spethres, e.g. '0.98,0.98'    [default: 0.98,0.98]

      Pfam filtering:
      --pfam_db                   Path to Pfam-A.hmm(.gz). Index built automatically.
      --pfam_evalue               E-value threshold              [default: 1e-5]

    DESEQ2
      --deseq2_fdr            FDR threshold                       [default: 0.05]
      --deseq2_lfc            log2 fold-change threshold          [default: 1.0]

    REPORTING
      --multiqc_config        Custom MultiQC config YAML (optional)

    INFRASTRUCTURE
      --cache_dir             Conda/Singularity/Apptainer cache root [default: \${projectDir}/.cache]
      --max_memory            Max memory                          [default: 128.GB]
      --max_cpus              Max CPUs                            [default: 16]
      --max_time              Max wall time                       [default: 240.h]

    PROFILES (-profile)
      docker, singularity, conda          Container/env backend
      test_known, test_novel              Built-in CI test configs
      test_known_local, test_novel_local  Local test data configs

    See README.md and docs/RESOURCES.md for data preparation.
    ============================================================
    """.stripIndent()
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

    if (params.help) {
        helpMessage()
        return
    }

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
