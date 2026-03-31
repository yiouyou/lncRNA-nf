/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: Differential expression with DESeq2
    Shared by both A-line (known) and B-line (novel)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process TXIMPORT {
    tag "tximport"
    label 'process_medium'

    conda "${projectDir}/envs/r_analysis.yml"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/bioconductor-tximport:1.30.0--r43hdfd78af_0' :
        'biocontainers/bioconductor-tximport:1.30.0--r43hdfd78af_0' }"

    input:
    path salmon_dirs
    path gtf

    output:
    path "gene_counts.rds",           emit: counts
    path "lncrna_counts_matrix.tsv",  emit: lncrna_matrix
    path "versions.yml",              emit: versions

    script:
    def biotype_field = params.biotype_field ?: 'gene_biotype'
    def lncrna_biotypes = params.lncrna_biotypes ?: 'lncRNA'
    """
    extract_lncrna_counts.R \\
        --salmon_dirs "${salmon_dirs}" \\
        --gtf $gtf \\
        --biotype_field "$biotype_field" \\
        --lncrna_biotypes "$lncrna_biotypes" \\
        --output_counts gene_counts.rds \\
        --output_matrix lncrna_counts_matrix.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(R --version | head -1 | sed 's/R version //' | sed 's/ .*//')
        bioconductor-tximport: \$(Rscript -e 'cat(as.character(packageVersion("tximport")))')
    END_VERSIONS
    """
}

process FEATURECOUNTS_NOVEL {
    tag "featurecounts"
    label 'process_medium'

    conda "bioconda::subread=2.0.6"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/subread:2.0.6--he4a0461_0' :
        'biocontainers/subread:2.0.6--he4a0461_0' }"

    input:
    path bams
    path gtf

    output:
    path "gene_counts.txt",          emit: counts
    path "gene_counts.txt.summary",  emit: summary
    path "versions.yml",             emit: versions

    script:
    def args = task.ext.args ?: '-p --countReadPairs -B -C -s 2'
    """
    featureCounts \\
        -a $gtf \\
        -o gene_counts.txt \\
        -T $task.cpus \\
        $args \\
        ${bams}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        subread: \$(featureCounts -v 2>&1 | sed 's/featureCounts v//')
    END_VERSIONS
    """
}

process DESEQ2 {
    tag "deseq2"
    label 'process_medium'

    conda "${projectDir}/envs/r_analysis.yml"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/bioconductor-deseq2:1.42.0--r43hf17093f_1' :
        'biocontainers/bioconductor-deseq2:1.42.0--r43hf17093f_1' }"

    input:
    path counts
    path samplesheet
    val mode

    output:
    path "deseq2_results.tsv",              emit: results
    path "deseq2_volcano_plot.pdf",         emit: volcano
    path "deseq2_heatmap.pdf",              emit: heatmap
    path "deseq2_pca_plot.pdf",             emit: pca
    path "deseq2_normalized_counts.tsv",    emit: norm_counts
    path "versions.yml",                    emit: versions

    script:
    """
    run_deseq2.R \\
        --counts $counts \\
        --samplesheet $samplesheet \\
        --mode $mode \\
        --fdr ${params.deseq2_fdr} \\
        --lfc ${params.deseq2_lfc} \\
        --output_prefix deseq2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioconductor-deseq2: \$(Rscript -e 'cat(as.character(packageVersion("DESeq2")))')
    END_VERSIONS
    """
}

workflow DIFFERENTIAL_EXPR {

    take:
    ch_quant_input  // A-line: collected salmon dirs; B-line: collected BAM files
    ch_gtf          // channel: GTF annotation
    val_mode        // 'known' or 'novel'

    main:

    ch_versions = Channel.empty()

    if (val_mode == 'known') {
        // A-line: Salmon → tximport → DESeq2
        TXIMPORT(ch_quant_input, ch_gtf)
        ch_counts = TXIMPORT.out.counts
        ch_versions = ch_versions.mix(TXIMPORT.out.versions)
    } else {
        // B-line: BAM → featureCounts → DESeq2
        FEATURECOUNTS_NOVEL(ch_quant_input, ch_gtf)
        ch_counts = FEATURECOUNTS_NOVEL.out.counts
        ch_versions = ch_versions.mix(FEATURECOUNTS_NOVEL.out.versions)
    }

    ch_samplesheet = Channel.value(file(params.input))
    DESEQ2(ch_counts, ch_samplesheet, val_mode)
    ch_versions = ch_versions.mix(DESEQ2.out.versions)

    emit:
    results    = DESEQ2.out.results
    volcano    = DESEQ2.out.volcano
    heatmap    = DESEQ2.out.heatmap
    versions   = ch_versions
}
