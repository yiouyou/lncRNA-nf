process MULTIQC {
    tag "multiqc"
    label 'process_single'

    conda "bioconda::multiqc=1.25.2"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/multiqc:1.25.2--pyhdfd78af_0' :
        'biocontainers/multiqc:1.25.2--pyhdfd78af_0' }"

    input:
    path('*')           // collected QC files (fastp, STAR, salmon, featurecounts, etc.)
    path(multiqc_config) // optional custom config

    output:
    path "multiqc_report.html",      emit: report
    path "multiqc_report_data",      emit: data
    path "versions.yml",             emit: versions

    script:
    def config_arg = multiqc_config.name != 'NO_FILE_MULTIQC' ? "--config $multiqc_config" : ''
    """
    multiqc . \\
        --force \\
        $config_arg \\
        --filename multiqc_report

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$(multiqc --version | sed 's/.*version //')
    END_VERSIONS
    """
}
