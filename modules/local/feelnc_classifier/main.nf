process FEELNC_CLASSIFIER {
    tag "feelnc_classifier"
    label 'process_low'

    conda "bioconda::feelnc=0.2.1"
    container "biocontainers/feelnc:0.2.1--pl5321hdfd78af_0"

    input:
    path lncrna_gtf
    path ref_gtf

    output:
    path "lncrna_classified.tsv",  emit: classification
    path "versions.yml",           emit: versions

    script:
    """
    FEELnc_classifier.pl \\
        -i $lncrna_gtf \\
        -a $ref_gtf \\
        > lncrna_classified.tsv \\
        2> feelnc_classifier.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        feelnc: \$(FEELnc_classifier.pl --version 2>&1 | head -1 || echo "0.2.1")
    END_VERSIONS
    """
}
