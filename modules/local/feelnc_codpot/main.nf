process FEELNC_CODPOT {
    tag "feelnc_codpot"
    label 'process_medium'

    conda "bioconda::feelnc=0.2.1"
    container "biocontainers/feelnc:0.2.1--pl5321hdfd78af_0"

    input:
    path candidate_gtf
    path ref_gtf
    path genome

    output:
    path "feelnc_codpot/*.lncRNA.gtf",  emit: lncrna_gtf
    path "feelnc_codpot/*.mRNA.gtf",    emit: mrna_gtf
    path "feelnc_codpot_results.tsv",   emit: results
    path "versions.yml",                emit: versions

    script:
    """
    FEELnc_codpot.pl \\
        -i $candidate_gtf \\
        -a $ref_gtf \\
        -g $genome \\
        -o feelnc_codpot \\
        --mode=shuffle \\
        2> feelnc_codpot.log

    # Extract coding potential scores into standardized TSV
    if ls feelnc_codpot/*.lncRNA.gtf 1>/dev/null 2>&1; then
        echo -e "transcript_id\\tfeelnc_label" > feelnc_codpot_results.tsv
        grep 'transcript_id' feelnc_codpot/*.lncRNA.gtf | \\
            sed 's/.*transcript_id "\\([^"]*\\)".*/\\1\\tnoncoding/' >> feelnc_codpot_results.tsv
        grep 'transcript_id' feelnc_codpot/*.mRNA.gtf | \\
            sed 's/.*transcript_id "\\([^"]*\\)".*/\\1\\tcoding/' >> feelnc_codpot_results.tsv
    else
        echo -e "transcript_id\\tfeelnc_label" > feelnc_codpot_results.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        feelnc: \$(FEELnc_codpot.pl --version 2>&1 | head -1 || echo "0.2.1")
    END_VERSIONS
    """
}
