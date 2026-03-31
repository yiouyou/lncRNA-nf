process VOTING {
    tag "voting"
    label 'process_single'

    conda "conda-forge::python>=3.11 conda-forge::pandas>=2.1 conda-forge::matplotlib>=3.8 conda-forge::upsetplot>=0.9"
    container "biocontainers/python:3.11"

    input:
    path cpat_results
    path cpc2_results
    path feelnc_results
    path lncfinder_results
    path plek_results
    path pfam_excluded

    output:
    path "voting_results.tsv",          emit: results
    path "confirmed_lncrna_ids.txt",    emit: lncrna_ids
    path "upset_plot.pdf",              emit: upset_plot
    path "voting_summary.tsv",          emit: summary
    path "versions.yml",                emit: versions

    script:
    def min_vote = params.min_vote ?: 3
    """
    voting_filter.py \\
        --cpat $cpat_results \\
        --cpc2 $cpc2_results \\
        --feelnc $feelnc_results \\
        --lncfinder $lncfinder_results \\
        --plek $plek_results \\
        --pfam_excluded $pfam_excluded \\
        --min_vote $min_vote \\
        --output voting_results.tsv \\
        --output_ids confirmed_lncrna_ids.txt \\
        --output_upset upset_plot.pdf \\
        --output_summary voting_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """
}
