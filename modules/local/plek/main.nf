process PLEK {
    tag "plek"
    label 'process_medium'

    conda "bioconda::plek=1.2"
    container "biocontainers/plek:1.2--h9ee0642_4"

    input:
    path fasta

    output:
    path "plek_results.tsv", emit: results
    path "versions.yml",     emit: versions

    script:
    """
    PLEK.py \\
        -fasta $fasta \\
        -out plek_raw_output.txt \\
        -thread $task.cpus

    # Convert PLEK output to standardized TSV
    echo -e "transcript_id\\tplek_score\\tplek_label" > plek_results.tsv
    paste <(grep '^>' $fasta | sed 's/^>//' | cut -d' ' -f1) \\
          <(awk '{print \$1"\\t"\$2}' plek_raw_output.txt) >> plek_results.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plek: "1.2"
    END_VERSIONS
    """
}
