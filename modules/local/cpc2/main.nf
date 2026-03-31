process CPC2 {
    tag "cpc2"
    label 'process_medium'

    conda "bioconda::cpc2=1.0.1"
    container "biocontainers/cpc2:1.0.1--pyhdfd78af_0"

    input:
    path fasta

    output:
    path "cpc2_output.txt", emit: results
    path "versions.yml",    emit: versions

    script:
    """
    CPC2.py \\
        -i $fasta \\
        -o cpc2_output

    # CPC2 may produce cpc2_output.txt or cpc2_output.result.txt depending on version
    if [ ! -f cpc2_output.txt ]; then
        # Find the actual output and rename
        find . -name 'cpc2_output*' -not -name 'versions.yml' | head -1 | xargs -I{} cp {} cpc2_output.txt
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cpc2: "1.0.1"
    END_VERSIONS
    """
}
