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
    # PLEK.py exits with a non-zero code on success on some builds (last line of script
    # returns the prediction count, not 0). `|| true` keeps Nextflow from aborting; we
    # then explicitly check for the output file to detect real failures.
    PLEK.py \\
        -fasta ${fasta} \\
        -out plek_raw_output.txt \\
        -thread ${task.cpus} || true

    if [ ! -s plek_raw_output.txt ]; then
        echo "ERROR: PLEK produced no output. Check input FASTA." >&2
        exit 1
    fi

    # PLEK raw format: <label> <score> <transcript_id with leading '>'>
    # Standardize to: transcript_id <tab> plek_score <tab> plek_label
    awk 'BEGIN{OFS="\\t"; print "transcript_id","plek_score","plek_label"}
         {
            label=\$1; score=\$2; id=\$3;
            sub(/^>/, "", id);
            split(id, a, " "); id=a[1];
            print id, score, label
         }' plek_raw_output.txt > plek_results.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plek: "1.2"
    END_VERSIONS
    """
}
