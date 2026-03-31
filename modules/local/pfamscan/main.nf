process PFAMSCAN {
    tag "pfamscan"
    label 'process_medium'

    conda "bioconda::hmmer=3.4 bioconda::transdecoder=5.7.1"
    container "biocontainers/hmmer:3.4--h503e5bd_0"

    input:
    path fasta
    path pfam_db

    output:
    path "pfam_hits.tsv",       emit: hits
    path "pfam_excluded.txt",   emit: excluded_ids
    path "versions.yml",        emit: versions

    script:
    def evalue = params.pfam_evalue ?: 1e-5
    """
    # Translate to all 6 reading frames
    TransDecoder.LongOrfs -t $fasta --output_dir transdecoder_out || true

    # If TransDecoder found ORFs, scan them
    if [ -f transdecoder_out/longest_orfs.pep ]; then
        hmmscan \\
            --cpu $task.cpus \\
            --domtblout pfam_hits.raw \\
            -E $evalue \\
            $pfam_db \\
            transdecoder_out/longest_orfs.pep
    else
        # Direct 6-frame translation fallback
        esl-translate $fasta | \\
        hmmscan \\
            --cpu $task.cpus \\
            --domtblout pfam_hits.raw \\
            -E $evalue \\
            $pfam_db \\
            -
    fi

    # Parse: extract transcript IDs with Pfam hits
    grep -v '^#' pfam_hits.raw | awk '{print \$4}' | \\
        sed 's/\\..*//' | sort -u > pfam_excluded.txt

    # Standardized output
    echo -e "transcript_id\\tpfam_domain\\tevalue" > pfam_hits.tsv
    grep -v '^#' pfam_hits.raw | \\
        awk 'BEGIN{OFS="\\t"}{print \$4,\$1,\$13}' >> pfam_hits.tsv || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hmmer: \$(hmmscan -h | head -2 | tail -1 | sed 's/.*HMMER //' | sed 's/ .*//')
    END_VERSIONS
    """
}
