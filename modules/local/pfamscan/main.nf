process PFAMSCAN {
    tag "pfamscan"
    label 'process_medium'

    conda "bioconda::hmmer=3.4 bioconda::transdecoder=5.7.1"
    container "biocontainers/hmmer:3.4--h503e5bd_0"

    input:
    path fasta
    path pfam_db_dir   // directory containing Pfam-A.hmm + .h3{m,i,f,p} pressed index

    output:
    path "pfam_hits.tsv",       emit: hits
    path "pfam_excluded.txt",   emit: excluded_ids
    path "versions.yml",        emit: versions

    script:
    def evalue = params.pfam_evalue ?: 1e-5
    """
    # TransDecoder.LongOrfs hard-fails when the output directory already exists.
    # In a Nextflow work dir this can happen on resume / retry, so we use a unique
    # name and pre-clean it. Some upstream TransDecoder builds also write extra
    # state files into the CWD root that conflict with the --output_dir flag;
    # running with a unique TD_OUT and ignoring its non-zero exit lets us proceed
    # if the .pep file landed.
    TD_OUT="td_out_\$\$"
    rm -rf "\$TD_OUT"

    TransDecoder.LongOrfs \\
        -t ${fasta} \\
        --output_dir "\$TD_OUT" || true

    # Locate the predicted ORFs file regardless of TransDecoder layout quirks
    PEP=""
    if [ -f "\$TD_OUT/longest_orfs.pep" ]; then
        PEP="\$TD_OUT/longest_orfs.pep"
    elif [ -f "${fasta}.transdecoder_dir/longest_orfs.pep" ]; then
        PEP="${fasta}.transdecoder_dir/longest_orfs.pep"
    fi

    # Locate the pressed Pfam HMM index
    HMM=""
    if [ -f "${pfam_db_dir}/Pfam-A.hmm" ]; then
        HMM="${pfam_db_dir}/Pfam-A.hmm"
    else
        HMM=\$(ls ${pfam_db_dir}/*.hmm 2>/dev/null | head -1)
    fi

    if [ -z "\$HMM" ]; then
        echo "ERROR: no .hmm file found in ${pfam_db_dir}" >&2
        exit 1
    fi

    if [ -n "\$PEP" ] && [ -s "\$PEP" ]; then
        hmmscan \\
            --cpu ${task.cpus} \\
            --domtblout pfam_hits.raw \\
            -E ${evalue} \\
            "\$HMM" \\
            "\$PEP"
    else
        # 6-frame translation fallback when TransDecoder produces no ORFs
        esl-translate ${fasta} | \\
            hmmscan \\
                --cpu ${task.cpus} \\
                --domtblout pfam_hits.raw \\
                -E ${evalue} \\
                "\$HMM" \\
                -
    fi

    # Touch in case hmmscan produced an empty domtblout
    touch pfam_hits.raw

    # Extract transcript IDs with Pfam hits (strip TransDecoder ORF suffix .pNN)
    grep -v '^#' pfam_hits.raw 2>/dev/null \\
        | awk '{print \$4}' \\
        | sed 's/\\.p[0-9]*\$//' \\
        | sort -u > pfam_excluded.txt
    touch pfam_excluded.txt

    # Standardized hits TSV
    {
        printf "transcript_id\\tpfam_domain\\tevalue\\n"
        grep -v '^#' pfam_hits.raw 2>/dev/null \\
            | awk 'BEGIN{OFS="\\t"}{print \$4,\$1,\$13}'
    } > pfam_hits.tsv

    # Cleanup TransDecoder scratch (keeps work dir tidy on resume)
    rm -rf "\$TD_OUT" pipeliner.* "${fasta}.transdecoder_dir" "${fasta}.transdecoder_dir.__checkpoints_longorfs" 2>/dev/null || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hmmer: \$(hmmscan -h | head -2 | tail -1 | sed 's/.*HMMER //' | sed 's/ .*//')
    END_VERSIONS
    """
}
