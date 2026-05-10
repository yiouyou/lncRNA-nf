process PFAM_PREPARE {
    tag "pfam_prepare"
    label 'process_low'

    conda "bioconda::hmmer=3.4"
    container "biocontainers/hmmer:3.4--h503e5bd_0"

    input:
    path pfam_db   // Pfam-A.hmm or Pfam-A.hmm.gz (file)

    output:
    path "pfam_db_indexed",  emit: db_dir
    path "versions.yml",     emit: versions

    script:
    """
    mkdir -p pfam_db_indexed

    # Decompress if needed; else copy/link the HMM into the output dir
    if [[ "${pfam_db}" == *.gz ]]; then
        gunzip -c ${pfam_db} > pfam_db_indexed/Pfam-A.hmm
    else
        # `cp` is safer than symlink across exec backends (docker/singularity)
        cp ${pfam_db} pfam_db_indexed/Pfam-A.hmm
    fi

    # hmmpress fails if the index files already exist; clean first to keep idempotent.
    rm -f pfam_db_indexed/Pfam-A.hmm.h3{m,i,f,p}
    hmmpress pfam_db_indexed/Pfam-A.hmm

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hmmer: \$(hmmpress -h 2>&1 | head -2 | tail -1 | sed 's/.*HMMER //' | sed 's/ .*//')
    END_VERSIONS
    """
}
