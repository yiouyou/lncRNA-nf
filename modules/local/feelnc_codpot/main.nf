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
    path "feelnc_codpot/codpot.lncRNA.gtf",  emit: lncrna_gtf
    path "feelnc_codpot/codpot.mRNA.gtf",    emit: mrna_gtf
    path "feelnc_codpot_results.tsv",        emit: results
    path "feelnc_codpot.log",                emit: log
    path "versions.yml",                     emit: versions

    script:
    def numtx    = params.feelnc_numtx    ?: '5000,5000'
    def spethres = params.feelnc_spethres ?: '0.98,0.98'
    """
    # FEELnc_codpot.pl semantics: -o is filename PREFIX, --outdir is directory.
    # Without -n (numtx) it trains on the full ref annotation (>3h on plant-scale GTFs).
    FEELnc_codpot.pl \\
        -i ${candidate_gtf} \\
        -a ${ref_gtf} \\
        -g ${genome} \\
        --mode=shuffle \\
        --numtx=${numtx} \\
        --proc=${task.cpus} \\
        --spethres=${spethres} \\
        --outdir=feelnc_codpot \\
        --outname=codpot \\
        2> feelnc_codpot.log

    if [ ! -f feelnc_codpot/codpot.lncRNA.gtf ]; then
        echo "ERROR: FEELnc_codpot.pl produced no lncRNA GTF. See feelnc_codpot.log." >&2
        exit 1
    fi

    # Standardized TSV: transcript_id <tab> feelnc_label
    {
        printf "transcript_id\\tfeelnc_label\\n"
        grep -h 'transcript_id' feelnc_codpot/codpot.lncRNA.gtf \\
            | sed -n 's/.*transcript_id "\\([^"]*\\)".*/\\1\\tnoncoding/p' \\
            | sort -u
        grep -h 'transcript_id' feelnc_codpot/codpot.mRNA.gtf \\
            | sed -n 's/.*transcript_id "\\([^"]*\\)".*/\\1\\tcoding/p' \\
            | sort -u
    } > feelnc_codpot_results.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        feelnc: \$(FEELnc_codpot.pl --version 2>&1 | head -1 || echo "0.2.1")
    END_VERSIONS
    """
}
