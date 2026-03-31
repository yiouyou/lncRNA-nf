process CPAT {
    tag "cpat"
    label 'process_medium'

    conda "bioconda::cpat=3.0.5"
    container "biocontainers/cpat:3.0.5--pyhdfd78af_0"

    input:
    path fasta
    path hexamer     // species-specific hexamer table (optional: null triggers default)
    path logit_model // species-specific logit model (optional)

    output:
    path "cpat_output.tsv", emit: results
    path "versions.yml",    emit: versions

    script:
    def hex_arg = hexamer.name.startsWith('NO_FILE') ? "-x /opt/cpat/dat/Human_Hexamer.tsv" : "-x $hexamer"
    def mod_arg = logit_model.name.startsWith('NO_FILE') ? "-d /opt/cpat/dat/Human_logitModel.RData" : "-d $logit_model"
    """
    cpat.py \\
        -g $fasta \\
        $hex_arg \\
        $mod_arg \\
        -o cpat_output \\
        2> cpat.log

    # Standardize output
    if [ -f cpat_output.ORF_prob.best.tsv ]; then
        cp cpat_output.ORF_prob.best.tsv cpat_output.tsv
    elif [ -f cpat_output.ORF_prob.tsv ]; then
        cp cpat_output.ORF_prob.tsv cpat_output.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cpat: \$(cpat.py --version 2>&1 | sed 's/cpat.py //')
    END_VERSIONS
    """
}
