process CPAT {
    tag "cpat"
    label 'process_medium'

    conda "bioconda::cpat=3.0.5"
    container "biocontainers/cpat:3.0.5--pyhdfd78af_0"

    input:
    path fasta
    path hexamer     // species-specific hexamer table; NO_FILE placeholder fails loud
    path logit_model // species-specific logit model; NO_FILE placeholder fails loud

    output:
    path "cpat_output.tsv", emit: results
    path "versions.yml",    emit: versions

    script:
    """
    # CPAT requires species-specific hexamer + logit model. The bioconda
    # package does NOT bundle these; the biocontainers image does NOT bundle
    # them reliably either. Fail loud and direct the user to download_references.py.
    if [[ "${hexamer.name}" == NO_FILE* || "${logit_model.name}" == NO_FILE* ]]; then
        cat >&2 <<'EOF'
ERROR: CPAT was invoked without species-specific model files.

Choose one of:
  1. Pass explicit paths:
       --cpat_hexamer <Hexamer.tsv> --cpat_model <logitModel.RData>
  2. Pre-download models, then set --cpat_species:
       python bin/download_references.py --target cpat_models   (or plant_models)
       nextflow run main.nf ... --cpat_species human  (mouse | fly | zebrafish | plant)
  3. Skip the entire coding-potential block during testing:
       --skip_coding_potential true

See docs/RESOURCES.md for details.
EOF
        exit 1
    fi

    cpat.py \\
        -g ${fasta} \\
        -x ${hexamer} \\
        -d ${logit_model} \\
        -o cpat_output \\
        2> cpat.log

    # CPAT v3 emits .ORF_prob.best.tsv; older builds emit .ORF_prob.tsv
    if [ -f cpat_output.ORF_prob.best.tsv ]; then
        cp cpat_output.ORF_prob.best.tsv cpat_output.tsv
    elif [ -f cpat_output.ORF_prob.tsv ]; then
        cp cpat_output.ORF_prob.tsv cpat_output.tsv
    else
        echo "ERROR: CPAT produced no ORF probability output. See cpat.log." >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cpat: \$(cpat.py --version 2>&1 | sed 's/cpat.py //')
    END_VERSIONS
    """
}
