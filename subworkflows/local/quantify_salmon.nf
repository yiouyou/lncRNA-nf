/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: Salmon quantification (A-line)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process SALMON_INDEX {
    tag "salmon_index"
    label 'process_medium'

    conda "bioconda::salmon=1.10.3 bioconda::gffread=0.12.7"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/salmon:1.10.3--h6dccd9a_1' :
        'biocontainers/salmon:1.10.3--h6dccd9a_1' }"
    // NOTE: Docker image may lack gffread. Use -profile conda, or provide --transcript_fasta to skip gffread.

    input:
    path genome
    path gtf
    path transcript_fasta  // optional: pre-extracted transcriptome FASTA

    output:
    path "salmon_index",  emit: index
    path "transcripts.fa", emit: transcripts
    path "versions.yml",  emit: versions

    when:
    !params.salmon_index

    script:
    def gencode_flag = params.gencode ? '--gencode' : ''
    def use_prebuilt = transcript_fasta.name != 'NO_FILE'
    """
    # Get transcriptome FASTA
    if [ "${use_prebuilt}" = "true" ]; then
        cp $transcript_fasta transcripts.fa
    else
        gffread -w transcripts.fa -g $genome $gtf
    fi

    # Build decoy-aware index
    grep '^>' $genome | cut -d ' ' -f1 | sed 's/>//' > decoys.txt
    cat transcripts.fa $genome > gentrome.fa

    salmon index \\
        -t gentrome.fa \\
        -d decoys.txt \\
        -i salmon_index \\
        -p $task.cpus \\
        $gencode_flag

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        salmon: \$(salmon --version | sed 's/salmon //')
    END_VERSIONS
    """
}

process SALMON_QUANT {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::salmon=1.10.3"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/salmon:1.10.3--h6dccd9a_1' :
        'biocontainers/salmon:1.10.3--h6dccd9a_1' }"

    input:
    tuple val(meta), path(bam)
    path transcripts

    output:
    tuple val(meta), path("${meta.id}_salmon"), emit: results
    path "versions.yml",                        emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    salmon quant \\
        -t $transcripts \\
        -l A \\
        -a $bam \\
        -o ${meta.id}_salmon \\
        -p $task.cpus \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        salmon: \$(salmon --version | sed 's/salmon //')
    END_VERSIONS
    """
}

workflow QUANTIFY_SALMON {

    take:
    ch_bam_transcript  // channel: [ val(meta), bam ]
    ch_genome          // channel: /path/to/genome.fa
    ch_gtf             // channel: /path/to/annotation.gtf

    main:

    ch_versions = Channel.empty()

    // Resolve optional transcript FASTA
    ch_transcript_fasta = params.transcript_fasta ?
        Channel.value(file(params.transcript_fasta)) :
        Channel.value(file("${projectDir}/assets/NO_FILE"))

    // Build Salmon index (also emits transcripts.fa for alignment-based quant)
    if (params.salmon_index) {
        ch_index       = Channel.value(file(params.salmon_index))
        ch_transcripts = params.transcript_fasta ?
            Channel.value(file(params.transcript_fasta)) :
            Channel.value(file("${projectDir}/assets/NO_FILE"))
    } else {
        SALMON_INDEX(ch_genome, ch_gtf, ch_transcript_fasta)
        ch_index       = SALMON_INDEX.out.index
        ch_transcripts = SALMON_INDEX.out.transcripts
        ch_versions    = ch_versions.mix(SALMON_INDEX.out.versions)
    }

    // Quantify (alignment-based: -t transcripts.fa -a bam)
    SALMON_QUANT(ch_bam_transcript, ch_transcripts)
    ch_versions = ch_versions.mix(SALMON_QUANT.out.versions.first())

    emit:
    quant_results = SALMON_QUANT.out.results
    versions      = ch_versions
}
