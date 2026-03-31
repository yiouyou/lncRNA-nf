/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: HISAT2 index build + alignment (B-line optional)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process HISAT2_BUILD {
    tag "hisat2_index"
    label 'process_high'

    conda "bioconda::hisat2=2.2.1"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/hisat2:2.2.1--h87f3376_5' :
        'biocontainers/hisat2:2.2.1--h87f3376_5' }"

    input:
    path genome
    path gtf

    output:
    path "hisat2_index", emit: index
    path "versions.yml", emit: versions

    when:
    !params.hisat2_index

    script:
    """
    mkdir -p hisat2_index

    hisat2_extract_splice_sites.py $gtf > hisat2_index/splice_sites.tsv
    hisat2_extract_exons.py $gtf > hisat2_index/exons.tsv

    hisat2-build \\
        -p $task.cpus \\
        --ss hisat2_index/splice_sites.tsv \\
        --exon hisat2_index/exons.tsv \\
        $genome \\
        hisat2_index/genome

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hisat2: \$(hisat2 --version | head -1 | sed 's/.*version //')
    END_VERSIONS
    """
}

process HISAT2_ALIGN {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::hisat2=2.2.1 bioconda::samtools=1.19"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-a97e90b3b802d21a8f7f4590544b3cabe1f4f348:1819cc1f52a2f754a1286c794e0df35e8ebb01df-0' :
        'biocontainers/mulled-v2-a97e90b3b802d21a8f7f4590544b3cabe1f4f348:1819cc1f52a2f754a1286c794e0df35e8ebb01df-0' }"

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("*.sorted.bam"),     emit: bam
    tuple val(meta), path("*.hisat2.summary"),  emit: summary
    path "versions.yml",                        emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    def reads_cmd = meta.single_end ?
        "-U ${reads[0]}" :
        "-1 ${reads[0]} -2 ${reads[1]}"
    """
    hisat2 \\
        -x ${index}/genome \\
        $reads_cmd \\
        --new-summary \\
        --summary-file ${prefix}.hisat2.summary \\
        --threads $task.cpus \\
        $args \\
        | samtools sort -@ $task.cpus -o ${prefix}.sorted.bam -

    samtools index ${prefix}.sorted.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hisat2: \$(hisat2 --version | head -1 | sed 's/.*version //')
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """
}

workflow ALIGN_HISAT2 {

    take:
    ch_reads   // channel: [ val(meta), [ reads ] ]
    ch_genome  // channel: /path/to/genome.fa
    ch_gtf     // channel: /path/to/annotation.gtf

    main:

    ch_versions = Channel.empty()

    // Build index if not provided
    if (params.hisat2_index) {
        ch_index = Channel.value(file(params.hisat2_index))
    } else {
        HISAT2_BUILD(ch_genome, ch_gtf)
        ch_index = HISAT2_BUILD.out.index
        ch_versions = ch_versions.mix(HISAT2_BUILD.out.versions)
    }

    // Align
    HISAT2_ALIGN(ch_reads, ch_index)
    ch_versions = ch_versions.mix(HISAT2_ALIGN.out.versions.first())

    emit:
    bam      = HISAT2_ALIGN.out.bam
    summary  = HISAT2_ALIGN.out.summary
    versions = ch_versions
}
