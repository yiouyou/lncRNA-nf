/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: STAR genome index generation + alignment
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process STAR_GENOMEGENERATE {
    tag "star_index"
    label 'process_high'

    conda "bioconda::star=2.7.11b"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/star:2.7.11b--h43eeafb_0' :
        'biocontainers/star:2.7.11b--h43eeafb_0' }"

    input:
    path genome
    path gtf

    output:
    path "star_index",   emit: index
    path "versions.yml", emit: versions

    when:
    !params.star_index

    script:
    def avail_mem = task.memory ? "--limitGenomeGenerateRAM ${task.memory.toBytes()}" : ''
    """
    mkdir -p star_index
    STAR \\
        --runMode genomeGenerate \\
        --genomeDir star_index \\
        --genomeFastaFiles $genome \\
        --sjdbGTFfile $gtf \\
        --runThreadN $task.cpus \\
        $avail_mem

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$(STAR --version | sed -e 's/STAR_//')
    END_VERSIONS
    """
}

process STAR_ALIGN {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::star=2.7.11b bioconda::samtools=1.19"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-1fa26d1ce03c295fe2fdcf85831a92fbcbd7e8c2:af1ea68871a7bcd7b5e3e3b1cd9d12fe3a9cf943-0' :
        'biocontainers/mulled-v2-1fa26d1ce03c295fe2fdcf85831a92fbcbd7e8c2:af1ea68871a7bcd7b5e3e3b1cd9d12fe3a9cf943-0' }"

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("*.Aligned.sortedByCoord.out.bam"), emit: bam
    tuple val(meta), path("*.toTranscriptome.out.bam"),       emit: bam_transcript
    tuple val(meta), path("*Log.final.out"),                  emit: log_final
    path "versions.yml",                                      emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    def reads_cmd = meta.single_end ? "${reads[0]}" : "${reads[0]} ${reads[1]}"
    """
    STAR \\
        --genomeDir $index \\
        --readFilesIn $reads_cmd \\
        --readFilesCommand zcat \\
        --runThreadN $task.cpus \\
        --outFileNamePrefix ${prefix}. \\
        $args

    samtools index ${prefix}.Aligned.sortedByCoord.out.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$(STAR --version | sed -e 's/STAR_//')
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """
}

workflow ALIGN_STAR {

    take:
    ch_reads   // channel: [ val(meta), [ reads ] ]
    ch_genome  // channel: /path/to/genome.fa
    ch_gtf     // channel: /path/to/annotation.gtf

    main:

    ch_versions = Channel.empty()

    // Build index if not provided
    if (params.star_index) {
        ch_index = Channel.value(file(params.star_index))
    } else {
        STAR_GENOMEGENERATE(ch_genome, ch_gtf)
        ch_index = STAR_GENOMEGENERATE.out.index
        ch_versions = ch_versions.mix(STAR_GENOMEGENERATE.out.versions)
    }

    // Align
    STAR_ALIGN(ch_reads, ch_index)
    ch_versions = ch_versions.mix(STAR_ALIGN.out.versions.first())

    emit:
    bam            = STAR_ALIGN.out.bam
    bam_transcript = STAR_ALIGN.out.bam_transcript
    log_final      = STAR_ALIGN.out.log_final
    versions       = ch_versions
}
