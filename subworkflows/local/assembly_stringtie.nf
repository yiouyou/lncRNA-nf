/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: StringTie assembly + merge + GffCompare + novel filtering
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process STRINGTIE_ASSEMBLE {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::stringtie=2.2.3"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/stringtie:2.2.3--h43eeafb_0' :
        'biocontainers/stringtie:2.2.3--h43eeafb_0' }"

    input:
    tuple val(meta), path(bam)
    path gtf

    output:
    tuple val(meta), path("${meta.id}.stringtie.gtf"), emit: gtf
    path "versions.yml",                                emit: versions

    script:
    """
    stringtie \\
        $bam \\
        -G $gtf \\
        -o ${meta.id}.stringtie.gtf \\
        -p $task.cpus \\
        -l ${meta.id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        stringtie: \$(stringtie --version)
    END_VERSIONS
    """
}

process STRINGTIE_MERGE {
    tag "merge"
    label 'process_medium'

    conda "bioconda::stringtie=2.2.3"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/stringtie:2.2.3--h43eeafb_0' :
        'biocontainers/stringtie:2.2.3--h43eeafb_0' }"

    input:
    path gtf_list
    path ref_gtf

    output:
    path "merged.gtf",   emit: gtf
    path "versions.yml", emit: versions

    script:
    """
    stringtie --merge \\
        -G $ref_gtf \\
        -o merged.gtf \\
        -p $task.cpus \\
        $gtf_list

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        stringtie: \$(stringtie --version)
    END_VERSIONS
    """
}

process GFFCOMPARE {
    tag "gffcompare"
    label 'process_low'

    conda "bioconda::gffcompare=0.12.6"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/gffcompare:0.12.6--h9ee0642_1' :
        'biocontainers/gffcompare:0.12.6--h9ee0642_1' }"

    input:
    path merged_gtf
    path ref_gtf

    output:
    path "gffcmp.annotated.gtf", emit: annotated_gtf
    path "gffcmp.tracking",      emit: tracking
    path "gffcmp.stats",         emit: stats
    path "versions.yml",         emit: versions

    script:
    """
    gffcompare \\
        -r $ref_gtf \\
        -o gffcmp \\
        $merged_gtf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gffcompare: \$(gffcompare --version 2>&1 | head -1 | sed 's/.* v//')
    END_VERSIONS
    """
}

process FILTER_NOVEL {
    tag "filter_novel"
    label 'process_single'

    conda "conda-forge::python>=3.11 bioconda::gffutils>=0.13 bioconda::pysam>=0.22"
    // NOTE: Docker image lacks gffutils/pysam. Use -profile conda for testing.
    container "biocontainers/python:3.11"

    input:
    path annotated_gtf
    path genome

    output:
    path "novel_candidates.gtf",  emit: gtf
    path "novel_candidates.fa",   emit: fasta
    path "filter_stats.tsv",      emit: stats
    path "versions.yml",          emit: versions

    script:
    def class_codes = params.class_codes ?: 'u,i,o,x'
    def min_length = params.min_transcript_length ?: 200
    def min_exons = params.min_exon_count ?: 2
    """
    filter_novel_transcripts.py \\
        --gtf $annotated_gtf \\
        --genome $genome \\
        --class_codes "$class_codes" \\
        --min_length $min_length \\
        --min_exons $min_exons \\
        --output_gtf novel_candidates.gtf \\
        --output_fasta novel_candidates.fa \\
        --output_stats filter_stats.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """
}

workflow ASSEMBLY_STRINGTIE {

    take:
    ch_bam  // channel: [ val(meta), path(bam) ]
    ch_gtf  // channel: /path/to/annotation.gtf

    main:

    ch_versions = Channel.empty()

    // Per-sample assembly
    STRINGTIE_ASSEMBLE(ch_bam, ch_gtf)
    ch_versions = ch_versions.mix(STRINGTIE_ASSEMBLE.out.versions.first())

    // Merge all per-sample GTFs
    ch_per_sample_gtfs = STRINGTIE_ASSEMBLE.out.gtf.collect { it[1] }
    STRINGTIE_MERGE(ch_per_sample_gtfs, ch_gtf)
    ch_versions = ch_versions.mix(STRINGTIE_MERGE.out.versions)

    // Compare with reference
    GFFCOMPARE(STRINGTIE_MERGE.out.gtf, ch_gtf)
    ch_versions = ch_versions.mix(GFFCOMPARE.out.versions)

    // Filter novel candidates
    FILTER_NOVEL(
        GFFCOMPARE.out.annotated_gtf,
        Channel.value(file(params.genome_fasta))
    )
    ch_versions = ch_versions.mix(FILTER_NOVEL.out.versions)

    emit:
    merged_gtf    = STRINGTIE_MERGE.out.gtf
    annotated_gtf = GFFCOMPARE.out.annotated_gtf
    novel_gtf     = FILTER_NOVEL.out.gtf
    novel_fasta   = FILTER_NOVEL.out.fasta
    stats         = FILTER_NOVEL.out.stats
    versions      = ch_versions
}
