/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: Coding Potential Assessment
    5 tools in parallel → majority voting → Pfam exclusion
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { CPAT           } from '../../modules/local/cpat/main'
include { CPC2           } from '../../modules/local/cpc2/main'
include { FEELNC_CODPOT  } from '../../modules/local/feelnc_codpot/main'
include { LNCFINDER      } from '../../modules/local/lncfinder/main'
include { PLEK           } from '../../modules/local/plek/main'
include { PFAMSCAN       } from '../../modules/local/pfamscan/main'
include { VOTING         } from '../../modules/local/voting/main'

workflow CODING_POTENTIAL {

    take:
    ch_novel_fasta  // channel: novel_candidates.fa
    ch_novel_gtf    // channel: novel_candidates.gtf
    ch_genome       // channel: genome.fa
    ch_ref_gtf      // channel: reference annotation GTF

    main:

    ch_versions = Channel.empty()

    // Prepare optional model files (use NO_FILE placeholder if not provided)
    ch_cpat_hexamer = params.cpat_hexamer ?
        Channel.value(file(params.cpat_hexamer)) :
        Channel.value(file("${projectDir}/assets/NO_FILE_HEXAMER"))
    ch_cpat_model = params.cpat_model ?
        Channel.value(file(params.cpat_model)) :
        Channel.value(file("${projectDir}/assets/NO_FILE_MODEL"))
    ch_lncfinder_model = params.lncfinder_model ?
        Channel.value(file(params.lncfinder_model)) :
        Channel.value(file("${projectDir}/assets/NO_FILE_LNCFINDER"))

    // ── Coding potential tools (run available tools in PARALLEL) ──

    CPAT(ch_novel_fasta, ch_cpat_hexamer, ch_cpat_model)
    ch_versions = ch_versions.mix(CPAT.out.versions)

    CPC2(ch_novel_fasta)
    ch_versions = ch_versions.mix(CPC2.out.versions)

    if (!params.skip_feelnc) {
        FEELNC_CODPOT(ch_novel_gtf, ch_ref_gtf, ch_genome)
        ch_feelnc_results = FEELNC_CODPOT.out.results
        ch_versions = ch_versions.mix(FEELNC_CODPOT.out.versions)
    } else {
        CREATE_EMPTY_FEELNC()
        ch_feelnc_results = CREATE_EMPTY_FEELNC.out
    }

    if (!params.skip_lncfinder) {
        LNCFINDER(ch_novel_fasta, ch_lncfinder_model)
        ch_lncfinder_results = LNCFINDER.out.results
        ch_versions = ch_versions.mix(LNCFINDER.out.versions)
    } else {
        CREATE_EMPTY_LNCFINDER()
        ch_lncfinder_results = CREATE_EMPTY_LNCFINDER.out
    }

    PLEK(ch_novel_fasta)
    ch_versions = ch_versions.mix(PLEK.out.versions)

    // ── Pfam domain scan (skip if no database provided) ──

    if (params.pfam_db) {
        ch_pfam_db = Channel.value(file(params.pfam_db))
        PFAMSCAN(ch_novel_fasta, ch_pfam_db)
        ch_pfam_excluded = PFAMSCAN.out.excluded_ids
        ch_versions = ch_versions.mix(PFAMSCAN.out.versions)
    } else {
        CREATE_EMPTY_PFAM()
        ch_pfam_excluded = CREATE_EMPTY_PFAM.out
    }

    // ── Majority voting ──

    VOTING(
        CPAT.out.results,
        CPC2.out.results,
        ch_feelnc_results,
        ch_lncfinder_results,
        PLEK.out.results,
        ch_pfam_excluded
    )
    ch_versions = ch_versions.mix(VOTING.out.versions)

    // Extract confirmed lncRNA sequences
    ch_confirmed_ids = VOTING.out.lncrna_ids

    // Filter FASTA and GTF to confirmed lncRNAs
    FILTER_CONFIRMED(ch_novel_fasta, ch_novel_gtf, ch_confirmed_ids)

    emit:
    voting_results          = VOTING.out.results
    upset_plot              = VOTING.out.upset_plot
    confirmed_lncrna_fasta  = FILTER_CONFIRMED.out.fasta
    confirmed_lncrna_gtf    = FILTER_CONFIRMED.out.gtf
    versions                = ch_versions
}

process FILTER_CONFIRMED {
    tag "filter_confirmed"
    label 'process_single'

    conda "conda-forge::python=3.11"
    container "biocontainers/python:3.11"

    input:
    path fasta
    path gtf
    path confirmed_ids

    output:
    path "confirmed_lncrna.fa",   emit: fasta
    path "confirmed_lncrna.gtf",  emit: gtf
    path "versions.yml",          emit: versions

    script:
    """
    # Filter FASTA
    python3 -c "
import sys
ids = set(open('${confirmed_ids}').read().strip().split('\\n'))
write = False
with open('confirmed_lncrna.fa', 'w') as out:
    for line in open('${fasta}'):
        if line.startswith('>'):
            tid = line[1:].split()[0]
            write = tid in ids
        if write:
            out.write(line)
print(f'Filtered FASTA: {len(ids)} lncRNAs', file=sys.stderr)
"

    # Filter GTF
    python3 -c "
ids = set(open('${confirmed_ids}').read().strip().split('\\n'))
with open('confirmed_lncrna.gtf', 'w') as out:
    for line in open('${gtf}'):
        if line.startswith('#'):
            out.write(line)
            continue
        for tid in ids:
            if tid in line:
                out.write(line)
                break
"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process CREATE_EMPTY_FEELNC {
    label 'process_single'
    executor 'local'

    output:
    path "feelnc_results.tsv"

    script:
    """
    echo -e "transcript_id\tfeelnc_label" > feelnc_results.tsv
    """
}

process CREATE_EMPTY_LNCFINDER {
    label 'process_single'
    executor 'local'

    output:
    path "lncfinder_results.tsv"

    script:
    """
    echo -e "transcript_id\tlncfinder_label" > lncfinder_results.tsv
    """
}

process CREATE_EMPTY_PFAM {
    label 'process_single'
    executor 'local'

    output:
    path "pfam_excluded.txt", emit: excluded_ids

    script:
    """
    touch pfam_excluded.txt
    """
}
