/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: Coding Potential Assessment
    Up to 4 tools in parallel (LncFinder disabled by default) → voting → Pfam exclusion
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { CPAT           } from '../../modules/local/cpat/main'
include { CPC2           } from '../../modules/local/cpc2/main'
include { FEELNC_CODPOT  } from '../../modules/local/feelnc_codpot/main'
include { LNCFINDER      } from '../../modules/local/lncfinder/main'
include { PLEK           } from '../../modules/local/plek/main'
include { PFAM_PREPARE   } from '../../modules/local/pfam_prepare/main'
include { PFAMSCAN       } from '../../modules/local/pfamscan/main'
include { VOTING         } from '../../modules/local/voting/main'

// Mapping from --cpat_species to CPAT model filenames produced by
// bin/download_references.py (target: cpat_models or plant_models).
// Note CPAT's filename case inconsistency: zebrafish/fly hexamer files are
// lowercase, the matching logitModel/cutoff use TitleCase. Don't "fix" them.
def CPAT_SPECIES_FILES = [
    'human':     [hex: 'Human_Hexamer.tsv',     mod: 'Human_logitModel.RData',     cut: 'Human_cutoff.txt'],
    'mouse':     [hex: 'Mouse_Hexamer.tsv',     mod: 'Mouse_logitModel.RData',     cut: 'Mouse_cutoff.txt'],
    'fly':       [hex: 'fly_Hexamer.tsv',       mod: 'Fly_logitModel.RData',       cut: 'fly_cutoff.txt'],
    'zebrafish': [hex: 'zebrafish_Hexamer.tsv', mod: 'Zebrafish_logitModel.RData', cut: 'zebrafish_cutoff.txt'],
    'plant':     [hex: 'Plant_Hexamer.tsv',     mod: 'Plant_logitModel.RData',     cut: null],   // no bundled cutoff; falls back to 0.5
]

workflow CODING_POTENTIAL {

    take:
    ch_novel_fasta  // channel: novel_candidates.fa
    ch_novel_gtf    // channel: novel_candidates.gtf
    ch_genome       // channel: genome.fa
    ch_ref_gtf      // channel: reference annotation GTF

    main:

    ch_versions = Channel.empty()

    // ── Resolve CPAT model files ──
    //   Priority: explicit --cpat_hexamer/--cpat_model/--cpat_cutoff
    //          >  --cpat_species lookup in ${cpat_models_dir}
    //          >  NO_FILE placeholder (CPAT module will then fail loud)
    def cpat_models_dir = params.cpat_models_dir ?: "${projectDir}/refs/cpat_models"
    def species_map = (params.cpat_species && CPAT_SPECIES_FILES.containsKey(params.cpat_species)) ?
        CPAT_SPECIES_FILES[params.cpat_species] : null
    if (params.cpat_species && !species_map) {
        log.warn "Unknown --cpat_species '${params.cpat_species}'. Valid: ${CPAT_SPECIES_FILES.keySet().join(', ')}"
    }

    def cpat_hex_path = params.cpat_hexamer ?: (species_map ? "${cpat_models_dir}/${species_map.hex}" : null)
    def cpat_mod_path = params.cpat_model   ?: (species_map ? "${cpat_models_dir}/${species_map.mod}" : null)
    def cpat_cut_path = params.cpat_cutoff  ?: (species_map?.cut ? "${cpat_models_dir}/${species_map.cut}" : null)

    ch_cpat_hexamer = cpat_hex_path ?
        Channel.value(file(cpat_hex_path)) :
        Channel.value(file("${projectDir}/assets/NO_FILE_HEXAMER"))
    ch_cpat_model = cpat_mod_path ?
        Channel.value(file(cpat_mod_path)) :
        Channel.value(file("${projectDir}/assets/NO_FILE_MODEL"))
    ch_cpat_cutoff = cpat_cut_path ?
        Channel.value(file(cpat_cut_path)) :
        Channel.value(file("${projectDir}/assets/NO_FILE_CPAT_CUTOFF"))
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
    //   PFAM_PREPARE runs hmmpress to build the .h3{m,i,f,p} index in case the
    //   user only provides Pfam-A.hmm(.gz) without the pressed index.

    if (params.pfam_db) {
        ch_pfam_db = Channel.value(file(params.pfam_db))
        PFAM_PREPARE(ch_pfam_db)
        PFAMSCAN(ch_novel_fasta, PFAM_PREPARE.out.db_dir)
        ch_pfam_excluded = PFAMSCAN.out.excluded_ids
        ch_versions = ch_versions.mix(PFAM_PREPARE.out.versions)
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
        ch_pfam_excluded,
        ch_cpat_cutoff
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
