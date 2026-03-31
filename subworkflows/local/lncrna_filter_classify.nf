/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: lncRNA classification using FEELnc classifier
    Classifies confirmed lncRNAs into: intergenic, genic (sense/antisense/intronic)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { FEELNC_CLASSIFIER } from '../../modules/local/feelnc_classifier/main'

workflow LNCRNA_FILTER_CLASSIFY {

    take:
    ch_lncrna_gtf    // channel: confirmed_lncrna.gtf
    ch_lncrna_fasta  // channel: confirmed_lncrna.fa
    ch_ref_gtf       // channel: reference annotation GTF

    main:

    ch_versions = Channel.empty()

    if (!params.skip_feelnc && !params.skip_coding_potential) {
        FEELNC_CLASSIFIER(ch_lncrna_gtf, ch_ref_gtf)
        ch_classification = FEELNC_CLASSIFIER.out.classification
        ch_versions = ch_versions.mix(FEELNC_CLASSIFIER.out.versions)
    } else {
        ch_classification = Channel.empty()
    }

    emit:
    classification = ch_classification
    final_gtf      = ch_lncrna_gtf
    final_fasta    = ch_lncrna_fasta
    versions       = ch_versions
}
