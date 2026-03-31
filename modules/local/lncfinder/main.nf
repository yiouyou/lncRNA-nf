process LNCFINDER {
    tag "lncfinder"
    label 'process_medium'

    conda "r-base=4.3 r-lncfinder=1.1.5"
    container "biocontainers/r-base:4.3"

    input:
    path fasta
    path model  // species-specific model (optional)

    output:
    path "lncfinder_results.tsv", emit: results
    path "versions.yml",          emit: versions

    script:
    def model_arg = model.name.startsWith('NO_FILE') ? 'NULL' : model
    """
    #!/usr/bin/env Rscript
    suppressPackageStartupMessages(library(LncFinder))

    seqs <- Biostrings::readDNAStringSet("${fasta}")

    # Use custom model if provided, otherwise use built-in
    if ("${model_arg}" != "NULL" && file.exists("${model_arg}")) {
        custom_model <- readRDS("${model_arg}")
        results <- lnc_finder(seqs, SS.features = FALSE,
                              svm.model = custom_model,
                              parallel.cores = ${task.cpus})
    } else {
        results <- lnc_finder(seqs, SS.features = FALSE,
                              parallel.cores = ${task.cpus})
    }

    output <- data.frame(
        transcript_id = names(seqs),
        lncfinder_score = results\$Pred.prob,
        lncfinder_label = ifelse(results\$Pred == "NonCoding", "noncoding", "coding"),
        stringsAsFactors = FALSE
    )

    write.table(output, file = "lncfinder_results.tsv",
                sep = "\\t", quote = FALSE, row.names = FALSE)

    cat(paste0('"${task.process}":\\n    lncfinder: "',
        as.character(packageVersion("LncFinder")), '"\\n'),
        file = "versions.yml")
    """
}
