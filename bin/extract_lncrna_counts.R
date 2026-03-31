#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(tximport)
    library(GenomicFeatures)
    library(optparse)
})

option_list <- list(
    make_option("--salmon_dirs", type = "character", help = "Comma-separated or space-separated salmon quant dirs"),
    make_option("--gtf", type = "character", help = "GTF annotation file"),
    make_option("--biotype_field", type = "character", default = "gene_biotype"),
    make_option("--lncrna_biotypes", type = "character",
                default = "lncRNA,lincRNA,antisense,processed_transcript,sense_intronic,sense_overlapping"),
    make_option("--output_counts", type = "character", default = "gene_counts.rds"),
    make_option("--output_matrix", type = "character", default = "lncrna_counts_matrix.tsv")
)

opt <- parse_args(OptionParser(option_list = option_list))

salmon_dirs <- unlist(strsplit(trimws(opt$salmon_dirs), "[, \t]+"))
quant_files <- file.path(salmon_dirs, "quant.sf")
names(quant_files) <- basename(salmon_dirs)

stopifnot("No quant.sf files found" = all(file.exists(quant_files)))

txdb <- makeTxDbFromGFF(opt$gtf)
tx2gene <- select(txdb,
                  keys = keys(txdb, "TXNAME"),
                  columns = "GENEID",
                  keytype = "TXNAME")
colnames(tx2gene) <- c("TXNAME", "GENEID")

txi <- tximport(quant_files,
                type = "salmon",
                tx2gene = tx2gene,
                countsFromAbundance = "lengthScaledTPM")

saveRDS(txi, file = opt$output_counts)

biotypes_to_keep <- unlist(strsplit(opt$lncrna_biotypes, ","))

gtf_df <- rtracklayer::import(opt$gtf)
gtf_df <- as.data.frame(gtf_df)
lncrna_genes <- unique(gtf_df$gene_id[gtf_df[[opt$biotype_field]] %in% biotypes_to_keep])

counts_mat <- txi$counts
lncrna_counts <- counts_mat[rownames(counts_mat) %in% lncrna_genes, , drop = FALSE]

cat(sprintf("Total genes: %d\n", nrow(counts_mat)))
cat(sprintf("lncRNA genes: %d\n", nrow(lncrna_counts)))

write.table(lncrna_counts,
            file = opt$output_matrix,
            sep = "\t", quote = FALSE, col.names = NA)
