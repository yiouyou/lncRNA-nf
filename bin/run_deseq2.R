#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
    library(pheatmap)
    library(optparse)
})

option_list <- list(
    make_option("--counts", type = "character", help = "Counts: .rds (tximport) or .txt (featureCounts)"),
    make_option("--samplesheet", type = "character", default = NULL, help = "Samplesheet CSV with condition column"),
    make_option("--mode", type = "character", default = "known", help = "'known' or 'novel'"),
    make_option("--fdr", type = "double", default = 0.05),
    make_option("--lfc", type = "double", default = 1.0),
    make_option("--output_prefix", type = "character", default = "deseq2")
)

opt <- parse_args(OptionParser(option_list = option_list))

# Build colData from samplesheet if provided, otherwise infer from sample names
build_coldata <- function(sample_names, samplesheet_path) {
    if (!is.null(samplesheet_path) && file.exists(samplesheet_path)) {
        ss <- read.csv(samplesheet_path, stringsAsFactors = FALSE)
        # Match samplesheet rows to sample names
        col_data <- data.frame(row.names = sample_names)
        for (sn in sample_names) {
            # Try exact match on sample column
            idx <- which(ss$sample == sn)
            if (length(idx) == 0) {
                # Try partial match (sample name might have suffixes like _salmon)
                idx <- which(sapply(ss$sample, function(x) grepl(x, sn, fixed = TRUE)))
            }
            if (length(idx) > 0) {
                col_data[sn, "condition"] <- ss$condition[idx[1]]
            } else {
                col_data[sn, "condition"] <- NA
            }
        }
        # Fill NA conditions by inferring from name
        na_rows <- is.na(col_data$condition)
        if (any(na_rows)) {
            col_data$condition[na_rows] <- ifelse(
                grepl("treat|tumor|case|IAA|induced", sample_names[na_rows], ignore.case = TRUE),
                "treatment", "control"
            )
        }
    } else {
        # Fallback: infer condition from sample names
        condition <- ifelse(
            grepl("treat|tumor|case|IAA|induced", sample_names, ignore.case = TRUE),
            "treatment", "control"
        )
        col_data <- data.frame(condition = condition, row.names = sample_names)
    }
    col_data$condition <- factor(col_data$condition)
    # Ensure "control" is reference level if present
    if ("control" %in% levels(col_data$condition)) {
        col_data$condition <- relevel(col_data$condition, ref = "control")
    }
    return(col_data)
}

if (opt$mode == "known") {
    txi <- readRDS(opt$counts)
    sample_names <- colnames(txi$counts)
    # Clean sample names (remove _salmon suffix if present)
    sample_names_clean <- gsub("_salmon$", "", sample_names)
    colnames(txi$counts) <- sample_names_clean
    colnames(txi$abundance) <- sample_names_clean
    colnames(txi$length) <- sample_names_clean
    col_data <- build_coldata(sample_names_clean, opt$samplesheet)
    dds <- DESeqDataSetFromTximport(txi, colData = col_data, design = ~ condition)
} else {
    count_data <- read.table(opt$counts, header = TRUE, row.names = 1, sep = "\t", skip = 1)
    # featureCounts adds metadata columns before count columns; count columns end with .bam
    count_cols <- which(grepl("\\.bam$", colnames(count_data)))
    if (length(count_cols) == 0) count_cols <- 6:ncol(count_data)
    counts_mat <- as.matrix(count_data[, count_cols])
    colnames(counts_mat) <- gsub("\\.sorted\\.bam$|\\.Aligned.*\\.bam$", "", colnames(counts_mat))
    sample_names <- colnames(counts_mat)
    col_data <- build_coldata(sample_names, opt$samplesheet)
    dds <- DESeqDataSetFromMatrix(countData = counts_mat, colData = col_data, design = ~ condition)
}

cat(sprintf("Samples: %d, Conditions: %s\n",
            ncol(dds), paste(levels(colData(dds)$condition), collapse = " vs ")))

# Filter low counts
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]
cat(sprintf("Genes after filtering: %d\n", nrow(dds)))

if (nrow(dds) == 0) {
    cat("WARNING: No genes passed filtering. Creating empty output files.\n")
    writeLines("gene_id\tbaseMean\tlog2FoldChange\tpadj\tsignificant", paste0(opt$output_prefix, "_results.tsv"))
    pdf(paste0(opt$output_prefix, "_volcano_plot.pdf"), width = 4, height = 4)
    plot.new(); text(0.5, 0.5, "No genes passed filtering"); dev.off()
    pdf(paste0(opt$output_prefix, "_heatmap.pdf"), width = 4, height = 4)
    plot.new(); text(0.5, 0.5, "No genes passed filtering"); dev.off()
    pdf(paste0(opt$output_prefix, "_pca_plot.pdf"), width = 4, height = 4)
    plot.new(); text(0.5, 0.5, "No genes passed filtering"); dev.off()
    writeLines("", paste0(opt$output_prefix, "_normalized_counts.tsv"))
    quit(status = 0)
}

dds <- tryCatch(
    DESeq(dds),
    error = function(e) {
        if (grepl("all gene-wise dispersion estimates", e$message)) {
            cat("WARNING: Too few genes for standard dispersion fit. Using gene-wise estimates.\n")
            dds <- estimateSizeFactors(dds)
            dds <- estimateDispersionsGeneEst(dds)
            dispersions(dds) <- mcols(dds)$dispGeneEst
            dds <- nbinomWaldTest(dds)
            return(dds)
        }
        stop(e)
    }
)
res <- results(dds, alpha = opt$fdr)

res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df$significant <- !is.na(res_df$padj) &
                      res_df$padj < opt$fdr &
                      abs(res_df$log2FoldChange) > opt$lfc

write.table(res_df,
            file = paste0(opt$output_prefix, "_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

norm_counts <- counts(dds, normalized = TRUE)
write.table(norm_counts,
            file = paste0(opt$output_prefix, "_normalized_counts.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

# Volcano plot
pdf(paste0(opt$output_prefix, "_volcano_plot.pdf"), width = 8, height = 6)
ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = significant)) +
    geom_point(alpha = 0.5, size = 1) +
    scale_color_manual(values = c("grey60", "red3")) +
    geom_hline(yintercept = -log10(opt$fdr), linetype = "dashed", color = "blue") +
    geom_vline(xintercept = c(-opt$lfc, opt$lfc), linetype = "dashed", color = "blue") +
    labs(x = "log2 Fold Change", y = "-log10(adjusted p-value)",
         title = "Differential Expression") +
    theme_minimal() +
    theme(legend.position = "none")
dev.off()

# Heatmap of top DE genes
sig_genes <- res_df[res_df$significant == TRUE, ]
if (nrow(sig_genes) > 0) {
    top_n <- min(50, nrow(sig_genes))
    top_genes <- sig_genes[order(sig_genes$padj), ][1:top_n, "gene_id"]
    mat <- norm_counts[top_genes, , drop = FALSE]
    mat_scaled <- t(scale(t(log2(mat + 1))))
    pdf(paste0(opt$output_prefix, "_heatmap.pdf"), width = 10, height = 12)
    pheatmap(mat_scaled,
             cluster_rows = TRUE, cluster_cols = TRUE,
             show_rownames = (top_n <= 30),
             main = sprintf("Top %d DE Genes", top_n),
             color = colorRampPalette(c("navy", "white", "firebrick3"))(50))
    dev.off()
} else {
    pdf(paste0(opt$output_prefix, "_heatmap.pdf"), width = 4, height = 4)
    plot.new()
    text(0.5, 0.5, "No significant DE genes found", cex = 1.2)
    dev.off()
}

# PCA plot
vsd <- tryCatch(vst(dds, blind = FALSE), error = function(e) {
    cat("VST failed, using log2 transform\n")
    normTransform(dds)
})
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

pdf(paste0(opt$output_prefix, "_pca_plot.pdf"), width = 8, height = 6)
ggplot(pca_data, aes(PC1, PC2, color = condition)) +
    geom_point(size = 3) +
    xlab(paste0("PC1: ", percent_var[1], "% variance")) +
    ylab(paste0("PC2: ", percent_var[2], "% variance")) +
    labs(title = "PCA: Sample Clustering") +
    theme_minimal()
dev.off()

cat(sprintf("DESeq2 complete. Significant (FDR < %s, |LFC| > %s): %d / %d\n",
            opt$fdr, opt$lfc, sum(res_df$significant, na.rm = TRUE), nrow(res_df)))
