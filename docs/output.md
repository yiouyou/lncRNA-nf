# Output

## Track A: Known lncRNA Quantification

```
results_known/
├── qc/fastp/                              # FASTP QC reports
│   ├── {sample}.fastp.json                #   Machine-readable metrics
│   └── {sample}.fastp.html                #   Visual QC report
├── alignment/star/                        # STAR alignment
│   ├── {sample}.Aligned.sortedByCoord.out.bam  # Genomic BAM
│   └── star/log/
│       └── {sample}.Log.final.out         #   Alignment statistics
├── quantification/salmon/                 # Salmon quantification
│   └── {sample}_salmon/
│       ├── quant.sf                       #   Per-transcript TPM + counts
│       └── aux_info/                      #   Library type, fragment length
├── differential_expression/               # DESeq2 results
│   ├── deseq2_results.tsv                 #   Full DE table (padj, log2FC)
│   ├── deseq2_normalized_counts.tsv       #   Size-factor normalized counts
│   ├── deseq2_volcano_plot.pdf            #   log2FC vs -log10(padj)
│   ├── deseq2_heatmap.pdf                 #   Top 50 DE lncRNAs, clustered
│   └── deseq2_pca_plot.pdf                #   Sample clustering (PC1 vs PC2)
├── multiqc/                               # MultiQC aggregate report
│   ├── multiqc_report.html                #   Interactive HTML (open in browser)
│   └── multiqc_report_data/               #   Underlying data tables
└── pipeline_info/                         # Nextflow execution reports
    ├── timeline.html                      #   Process execution timeline
    ├── report.html                        #   Resource usage report
    └── trace.txt                          #   Per-task trace log
```

## Track B: Novel lncRNA Discovery

```
results_novel/
├── qc/fastp/                              # FASTP QC reports
│   ├── {sample}.fastp.json
│   └── {sample}.fastp.html
├── alignment/star/                        # STAR alignment (or hisat2/)
│   ├── {sample}.Aligned.sortedByCoord.out.bam
│   └── star/log/{sample}.Log.final.out
├── assembly/
│   ├── stringtie/per_sample/              # Per-sample assembly
│   │   └── {sample}.stringtie.gtf
│   └── stringtie/merged.gtf              # Merged transcriptome
├── assembly/gffcompare/                   # Reference comparison
│   ├── gffcmp.annotated.gtf               #   Annotated with class codes
│   ├── gffcmp.tracking                    #   Transcript-to-reference mapping
│   └── gffcmp.stats                       #   Summary statistics
├── coding_potential/                      # Coding potential assessment
│   ├── cpat/                              #   CPAT ORF probability scores
│   ├── cpc2/                              #   CPC2 coding/noncoding labels
│   ├── feelnc/                            #   FEELnc coding potential
│   ├── lncfinder/                         #   LncFinder SVM results
│   ├── plek/                              #   PLEK k-mer SVM results
│   ├── pfam/                              #   Pfam domain hits (if enabled)
│   └── voting/
│       ├── voting_results.tsv             #   Per-transcript 5-tool voting detail
│       ├── voting_summary.tsv             #   Aggregated statistics
│       ├── confirmed_lncrna_ids.txt       #   Final confirmed lncRNA IDs
│       └── upset_plot.pdf                 #   UpSet: tool agreement patterns
├── classification/                        # FEELnc classification
│   └── lncrna_classified.tsv             #   intergenic/sense/antisense/intronic
├── quantification/featurecounts/          # featureCounts
│   ├── gene_counts.txt                    #   Raw count matrix
│   └── gene_counts.txt.summary           #   Assignment statistics
├── differential_expression/               # DESeq2 results
│   ├── deseq2_results.tsv
│   ├── deseq2_normalized_counts.tsv
│   ├── deseq2_volcano_plot.pdf
│   ├── deseq2_heatmap.pdf
│   └── deseq2_pca_plot.pdf
├── multiqc/
│   ├── multiqc_report.html
│   └── multiqc_report_data/
└── pipeline_info/
    ├── timeline.html
    ├── report.html
    └── trace.txt
```

## Key Output Files

| File | Track | Description |
|------|-------|-------------|
| `deseq2_results.tsv` | A + B | Differential expression: gene_id, baseMean, log2FC, padj, significant |
| `deseq2_volcano_plot.pdf` | A + B | Volcano plot with significance thresholds |
| `deseq2_heatmap.pdf` | A + B | Heatmap of top 50 DE genes (Z-score, clustered) |
| `deseq2_pca_plot.pdf` | A + B | PCA: sample clustering by condition |
| `deseq2_normalized_counts.tsv` | A + B | DESeq2 size-factor normalized count matrix |
| `multiqc_report.html` | A + B | Aggregate QC report (fastp + STAR/HISAT2 + Salmon) |
| `voting_results.tsv` | B | Per-transcript: 5 tool scores, vote count, Pfam, final call |
| `upset_plot.pdf` | B | UpSet plot: which tool combinations agree |
| `confirmed_lncrna_ids.txt` | B | One ID per line: confirmed novel lncRNAs |
| `lncrna_classified.tsv` | B | Genomic classification (intergenic, sense, antisense, intronic) |
| `filter_stats.tsv` | B | Novel transcript filtering: input → class_code → length → exon → final |
| `merged.gtf` | B | Unified transcript assembly across all samples |
| `gffcmp.annotated.gtf` | B | GffCompare annotated GTF with class codes |

## Understanding DESeq2 Results

`deseq2_results.tsv` columns:

| Column | Description |
|--------|-------------|
| `gene_id` | Gene identifier |
| `baseMean` | Mean normalized count across all samples |
| `log2FoldChange` | Log2 fold change (treatment vs control) |
| `lfcSE` | Standard error of log2FC |
| `stat` | Wald test statistic |
| `pvalue` | Raw p-value |
| `padj` | BH-adjusted p-value (FDR) |
| `significant` | TRUE if padj < FDR threshold AND |log2FC| > LFC threshold |

## Understanding Voting Results

`voting_results.tsv` columns:

| Column | Description |
|--------|-------------|
| `transcript_id` | Novel transcript identifier |
| `cpat_score` | CPAT ORF probability (lower = more likely noncoding) |
| `cpc2_label` | CPC2 prediction: "coding" or "noncoding" |
| `feelnc_label` | FEELnc prediction |
| `lncfinder_label` | LncFinder prediction |
| `plek_label` | PLEK prediction |
| `*_noncoding` | Boolean: did this tool vote noncoding? |
| `noncoding_votes` | Total noncoding votes (0-5) |
| `pass_voting` | TRUE if votes >= min_vote |
| `has_pfam` | TRUE if Pfam protein domain found |
| `is_lncrna` | **Final call**: pass_voting AND NOT has_pfam |
