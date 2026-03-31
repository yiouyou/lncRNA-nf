# Output

## Track A: Known lncRNA Quantification

```
results_known/
├── qc/fastp/                    # QC reports (JSON + HTML per sample)
├── alignment/star/              # BAM files + STAR logs
├── quantification/salmon/       # Salmon quant results per sample
├── differential_expression/
│   ├── deseq2_results.tsv       # All lncRNA DE results
│   ├── deseq2_normalized_counts.tsv
│   ├── deseq2_volcano_plot.pdf
│   ├── deseq2_heatmap.pdf       # Top 50 DE lncRNAs
│   └── deseq2_pca_plot.pdf
├── multiqc/                     # MultiQC report
└── pipeline_info/               # Timeline, report, trace
```

## Track B: Novel lncRNA Discovery

```
results_novel/
├── qc/fastp/                    # QC reports
├── alignment/star/              # BAM files (or hisat2/)
├── assembly/
│   ├── stringtie/per_sample/    # Per-sample assembled GTFs
│   ├── stringtie/merged.gtf     # Merged transcriptome
│   └── gffcompare/              # Annotated GTF + stats + tracking
├── coding_potential/
│   ├── cpat/                    # CPAT scores
│   ├── cpc2/                    # CPC2 labels
│   ├── feelnc/                  # FEELnc coding potential
│   ├── lncfinder/               # LncFinder results
│   ├── plek/                    # PLEK scores
│   ├── pfam/                    # Pfam domain hits
│   └── voting/
│       ├── voting_results.tsv   # Per-transcript voting detail
│       ├── voting_summary.tsv   # Aggregated statistics
│       └── upset_plot.pdf       # UpSet visualization
├── classification/
│   └── lncrna_classified.tsv    # FEELnc: intergenic/sense/antisense/intronic
├── differential_expression/
│   ├── deseq2_results.tsv
│   ├── deseq2_volcano_plot.pdf
│   └── deseq2_heatmap.pdf
├── multiqc/
└── pipeline_info/
```

## Key Output Files

| File | Description |
|------|-------------|
| `voting_results.tsv` | Per-transcript: scores from 5 tools, vote count, Pfam status, final lncRNA call |
| `upset_plot.pdf` | UpSet plot showing tool agreement patterns |
| `confirmed_lncrna.fa` | FASTA sequences of confirmed novel lncRNAs |
| `confirmed_lncrna.gtf` | GTF annotation of confirmed novel lncRNAs |
| `lncrna_classified.tsv` | Genomic classification (intergenic, sense, antisense, intronic) |
| `deseq2_results.tsv` | Differential expression: gene_id, log2FC, padj, significant |
| `filter_stats.tsv` | Novel transcript filtering statistics |
