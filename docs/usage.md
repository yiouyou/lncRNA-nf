# Usage

## Quick Start

### Track A: Known lncRNA Quantification (Human/Mouse)

```bash
nextflow run main.nf \
    --mode known \
    --input samplesheet.csv \
    --genome_fasta /path/to/GRCh38.primary_assembly.genome.fa \
    --gtf /path/to/gencode.v47.annotation.gtf \
    --gencode true \
    --outdir results_known \
    -profile docker
```

### Track B: Novel lncRNA Discovery (Non-model Organisms)

```bash
nextflow run main.nf \
    --mode novel \
    --input samplesheet.csv \
    --genome_fasta /path/to/genome.fa \
    --gtf /path/to/annotation.gtf \
    --aligner star \
    --min_vote 3 \
    --pfam_db /path/to/Pfam-A.hmm \
    --outdir results_novel \
    -profile docker
```

## Samplesheet Format

CSV file with the following columns:

```csv
sample,fastq_1,fastq_2,condition,replicate
control_1,/path/to/ctrl1_R1.fastq.gz,/path/to/ctrl1_R2.fastq.gz,control,1
control_2,/path/to/ctrl2_R1.fastq.gz,/path/to/ctrl2_R2.fastq.gz,control,2
treatment_1,/path/to/treat1_R1.fastq.gz,/path/to/treat1_R2.fastq.gz,treatment,1
treatment_2,/path/to/treat2_R1.fastq.gz,/path/to/treat2_R2.fastq.gz,treatment,2
```

- `sample`: Unique sample identifier
- `fastq_1`: Path to R1 FASTQ file (gzipped)
- `fastq_2`: Path to R2 FASTQ file (optional for single-end)
- `condition`: Experimental condition (for DESeq2)
- `replicate`: Biological replicate number

## Key Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--mode` | required | `known` or `novel` |
| `--input` | required | Samplesheet CSV |
| `--genome_fasta` | required | Reference genome FASTA |
| `--gtf` | required | Gene annotation GTF |
| `--aligner` | `star` | `star` or `hisat2` |
| `--gencode` | `false` | Set `true` for GENCODE GTF |
| `--min_vote` | `3` | Min noncoding votes (out of 5) |
| `--pfam_db` | null | Path to Pfam-A.hmm |
| `--cpat_model` | null | Species-specific CPAT logit model |
| `--cpat_hexamer` | null | Species-specific CPAT hexamer table |
| `--deseq2_fdr` | `0.05` | FDR threshold |
| `--deseq2_lfc` | `1.0` | Log2FC threshold |

## Profiles

| Profile | Description |
|---------|-------------|
| `docker` | Run with Docker containers |
| `singularity` | Run with Singularity |
| `conda` | Run with Conda environments |
| `test_known` | Test with minimal human data |
| `test_novel` | Test with minimal non-model data |

## Pre-built Indices

To save time, provide pre-built indices:

```bash
--star_index /path/to/star_index
--salmon_index /path/to/salmon_index
--hisat2_index /path/to/hisat2_index
```

## Species-Specific CPAT Models

For non-model organisms, use LncRAnalyzer's retrained models:

```bash
--cpat_hexamer assets/models/cpat/Sorghum_Hexamer.tsv
--cpat_model assets/models/cpat/Sorghum_logitModel.RData
```
