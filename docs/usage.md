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
    -profile docker \
    -resume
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
    -profile docker \
    -resume
```

## Reference Data Download

使用内置下载工具获取参考数据：

```bash
# 查看可下载项
python bin/download_references.py --list

# 下载测试数据
python bin/download_references.py --target test --outdir tests/data

# 下载人类参考
python bin/download_references.py --target human --outdir refs

# SOCKS5 代理环境
python bin/download_references.py --target human --outdir refs \
    --proxy socks5h://127.0.0.1:1080 --insecure
```

详见 [download_guide.md](download_guide.md)。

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
- `fastq_2`: Path to R2 FASTQ file (leave empty for single-end)
- `condition`: Experimental condition for DESeq2 (e.g. "control", "treatment")
- `replicate`: Biological replicate number

## Parameters

### Required

| Parameter | Description |
|-----------|-------------|
| `--mode` | `known` or `novel` |
| `--input` | Samplesheet CSV path |
| `--genome_fasta` | Reference genome FASTA |
| `--gtf` | Gene annotation GTF (supports .gtf.gz) |

### Shared Options

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--outdir` | `./results` | Output directory |
| `--aligner` | `star` | `star` or `hisat2` |
| `--deseq2_fdr` | `0.05` | FDR threshold for DE significance |
| `--deseq2_lfc` | `1.0` | Log2 fold-change threshold |
| `--multiqc_config` | null | Custom MultiQC config YAML |

### Track A Options

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--gencode` | `false` | Set `true` for GENCODE GTF format |
| `--biotype_field` | `gene_biotype` | GTF attribute field for biotype |
| `--lncrna_biotypes` | `lncRNA,lincRNA,...` | Comma-separated biotypes to extract |

### Track B Options

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--min_transcript_length` | `200` | Min transcript length (bp) for novel candidates |
| `--min_exon_count` | `2` | Min exon count for novel candidates |
| `--class_codes` | `u,i,o,x` | GffCompare class codes to retain |
| `--min_vote` | `3` | Min noncoding votes (out of active tools) |
| `--pfam_db` | null | Path to Pfam-A.hmm (optional, recommended) |
| `--cpat_hexamer` | null | Species-specific CPAT hexamer table |
| `--cpat_model` | null | Species-specific CPAT logit model |
| `--lncfinder_model` | null | Species-specific LncFinder model |
| `--skip_coding_potential` | `false` | Skip all coding potential tools |
| `--skip_feelnc` | `false` | Skip FEELnc (coding potential + classifier) |
| `--skip_lncfinder` | `false` | Skip LncFinder |

### Pre-built Indices (skip index building)

| Parameter | Description |
|-----------|-------------|
| `--star_index` | Pre-built STAR index directory |
| `--hisat2_index` | Pre-built HISAT2 index directory |
| `--salmon_index` | Pre-built Salmon index directory |
| `--transcript_fasta` | Pre-extracted transcriptome FASTA (skip gffread) |

## Profiles

| Profile | Description |
|---------|-------------|
| `docker` | Docker containers (recommended for production) |
| `singularity` | Singularity containers (HPC clusters) |
| `conda` | Conda/Mamba environments |
| `test_known` | Track A test with remote nf-core data |
| `test_novel` | Track B test with remote nf-core data |
| `test_known_local` | Track A test with pre-downloaded local data |
| `test_novel_local` | Track B test with pre-downloaded local data |

Profiles can be combined: `-profile test_known_local,conda`

## Species-Specific CPAT Models

For non-human organisms, download models and specify paths:

```bash
# Download all models
python bin/download_references.py --target cpat_models --outdir refs

# Use in pipeline (example: sorghum)
nextflow run main.nf --mode novel \
    --cpat_hexamer refs/models/cpat/Sorghum_bicolor_hexamer.TSV \
    --cpat_model refs/models/cpat/Sorghum_bicolor.logit.RData \
    ...
```

Available species: `ls refs/models/cpat/`

## Tips

- Always use `-resume` to avoid rerunning completed steps after a failure
- Use `--max_memory` and `--max_cpus` to limit resources on shared servers
- STAR genome indexing needs ~30 GB RAM for human; use `--aligner hisat2` if memory-limited
- Gzipped GTF files (`.gtf.gz`) are automatically decompressed by the pipeline
