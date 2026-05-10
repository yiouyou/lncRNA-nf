# lncrna-nf

Nextflow DSL2 双轨 lncRNA 分析流程。

## 概述

| Track | 目标 | 适用 | 核心步骤 |
|-------|------|------|---------|
| **A (known)** | 已知 lncRNA 定量 + 差异表达 | 人/小鼠（有 GENCODE 注释） | STAR → Salmon → tximport → DESeq2 |
| **B (novel)** | 新 lncRNA 发现 + 分类 + 差异表达 | 农业/非模式生物 | STAR/HISAT2 → StringTie → GffCompare → 编码潜力投票(4工具) → FEELnc 分类 → featureCounts → DESeq2 |

```
                        ┌─── Track A (known) ─── Salmon ─── DESeq2
 FASTQ → QC → Align ──┤
                        └─── Track B (novel) ─── Assembly ─── Coding Potential ─── DESeq2
```

## 快速开始

```bash
# 1. 部署（详见 docs/server_setup.md）
cd ~/lncrna-nf
chmod +x bin/*.py bin/*.R

# 2. 下载测试数据
python bin/download_references.py --target test --outdir tests/data

# 3. Track A 测试
nextflow run main.nf -profile test_known_local,conda --outdir test_results_known

# 4. Track B 测试
nextflow run main.nf -profile test_novel_local,conda --outdir test_results_novel
```

## 正式分析示例

### Track A: 人类已知 lncRNA

```bash
nextflow run main.nf \
    --mode known \
    --input samplesheet.csv \
    --genome_fasta /refs/GRCh38.primary_assembly.genome.fa \
    --gtf /refs/gencode.v47.annotation.gtf \
    --gencode true \
    --outdir results_known \
    -profile docker \
    -resume
```

### Track B: 非模式生物新 lncRNA 发现

```bash
nextflow run main.nf \
    --mode novel \
    --input samplesheet.csv \
    --genome_fasta /refs/sorghum_genome.fa \
    --gtf /refs/sorghum_annotation.gtf \
    --aligner star \
    --pfam_db /refs/Pfam-A.hmm \
    --outdir results_novel \
    -profile docker \
    -resume
```

## Samplesheet 格式

```csv
sample,fastq_1,fastq_2,condition,replicate
WT_REP1,/data/WT_1_R1.fastq.gz,/data/WT_1_R2.fastq.gz,control,1
WT_REP2,/data/WT_2_R1.fastq.gz,/data/WT_2_R2.fastq.gz,control,2
TREAT_REP1,/data/TR_1_R1.fastq.gz,/data/TR_1_R2.fastq.gz,treatment,1
TREAT_REP2,/data/TR_2_R1.fastq.gz,/data/TR_2_R2.fastq.gz,treatment,2
```

- `fastq_2` 留空支持单端测序
- `condition` 用于 DESeq2 差异分析（需至少 2 个条件，每个 ≥2 个重复）

## 关键输出

### Track A

| 文件 | 说明 |
|------|------|
| `differential_expression/deseq2_results.tsv` | 差异表达基因列表（含 padj, log2FC） |
| `differential_expression/deseq2_volcano_plot.pdf` | 火山图 |
| `differential_expression/deseq2_heatmap.pdf` | Top DE 基因热图 |
| `differential_expression/deseq2_pca_plot.pdf` | 样本 PCA 聚类 |
| `quantification/salmon/` | 每个样本的 Salmon 定量结果 |

### Track B

| 文件 | 说明 |
|------|------|
| `assembly/stringtie/merged.gtf` | 所有样本合并的转录本注释 |
| `assembly/gffcompare/gffcmp.annotated.gtf` | 与参考注释的比较结果 |
| `coding_potential/voting/voting_results.tsv` | 编码潜力工具投票汇总 |
| `coding_potential/voting/upset_plot.pdf` | UpSet 图展示工具一致性 |
| `classification/feelnc_classification.tsv` | lncRNA 分类（intergenic/genic） |
| `differential_expression/deseq2_results.tsv` | 新 lncRNA 差异表达 |

## 结果解读

### DESeq2 输出

- `padj < 0.05` + `|log2FoldChange| > 1`：默认显著性阈值（可通过 `--deseq2_fdr` / `--deseq2_lfc` 调整）
- 火山图：右上角 = 上调显著，左上角 = 下调显著
- PCA 图：相同条件的样本应聚在一起，否则可能有批次效应

### 编码潜力投票（Track B）

4 个工具独立判定每个转录本是否为非编码（LncFinder 默认禁用，详见 [docs/RESOURCES.md](docs/RESOURCES.md#lncfinder-状态)）：

| 工具 | 方法 | 判定依据 | 默认启用 |
|------|------|---------|--------|
| CPAT | 逻辑回归 | ORF 大小 + Fickett score + hexamer 偏好 | ✅ |
| CPC2 | SVM | 序列特征 | ✅ |
| FEELnc | 随机森林 | 多维序列 + 结构特征 | ✅ |
| PLEK | SVM | k-mer 频率 | ✅ |
| LncFinder | SVM | k-mer + 二级结构 | ❌ 上游 R 包源码 bug |

`min_vote` 参数控制最低一致性要求（默认 2/4 = 50%），之后再排除含 Pfam 蛋白结构域的转录本。

**CPAT 物种支持**：官方提供 human/mouse/fly/zebrafish；拟南芥/植物使用 [xuechantian/Plant-LncRNA-pipline](https://github.com/xuechantian/Plant-LncRNA-pipline) 训练的 pan-plant 模型。详见 [docs/RESOURCES.md](docs/RESOURCES.md)。

## 关键参数

| 参数 | 默认 | 说明 |
|------|------|------|
| `--mode` | (必填) | `known` 或 `novel` |
| `--aligner` | `star` | `star` 或 `hisat2` |
| `--gencode` | `false` | GENCODE GTF 设为 `true` |
| `--min_vote` | `2` | 编码潜力投票阈值（4 工具中至少 N 个判 noncoding）|
| `--min_transcript_length` | `200` | 最小转录本长度 (Track B) |
| `--min_exon_count` | `2` | 最小外显子数 (Track B) |
| `--deseq2_fdr` | `0.05` | 差异表达 FDR 阈值 |
| `--deseq2_lfc` | `1.0` | 差异表达 log2FC 阈值 |
| `--skip_coding_potential` | `false` | 跳过编码潜力评估（仅测试用） |
| `--pfam_db` | `null` | Pfam-A.hmm(.gz) 路径（Track B，可选；索引自动构建）|
| `--cpat_species` | `null` | `human` / `mouse` / `fly` / `zebrafish` / `plant` |
| `--cpat_hexamer` | `null` | CPAT 物种 hexamer 表（覆盖 `cpat_species`）|
| `--cpat_model` | `null` | CPAT 物种 logit model（覆盖 `cpat_species`）|
| `--cpat_cutoff` | `null` | CPAT 物种 cutoff 文件（缺省回退到 0.5）|
| `--feelnc_numtx` | `5000,5000` | FEELnc `-n` 训练集上限（避免 >3h 训练）|
| `--cache_dir` | `${projectDir}/.cache` | conda envs / singularity images 缓存根目录 |

完整参数列表运行 `nextflow run main.nf --help` 查看，或参考 [docs/usage.md](docs/usage.md)。

## 运行环境

| Profile | 说明 | 推荐场景 |
|---------|------|---------|
| `docker` | Docker 容器 | 本地服务器（推荐） |
| `singularity` | Singularity 容器 | HPC 集群 |
| `conda` | Conda/Mamba 环境 | 无容器权限的环境 |
| `test_known_local` | Track A 本地测试数据 | 部署验证 |
| `test_novel_local` | Track B 本地测试数据 | 部署验证 |

## 硬件需求

| 场景 | CPU | 内存 | 磁盘 |
|------|-----|------|------|
| 测试（酵母） | 2 核 | 6 GB | 5 GB |
| 人类/小鼠 (Track A) | 8+ 核 | 32+ GB | 100+ GB |
| 非模式生物 (Track B) | 8+ 核 | 32+ GB | 150+ GB |

> STAR 基因组索引生成需要约 30 GB 内存（人类）。如果内存不足，可改用 `--aligner hisat2`（约 8 GB）。

## 文档索引

| 文档 | 内容 |
|------|------|
| [SETUP.md](SETUP.md) | 部署指南 + 参考数据下载 + 已知问题 |
| [docs/RESOURCES.md](docs/RESOURCES.md) | **数据库与模型下载**（Pfam, CPAT, plant model, 国内镜像）|
| [docs/server_setup.md](docs/server_setup.md) | Ubuntu 服务器部署（含代理配置 + 10 个踩坑记录） |
| [docs/usage.md](docs/usage.md) | 参数说明 + 运行示例 |
| [docs/output.md](docs/output.md) | 输出目录结构 |
| [docs/pipeline_explanation.md](docs/pipeline_explanation.md) | **流程每一步详解**（原理 + 为什么这么做） |
| [docs/download_guide.md](docs/download_guide.md) | 参考数据下载指南 |

## 引用工具

如果使用本流程发表论文，请引用以下工具：

- **Nextflow**: Di Tommaso et al. (2017) Nature Biotechnology 35:316-319
- **STAR**: Dobin et al. (2013) Bioinformatics 29:15-21
- **Salmon**: Patro et al. (2017) Nature Methods 14:417-419
- **StringTie**: Kovaka et al. (2019) Genome Biology 20:278
- **DESeq2**: Love et al. (2014) Genome Biology 15:550
- **CPAT**: Wang et al. (2013) Nucleic Acids Research 41:e74
- **CPC2**: Kang et al. (2017) Nucleic Acids Research 45:W12-W16
- **FEELnc**: Wucher et al. (2017) Nucleic Acids Research 45:e57
- **PLEK**: Li et al. (2014) BMC Bioinformatics 15:311

## 目录结构

```
lncrna-nf/
├── main.nf                         # 入口
├── nextflow.config                 # 全局配置
├── workflows/
│   ├── known_lncrna.nf             # Track A 工作流
│   └── novel_lncrna.nf             # Track B 工作流
├── subworkflows/local/
│   ├── fastq_qc_trim.nf            # FASTP QC
│   ├── align_star.nf               # STAR 比对
│   ├── align_hisat2.nf             # HISAT2 比对
│   ├── assembly_stringtie.nf       # StringTie 装配 + GffCompare
│   ├── quantify_salmon.nf          # Salmon 定量
│   ├── coding_potential.nf         # 多工具编码潜力评估 + 投票
│   ├── lncrna_filter_classify.nf   # FEELnc 分类
│   └── differential_expr.nf        # DESeq2 差异分析
├── modules/local/                  # 独立工具模块
├── bin/                            # Python/R 脚本
├── conf/                           # 运行配置
├── envs/                           # Conda 环境 YAML
├── assets/                         # 模型 + 占位文件
├── tests/                          # 测试数据 + 脚本
└── docs/                           # 文档
```
