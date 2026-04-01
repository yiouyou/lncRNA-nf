# 参考数据下载指南

本流程运行前需要下载对应的参考数据。提供了统一的下载工具 `bin/download_references.py`。

## 快速使用

```bash
cd ~/lncrna-nf

# 查看所有可下载的内容
python bin/download_references.py --list

# 下载测试数据（~15 MB）
python bin/download_references.py --target test --outdir tests/data

# 下载人类参考基因组（~4 GB）
python bin/download_references.py --target human --outdir refs

# 通过 SOCKS5 代理下载
python bin/download_references.py --target human --outdir refs \
    --proxy socks5h://127.0.0.1:1080 --insecure

# 下载全部（测试数据 + 人/鼠/高粱参考 + Pfam + CPAT模型）
python bin/download_references.py --target all --outdir refs
```

---

## 各数据集详情

### 1. 测试数据 (`--target test`)

| 项目 | 说明 |
|------|------|
| 来源 | nf-core/test-datasets (S. cerevisiae 酵母) |
| 大小 | ~15 MB |
| 用途 | 验证流程安装是否正确 |
| Track | A + B |

```bash
python bin/download_references.py --target test --outdir tests/data
```

下载后自动放入正确位置，直接运行测试：

```bash
nextflow run main.nf -profile test_known_local,conda --outdir test_results_known
nextflow run main.nf -profile test_novel_local,conda --outdir test_results_novel
```

### 2. 人类参考 (`--target human`)

| 项目 | 说明 |
|------|------|
| 来源 | GENCODE v47 (GRCh38) |
| 大小 | 基因组 ~900 MB (gz) / ~3.2 GB (解压), GTF ~50 MB |
| 用途 | Track A 人类已知 lncRNA 定量 |
| 关键参数 | `--gencode true` |

```bash
python bin/download_references.py --target human --outdir refs

# 下载后运行
nextflow run main.nf --mode known \
    --genome_fasta refs/human/GRCh38.primary_assembly.genome.fa \
    --gtf refs/human/gencode.v47.annotation.gtf \
    --gencode true \
    --input samplesheet.csv \
    -profile docker --outdir results
```

### 3. 小鼠参考 (`--target mouse`)

| 项目 | 说明 |
|------|------|
| 来源 | GENCODE M36 (GRCm39) |
| 大小 | 基因组 ~700 MB (gz) / ~2.7 GB (解压), GTF ~40 MB |
| 用途 | Track A 小鼠已知 lncRNA 定量 |
| 关键参数 | `--gencode true` |

```bash
python bin/download_references.py --target mouse --outdir refs

nextflow run main.nf --mode known \
    --genome_fasta refs/mouse/GRCm39.primary_assembly.genome.fa \
    --gtf refs/mouse/gencode.vM36.annotation.gtf \
    --gencode true \
    --input samplesheet.csv \
    -profile docker --outdir results
```

### 4. 高粱参考 (`--target sorghum`)

| 项目 | 说明 |
|------|------|
| 来源 | Ensembl Plants release 59 |
| 大小 | ~200 MB (gz) |
| 用途 | Track B 示例非模式生物 |
| 备注 | 可替换为任意目标物种 |

```bash
python bin/download_references.py --target sorghum --outdir refs

nextflow run main.nf --mode novel \
    --genome_fasta refs/sorghum/genome.fa \
    --gtf refs/sorghum/annotation.gtf \
    --input samplesheet.csv \
    -profile docker --outdir results
```

### 5. Pfam 数据库 (`--target pfam`)

| 项目 | 说明 |
|------|------|
| 来源 | EBI Pfam current release |
| 大小 | ~60 MB (gz) |
| 用途 | Track B 编码潜力过滤——排除含蛋白结构域的转录本 |
| 必需 | 可选（但推荐） |

```bash
python bin/download_references.py --target pfam --outdir refs

# 下载后会自动解压并运行 hmmpress（需要 HMMER 已安装）
# 使用时添加参数：
nextflow run main.nf --mode novel \
    --pfam_db refs/pfam/Pfam-A.hmm \
    ...
```

> 如果 `hmmpress` 没装或自动执行失败，手动运行：
> ```bash
> conda install -c bioconda hmmer
> hmmpress refs/pfam/Pfam-A.hmm
> ```

### 6. CPAT / LncFinder 物种模型 (`--target cpat_models`)

| 项目 | 说明 |
|------|------|
| 来源 | GitLab: LncRAnalyzer |
| 大小 | ~50 MB (git clone) |
| 用途 | Track B 编码潜力评估的物种特异模型 |
| 必需 | 可选（不提供时 CPAT 使用容器内置的 Human 模型） |

```bash
python bin/download_references.py --target cpat_models --outdir refs

# 使用时添加参数（以 Human 为例）：
nextflow run main.nf --mode novel \
    --cpat_hexamer refs/models/cpat/Homo_sapiens_hexamer.TSV \
    --cpat_model refs/models/cpat/Homo_sapiens.logit.RData \
    ...
# 查看所有可用物种：
ls refs/models/cpat/
```

---

## 下载目录结构

`--target all --outdir refs` 后的完整目录：

```
refs/
├── test/
│   ├── reference/
│   │   ├── genome.fasta
│   │   ├── genes_with_empty_tid.gtf.gz
│   │   └── transcriptome.fasta
│   └── fastq/
│       ├── SRR6357070_{1,2}.fastq.gz
│       ├── SRR6357072_{1,2}.fastq.gz
│       └── SRR6357076_{1,2}.fastq.gz
├── human/
│   ├── GRCh38.primary_assembly.genome.fa.gz
│   ├── GRCh38.primary_assembly.genome.fa       (自动解压)
│   ├── gencode.v47.annotation.gtf.gz
│   └── gencode.v47.annotation.gtf              (自动解压)
├── mouse/
│   ├── GRCm39.primary_assembly.genome.fa.gz
│   ├── GRCm39.primary_assembly.genome.fa
│   ├── gencode.vM36.annotation.gtf.gz
│   └── gencode.vM36.annotation.gtf
├── sorghum/
│   ├── genome.fa.gz
│   ├── genome.fa
│   ├── annotation.gtf.gz
│   └── annotation.gtf
├── pfam/
│   ├── Pfam-A.hmm.gz
│   ├── Pfam-A.hmm
│   ├── Pfam-A.hmm.h3f                          (hmmpress 生成)
│   ├── Pfam-A.hmm.h3i
│   ├── Pfam-A.hmm.h3m
│   └── Pfam-A.hmm.h3p
└── models/
    ├── cpat/
    │   ├── Human_Hexamer.tsv
    │   ├── Human_logitModel.RData
    │   ├── Mouse_Hexamer.tsv
    │   └── Mouse_logitModel.RData
    └── lncfinder/
        └── (species-specific .rds models)
```

---

## 代理环境

如果服务器需要通过代理上网：

```bash
# SOCKS5 代理 + 跳过 SSL 验证
python bin/download_references.py --target human --outdir refs \
    --proxy socks5h://127.0.0.1:1080 --insecure
```

脚本使用 `curl` 下载（原生支持 SOCKS5），不依赖 Python 网络库。

---

## 必需 vs 可选速查

| Track A (已知 lncRNA) | 必需 |
|----------------------|------|
| 基因组 FASTA | **必需** |
| GTF 注释 | **必需** |

| Track B (新 lncRNA 发现) | 必需 |
|-------------------------|------|
| 基因组 FASTA | **必需** |
| GTF 注释 | **必需** |
| Pfam-A.hmm | 可选（推荐） |
| CPAT 物种模型 | 可选（无则用 Human 默认） |
| LncFinder 物种模型 | 可选（无则用内置默认） |
