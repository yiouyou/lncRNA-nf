# lncrna-nf 部署与测试指南

## 一、测试环境要求

### 系统
- **Linux** (Ubuntu 20.04+ / CentOS 7+) — Nextflow 和大部分生信工具不支持 Windows
- **WSL2 + 24GB 内存笔记本可以测试**（酵母测试数据只需 ~2GB）
- 正式分析人类数据需要 ≥ 32 GB（STAR 建全基因组索引）
- 磁盘：测试 ~5 GB，正式分析 ≥ 100 GB

### 必装软件

| 软件 | 最低版本 | 安装方式 |
|------|---------|---------|
| **Java** | 17+ | `conda install -c conda-forge openjdk=17` |
| **Nextflow** | 25.04+ | `nextflow self-update` |
| **Docker** 或 **Singularity** 或 **Conda** | Docker 20+ / Singularity 3.8+ / Conda 23+ | 三选一 |

> 详细的服务器部署步骤（含代理配置、踩坑记录）见 [docs/server_setup.md](docs/server_setup.md)

### 安装 Nextflow
```bash
# 方式 1: 直接安装
curl -s https://get.nextflow.io | bash
chmod +x nextflow
sudo mv nextflow /usr/local/bin/

# 方式 2: Conda
conda install -c bioconda nextflow

# 验证
nextflow -version
```

### 安装 Docker (推荐)
```bash
# Ubuntu
sudo apt-get update
sudo apt-get install docker.io
sudo usermod -aG docker $USER
# 重新登录后验证
docker run hello-world
```

### 或安装 Conda (HPC 环境)
```bash
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh
conda config --add channels bioconda
conda config --add channels conda-forge
```

---

## 二、转移后首先要做的事

### 1. 设置脚本可执行权限
```bash
cd lncrna-nf
chmod +x bin/*.py bin/*.R
```

### 2. 检查 gffread 依赖
Salmon index 步骤需要 `gffread`，确保容器内或系统中可用：
```bash
conda install -c bioconda gffread
# 或确认 Docker 镜像中已包含
```

### 3. 下载参考数据

#### A 线 (人/小鼠)

**人类 GENCODE v47:**
```bash
mkdir -p refs/human
cd refs/human
# 基因组
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/GRCh38.primary_assembly.genome.fa.gz
gunzip GRCh38.primary_assembly.genome.fa.gz

# GTF 注释 (comprehensive, 非 basic)
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz
gunzip gencode.v47.annotation.gtf.gz
```

**小鼠 GENCODE M36:**
```bash
mkdir -p refs/mouse
cd refs/mouse
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/GRCm39.primary_assembly.genome.fa.gz
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.annotation.gtf.gz
gunzip *.gz
```

#### B 线 (非模式生物示例: 高粱)
```bash
mkdir -p refs/sorghum
cd refs/sorghum
# 从 Ensembl Plants 下载
wget https://ftp.ensemblgenomes.org/pub/plants/release-59/fasta/sorghum_bicolor/dna/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.dna.toplevel.fa.gz
wget https://ftp.ensemblgenomes.org/pub/plants/release-59/gtf/sorghum_bicolor/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.59.gtf.gz
gunzip *.gz
```

### 4. 下载 Pfam 数据库 (B 线需要)
```bash
mkdir -p refs/pfam
cd refs/pfam
wget https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
gunzip Pfam-A.hmm.gz
hmmpress Pfam-A.hmm
```

### 5. (可选) 下载 LncRAnalyzer 重训练模型
```bash
git clone https://gitlab.com/nikhilshinde0909/LncRAnalyzer.git /tmp/LncRAnalyzer

# 复制物种特异模型到 assets/models/
# CPAT 模型 (hexamer + logit)
cp /tmp/LncRAnalyzer/models/cpat/Human_* assets/models/cpat/
cp /tmp/LncRAnalyzer/models/cpat/Mouse_* assets/models/cpat/
# LncFinder 模型
cp /tmp/LncRAnalyzer/models/lncfinder/* assets/models/lncfinder/

# 注意: 需要确认 LncRAnalyzer 仓库的实际目录结构，
# 上面的路径仅为示例，可能需要调整
```

---

## 三、测试（已内置，无需手动准备数据）

测试使用 nf-core/test-datasets 的 **酵母 (S. cerevisiae)** 数据：
- 基因组 ~12 MB，FASTQ 每样本 ~50k reads
- 数据从 GitHub 自动下载，无需本地准备
- 3 个样本 (2 control + 1 treatment)

### 快速三步测试

```bash
# Step 0 (可选): 配置 WSL2 内存
# 创建 C:\Users\Administrator\.wslconfig :
#   [wsl2]
#   memory=18GB
#   swap=4GB
# 然后 wsl --shutdown 重启
# 注意: 24GB 系统跑测试不需要改, 默认 12GB (50%) 足够

# Step 1: 复制到 WSL2 原生文件系统 (重要！不要用 /mnt/c/)
cp -r /mnt/e/_工作/论文/lncRNA分析流程/lncrna-nf ~/lncrna-nf
cd ~/lncrna-nf

# Step 2: 环境自查
bash tests/check_setup.sh

# Step 3: 跑测试
bash tests/run_test.sh known conda    # A 线 (已知 lncRNA 定量)
bash tests/run_test.sh novel conda    # B 线 (novel lncRNA 鉴定)
bash tests/run_test.sh both conda     # 两条线都跑
```

### 如果不想用脚本，手动运行：

```bash
cd ~/lncrna-nf
chmod +x bin/*

# A 线测试
nextflow run main.nf -profile test_known,conda --outdir test_results_known -resume

# B 线测试
nextflow run main.nf -profile test_novel,conda --outdir test_results_novel -resume
```

### 测试数据说明

| 文件 | 来源 |
|------|------|
| `tests/test_samplesheet_known.csv` | 已创建，指向 GitHub 上的酵母 FASTQ |
| `tests/test_samplesheet_novel.csv` | 同上 |
| 参考基因组 + GTF | nf-core/test-datasets，Nextflow 自动下载缓存 |

---

## 四、运行测试

### Step 1: 语法检查 (不运行)
```bash
cd lncrna-nf
nextflow run main.nf --help  # 应该不报错
```

### Step 2: A 线测试 (人类)
```bash
nextflow run main.nf \
    --mode known \
    --input test_samplesheet.csv \
    --genome_fasta /path/to/refs/human/GRCh38.primary_assembly.genome.fa \
    --gtf /path/to/refs/human/gencode.v47.annotation.gtf \
    --gencode true \
    --outdir test_results_known \
    -profile conda \
    -resume
```

### Step 3: B 线测试 (高粱或其他)
```bash
nextflow run main.nf \
    --mode novel \
    --input test_samplesheet.csv \
    --genome_fasta /path/to/refs/sorghum/genome.fa \
    --gtf /path/to/refs/sorghum/annotation.gtf \
    --aligner star \
    --min_vote 3 \
    --pfam_db /path/to/refs/pfam/Pfam-A.hmm \
    --outdir test_results_novel \
    -profile conda \
    -resume
```

### 常见问题

| 问题 | 原因 | 解决 |
|------|------|------|
| `Command error: fastp: not found` | 容器/Conda 未正确启用 | 确认 `-profile docker` 或 `-profile conda` |
| `STAR genomeGenerate killed` | 内存不足 | 测试时用 `--max_memory 8.GB` 或用小基因组 |
| `No such file` in samplesheet | 路径不是绝对路径 | samplesheet 中必须用绝对路径 |
| `Permission denied: bin/*.py` | 脚本无执行权限 | `chmod +x bin/*` |
| `CalledProcessError: gffread` | gffread 未安装 | Salmon index 步骤需要 gffread |

---

## 五、已知待完善项

### 必须修复 (影响运行)

1. **容器镜像 placeholder** — `differential_expr.nf` 中 TXIMPORT 和 DESEQ2 使用了
   `biocontainers/mulled-v2-tximport-deseq2:latest`，这个镜像不存在。
   需要替换为真实镜像或改用 conda profile。

2. **Salmon index 依赖 gffread** — `quantify_salmon.nf` 中 SALMON_INDEX 进程
   使用 `gffread` 从 genome + GTF 生成转录组 FASTA，但 Salmon 容器中不含 gffread。
   解决: 使用 mulled 容器 (salmon + gffread) 或拆分步骤。

3. **bin/ 脚本可执行权限** — Windows 上创建的文件没有 Unix 执行权限。
   转移后必须: `chmod +x bin/*.py bin/*.R`

### 建议优化 (不影响基本运行)

4. **Dockerfiles 未创建** — `containers/` 目录为空，如需自建镜像需补充。
   当前可通过 `-profile conda` 绕过。

5. **PLEK 输出解析** — `plek/main.nf` 中的输出解析假设了特定格式，
   实际 PLEK 输出格式可能不同，需要在真实数据上验证后调整。

6. **DESeq2 condition 推断** — `run_deseq2.R` 目前通过正则匹配样本名推断 condition，
   应该改为从 samplesheet 的 condition 列读取。

7. **MultiQC 未接入** — workflows 中 MultiQC 调用被注释掉了，需要补充。

8. **nextflow_schema.json** — 参数校验 schema 未创建，
   运行不受影响但缺少参数输入验证。

9. **LncRAnalyzer 模型** — `assets/models/` 目录为空，需要手动从 GitLab 下载。

---

## 六、目录结构速览

```
lncrna-nf/
├── main.nf                    ← 入口
├── nextflow.config            ← 全局配置
├── SETUP.md                   ← 本文件
├── conf/                      ← 4 个配置文件
├── workflows/                 ← 2 个工作流 (known + novel)
├── subworkflows/local/        ← 7 个子工作流
├── modules/local/             ← 8 个工具模块
├── bin/                       ← 4 个脚本 (2 Python + 2 R)
├── assets/                    ← 模型 + 占位文件
├── envs/                      ← 8 个 Conda 环境
├── containers/                ← (空, 待补充 Dockerfiles)
└── docs/                      ← usage.md + output.md
```
