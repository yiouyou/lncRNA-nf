# Ubuntu 服务器环境部署指南

本文档记录在 Ubuntu 服务器上从零部署 lncrna-nf 流程的完整过程，包含代理环境下的特殊处理。

---

## 一、基础环境安装

### 1. 安装 Miniforge（含 conda + mamba）

Miniforge 是社区维护的 conda 发行版，默认使用 conda-forge 通道，自带 mamba。

```bash
# 下载安装脚本
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh

# 如果服务器无法直接访问 GitHub，通过 SOCKS5 代理下载
curl --proxy socks5h://127.0.0.1:1080 --insecure -L \
    -o Miniforge3-Linux-x86_64.sh \
    https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh

# 安装（按提示操作，建议安装到默认路径 ~/miniforge3）
bash Miniforge3-Linux-x86_64.sh

# 重新加载 shell
source ~/.bashrc

# 验证
conda --version   # 应显示 conda 24.x+
mamba --version   # 应显示 mamba 2.x+
```

### 2. 配置 conda 通道

Miniforge 默认已有 conda-forge，只需添加 bioconda：

```bash
conda config --add channels bioconda
conda config --set channel_priority strict
```

### 3. 配置 conda 代理（SOCKS5 环境必做）

如果服务器通过 SOCKS5 代理上网，mamba/conda 需要在 `~/.condarc` 中配置：

```bash
cat >> ~/.condarc << 'EOF'
proxy_servers:
  http: socks5h://127.0.0.1:1080
  https: socks5h://127.0.0.1:1080
ssl_verify: false
EOF
```

> **为什么需要这一步？** Nextflow 创建 conda 环境时会调用 mamba/conda 下载包。
> Nextflow 自身的 Java HTTP 客户端不支持 SOCKS5 协议（会报 `WARN: Not a valid HTTP proxy`），
> 但 mamba 的 libcurl 原生支持 SOCKS5，通过 `.condarc` 配置即可。

### 4. 安装 Java 17+

Nextflow 25.x 要求 Java 17 或更高版本。

```bash
# 方式 A: 通过 conda 安装（推荐，不需要 sudo）
conda install -n base -c conda-forge openjdk=17 -y

# 方式 B: 通过系统包管理器
sudo apt install -y openjdk-17-jdk

# 验证
java -version   # 应显示 openjdk version "17.x.x" 或更高
```

> **注意**：如果 miniforge3 自带的 Java 版本过低（如 Java 11），Nextflow 25.x 会报错
> `Cannot find Java or it's a wrong version`。此时必须升级到 Java 17+。

### 5. 安装 Nextflow

```bash
# 方式 A: 通过 conda
conda install -n base -c bioconda nextflow -y

# 方式 B: 直接安装（需要网络访问 get.nextflow.io）
curl -s https://get.nextflow.io | bash
chmod +x nextflow
sudo mv nextflow /usr/local/bin/

# 更新到最新版
nextflow self-update

# 验证
nextflow -version   # 应显示 25.x
```

### 6. 验证所有依赖

```bash
echo "=== 环境检查 ==="
echo "conda:    $(conda --version)"
echo "mamba:    $(mamba --version 2>&1 | head -1)"
echo "java:     $(java -version 2>&1 | head -1)"
echo "nextflow: $(nextflow -version 2>&1 | grep version)"
```

---

## 二、项目部署

### 1. 拷贝项目到服务器

```bash
# 从 Windows 拷贝（假设已挂载）
cp -r /mnt/e/_工作/论文/lncRNA分析流程/lncrna-nf ~/lncrna-nf

# 或通过 scp
scp -r lncrna-nf/ user@server:~/lncrna-nf
```

### 2. 设置脚本权限

```bash
cd ~/lncrna-nf
chmod +x bin/*.py bin/*.R
```

### 3. 下载测试数据

测试数据使用 nf-core/test-datasets 的酵母数据（~15 MB），需预下载到本地以避免
Nextflow 运行时的网络问题。

```bash
cd ~/lncrna-nf

# 方式 A: Python 下载工具（推荐，跨平台）
python bin/download_references.py --target test --outdir tests/data

# 通过 SOCKS5 代理下载
python bin/download_references.py --target test --outdir tests/data \
    --proxy socks5h://127.0.0.1:1080 --insecure

# 方式 B: Shell 脚本（仅 Linux）
bash tests/download_test_data.sh --proxy socks5h://127.0.0.1:1080
```

下载完成后目录结构：

```
tests/data/
├── reference/
│   ├── genome.fasta              (234 KB, 酵母基因组)
│   ├── genes_with_empty_tid.gtf.gz (10 KB, GTF 注释)
│   └── transcriptome.fasta       (156 KB, 转录组)
└── fastq/
    ├── SRR6357070_1.fastq.gz     (2.2 MB, control rep1)
    ├── SRR6357070_2.fastq.gz
    ├── SRR6357072_1.fastq.gz     (2.1 MB, control rep2)
    ├── SRR6357072_2.fastq.gz
    ├── SRR6357076_1.fastq.gz     (2.3 MB, treatment rep1)
    └── SRR6357076_2.fastq.gz
```

---

## 三、运行测试

### Track A: 已知 lncRNA 定量

```bash
cd ~/lncrna-nf
nextflow run main.nf -profile test_known_local,conda --outdir test_results_known
```

成功后输出：

```
test_results_known/
├── qc/fastp/                          # QC 报告
├── alignment/star/                    # STAR 比对结果
├── quantification/salmon/             # Salmon 定量
├── differential_expression/           # DESeq2 差异分析
│   ├── deseq2_results.tsv
│   ├── deseq2_volcano_plot.pdf
│   ├── deseq2_heatmap.pdf
│   ├── deseq2_pca_plot.pdf
│   └── deseq2_normalized_counts.tsv
└── pipeline_info/                     # 运行报告
```

### Track B: 新 lncRNA 发现

```bash
nextflow run main.nf -profile test_novel_local,conda --outdir test_results_novel
```

---

## 四、已踩坑和解决方案

### 4.1 Nextflow 不支持 SOCKS5 代理

**现象**：`WARN: Not a valid HTTP proxy: 'socks5h://127.0.0.1:1080'`

**原因**：Nextflow 的 Java HTTP 客户端仅支持 HTTP/HTTPS 代理，不识别 SOCKS5 协议。

**影响**：
- Nextflow 自身无法下载远程文件（远程 URL 的 input/genome/gtf 会失败）
- 不影响 conda 环境创建（mamba 用自己的 libcurl，支持 SOCKS5）
- 不影响本地文件

**解决**：
1. 预下载所有远程文件到本地（`tests/download_test_data.sh`）
2. 使用 `test_known_local` / `test_novel_local` profile（本地路径）
3. 配置 `.condarc` 让 mamba 走 SOCKS5 代理

### 4.2 conda/mamba `--mkdir` 参数不兼容

**现象**：`conda: error: unrecognized arguments: --mkdir`

**原因**：Nextflow 24.x 传递的 `--mkdir` 参数在新版 conda 26.x 和 mamba 中已被移除。

**解决**：升级 Nextflow 到 25.x（`nextflow self-update`），该版本移除了 `--mkdir`。

### 4.3 STAR 不支持 gzipped GTF

**现象**：`Fatal INPUT FILE error, no exon lines in the GTF file: xxx.gtf.gz`

**原因**：STAR 的 `--sjdbGTFfile` 不支持直接读取 `.gtf.gz` 文件。

**解决**：在 `main.nf` 中添加 `GUNZIP_GTF` 进程，流程入口统一解压。

### 4.4 Salmon `--validateMappings` 仅限 quasi-mapping 模式

**现象**：`unrecognised option '--validateMappings'`

**原因**：pipeline 使用 alignment-based 模式（`-a`），该模式不支持 `--validateMappings`。

**解决**：
- `conf/modules.config` 中移除 SALMON_QUANT 的 `--validateMappings`
- `quantify_salmon.nf` 中将 `-t $index/seq.bin` 改为 `-t $transcripts`

### 4.5 R 脚本 `strsplit` 正则兼容性

**现象**：TXIMPORT 报 `Error: No quant.sf files found`，但文件实际存在。

**原因**：`extract_lncrna_counts.R` 中 `strsplit(x, "[,\\s]+")` 的 `\\s` 在某些 R
conda 环境中不识别为空白字符，导致空格分隔的目录名没有被正确分割。

**解决**：将 `"[,\\s]+"` 改为 `"[, \\t]+"` 避免依赖 `\s` 简写。

### 4.6 测试 GTF 含空 transcript_id

**现象**：StringTie 报 `Error: no valid ID found for GFF record`

**原因**：nf-core 测试数据 `genes_with_empty_tid.gtf.gz` 故意包含 `transcript_id ""`
的记录，StringTie 不容忍空 ID。真实 GENCODE/Ensembl GTF 不会有此问题。

**解决**：`GUNZIP_GTF` 进程中添加 awk 清洗逻辑——gene 行去除空 `transcript_id` 属性，
非 gene 行丢弃空 `transcript_id` 的记录。

### 4.7 Nextflow `useMamba` 配置

**说明**：`nextflow.config` 的 conda profile 中配置了 `conda.useMamba = true`，
确保 Nextflow 使用 mamba 而非 conda 来创建环境（更快且兼容新版 conda）。

### 4.8 编码潜力工具 conda 兼容性

**现象**：Track B 的 5 个编码潜力评估工具中，部分无法通过 conda 安装。

| 工具 | conda 安装 | 问题 |
|------|-----------|------|
| CPAT | `bioconda::cpat=3.0.5` | 安装成功但运行时静默失败 |
| CPC2 | `bioconda::cpc2=1.0.1` | 可安装，待验证 |
| FEELnc | `bioconda::feelnc=0.2.1` | **不存在于 conda 通道** |
| LncFinder | `r-lncfinder=1.1.5` | **不存在于 conda 通道** |
| PLEK | `bioconda::plek=1.2` | Python 3.11+ 不兼容（`open(f, 'rU')` 已移除） |

**解决**：
- 测试阶段：设置 `skip_coding_potential = true` 跳过整个模块
- 正式分析：使用 Docker/Singularity profile，容器镜像内工具版本固定、兼容性好
- 如需 conda 环境：可用 `proxychains mamba create ...` 手动预装，或手动通过
  pip/R 安装到已有 conda env 中

### 4.9 DESeq2 基因数过少时离散度拟合失败

**现象**：`all gene-wise dispersion estimates are within 2 orders of magnitude`

**原因**：测试数据只有 2 个基因通过过滤，DESeq2 无法拟合 mean-dispersion 曲线。
真实数据集有上千基因不会出现此问题。

**解决**：`run_deseq2.R` 中添加 tryCatch 回退逻辑，使用 gene-wise estimates
替代 parametric fit（符合 DESeq2 官方建议）。

### 4.10 mamba 创建空壳 conda 环境

**现象**：conda 环境目录存在但为空，Nextflow 认为已创建而跳过安装。

**原因**：mamba SSL 下载失败时创建了目录但未安装任何包。

**解决**：手动删除空壳目录后重新安装：
```bash
rm -rf /home/sz/lncrna-nf/work/conda/env-<hash>
mamba create --yes --prefix /home/sz/lncrna-nf/work/conda/env-<hash> <packages>
```

---

## 五、代理环境速查表

| 组件 | 支持 SOCKS5 | 配置方式 |
|------|------------|---------|
| **curl** | 原生支持 | `curl --proxy socks5h://...` |
| **mamba/conda** | 通过 libcurl 支持 | `~/.condarc` 的 `proxy_servers` |
| **Nextflow (Java)** | 不支持 | 预下载远程文件到本地 |
| **wget** | 不支持 | 改用 curl |
| **pip** | 不直接支持 | 通过 `PIP_PROXY` 或 `proxychains` |
