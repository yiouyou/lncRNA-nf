# lncrna-nf 流程详解

本文档面向有基本生信基础的研究者，详细解释流程每一步的目的、原理和实现。

---

## 整体架构

```
                            ┌─ Track A (已知 lncRNA 定量) ─── Salmon ─── DESeq2
 FASTQ → QC → 比对 ────────┤
                            └─ Track B (新 lncRNA 发现) ─── 装配 ─── 编码潜力评估 ─── DESeq2
```

两条路线共享前端（QC + 比对），后端各有分工：

| | Track A (known) | Track B (novel) |
|---|---|---|
| **适用场景** | 人/小鼠等有 GENCODE 注释的物种 | 农业/非模式生物，注释不完整 |
| **核心目标** | 定量已知 lncRNA 的表达 + 差异分析 | 从头发现新 lncRNA + 编码潜力验证 + 差异分析 |
| **定量方法** | Salmon（转录本级别，精度高） | featureCounts（基因级别，适配新注释） |
| **独有步骤** | tximport lncRNA 过滤 | StringTie 装配 → GffCompare → 5 工具投票 → FEELnc 分类 |

---

## 公共步骤

### Step 0: GTF 预处理 (GUNZIP_GTF)

**做什么**：解压 `.gtf.gz` 文件，同时清理格式异常的记录。

**为什么需要**：
- STAR、StringTie 等工具不支持直接读取压缩 GTF
- 部分 GTF 文件（如 Ensembl）包含 `transcript_id ""` 的空记录，StringTie 会报错
- 在流程入口统一处理一次，避免下游每个工具各自处理

**处理逻辑**：
- gene 行有 `transcript_id ""`：保留行但删除该属性（gene 本身不需要 transcript_id）
- 非 gene 行有 `transcript_id ""`：丢弃（无效记录）
- 正常行：原样输出

### Step 1: 质控与修剪 (FASTP)

**做什么**：检查原始测序数据质量，去除低质量碱基和接头序列。

**为什么需要**：
- 测序仪产生的 reads 末端质量通常较差
- 接头(adapter)序列是人为引入的，比对时会造成错误匹配
- 低质量 reads 进入下游分析会增加噪音、降低灵敏度

**工具**：fastp v0.23.4

**关键参数**：
- `--qualified_quality_phred 20`：Phred 质量 < 20 的碱基被修剪（即错误率 > 1%）
- `--length_required 50`：修剪后长度 < 50 bp 的 reads 丢弃
- `--detect_adapter_for_pe`：自动检测双端测序接头

**输出**：
- 修剪后的 FASTQ（用于后续比对）
- JSON 报告（质量分布、GC 含量、接头比例等，供 MultiQC 汇总）

### Step 2: 比对到参考基因组

流程支持两种比对器，根据 `--aligner` 参数选择：

#### 方案 A: STAR (默认)

**做什么**：将 RNA-seq reads 比对到参考基因组，处理剪接事件（reads 跨越内含子）。

**为什么用 STAR**：
- RNA-seq 最广泛使用的比对器
- 速度快（利用 suffix array 索引）
- 精确处理已知和新的剪接位点
- 同时输出基因组坐标 BAM 和转录组坐标 BAM（后者直接用于 Salmon）

**两阶段**：

1. **建索引** (STAR_GENOMEGENERATE)
   - 将基因组 FASTA + GTF 注释编译为 STAR 专用索引
   - 只需运行一次，后续用 `--star_index` 跳过
   - 人类基因组需要约 30 GB 内存

2. **比对** (STAR_ALIGN)
   - 将修剪后的 reads 比对到索引
   - 输出 coordinate-sorted BAM（基因组比对结果）
   - 输出 transcriptome BAM（Track A 的 Salmon 量化需要）
   - 输出 Log.final.out（比对统计：唯一比对率、多重比对率等）

**关键参数**：
```
--quantMode TranscriptomeSAM        # 同时输出转录组 BAM
--outSAMtype BAM SortedByCoordinate  # 按坐标排序
--outFilterMultimapNmax 20           # 允许一条 read 最多比对到 20 个位置
--alignIntronMin 20                  # 最小内含子长度
--alignIntronMax 1000000             # 最大内含子长度（人类基因组）
```

#### 方案 B: HISAT2 (备选)

**什么时候用 HISAT2**：
- 内存不足以运行 STAR（HISAT2 只需约 8 GB，STAR 需要 30+ GB）
- HPC 集群上 STAR 索引构建超时

**与 STAR 的区别**：
- 基于 BWT/FM-index（更省内存）
- 速度略慢，但比对质量相当
- 不输出转录组 BAM（Track A 不能用 HISAT2 + Salmon 模式）

### Step 最终: MultiQC 汇总报告

**做什么**：收集所有工具的 QC 日志，生成一份交互式 HTML 报告。

**汇总内容**：
- **fastp**：每个样本的 reads 数、质量分布、GC 含量、接头比例
- **STAR/HISAT2**：唯一比对率、多重比对率、未比对率
- **Salmon**（Track A）：定量映射率

**为什么需要**：
- 单独查看每个样本的 QC 报告太分散
- MultiQC 将所有样本放在同一张图上，快速发现异常样本（如比对率异常低）

---

## Track A: 已知 lncRNA 定量

### Step 3A: Salmon 转录本定量

**做什么**：量化每个转录本的表达水平（TPM / counts）。

**为什么用 Salmon 而不是 featureCounts**：
- Salmon 使用概率模型分配多重映射 reads（EM 算法），对 lncRNA 这种高重复序列更准确
- featureCounts 只做简单的 read-gene 计数，遇到重叠区域会丢弃 reads
- Salmon 提供转录本级别的量化，通过 tximport 汇总到基因级别时有更好的统计特性

**两阶段**：

1. **建索引** (SALMON_INDEX)
   - 从基因组 + GTF 提取转录组序列（通过 gffread）
   - 构建 decoy-aware 索引（将基因组序列作为 "decoy"，防止基因间区 reads 错误比对到转录本）
   - 只需运行一次

2. **定量** (SALMON_QUANT)
   - 输入：STAR 输出的转录组 BAM（alignment-based 模式）
   - 输出：每个转录本的 TPM 和 raw counts
   - `-l A`：自动检测文库类型（链特异性方向）

### Step 4A: tximport + lncRNA 提取

**做什么**：
1. 将 Salmon 的转录本级别定量汇总到基因级别
2. 从所有基因中筛选出 lncRNA

**为什么需要 tximport**：
- Salmon 输出的是转录本级别的 counts
- DESeq2 通常在基因级别做差异分析
- tximport 在汇总时校正了转录本长度偏差（`countsFromAbundance="lengthScaledTPM"`）

**lncRNA 筛选**：
- 解析 GTF 中的 `gene_biotype` 属性
- 保留以下类型：`lncRNA, lincRNA, antisense, processed_transcript, sense_intronic, sense_overlapping`
- 输出 lncRNA-only 的 count 矩阵

### Step 5A: DESeq2 差异表达分析

**做什么**：比较不同条件（如处理 vs 对照）之间 lncRNA 的表达差异。

**为什么用 DESeq2**：
- 基于负二项分布模型，适合 RNA-seq count 数据（离散、右偏）
- 对小样本（2-3 个重复）有良好的经验贝叶斯收缩估计
- 自动处理 library size 差异（size factor normalization）

**分析流程**：

```
原始 counts → 过滤低表达基因 → 估计 size factors → 估计离散度 → Wald 检验 → 结果
```

1. **过滤**：至少 2 个样本有 ≥ 10 个 counts 的基因才保留
2. **归一化**：DESeq2 的 size factor（中位数比率法），校正测序深度差异
3. **离散度估计**：先估计每个基因的离散度，再通过所有基因拟合 mean-dispersion 曲线，最后收缩
4. **统计检验**：Wald 检验，输出 log2 fold change 和 adjusted p-value (BH 校正)

**显著性判定**：
- `padj < 0.05`（FDR 校正后的 p 值）
- `|log2FoldChange| > 1`（至少 2 倍表达变化）
- 两个阈值均可通过参数调整

**可视化输出**：
- **火山图**：X 轴 = log2FC，Y 轴 = -log10(padj)。右上角 = 显著上调，左上角 = 显著下调
- **热图**：Top 50 显著差异基因，Z-score 归一化后聚类，看样本分组
- **PCA 图**：方差稳定化转换(VST)后的前两个主成分，同一条件的样本应聚在一起

---

## Track B: 新 lncRNA 发现

### Step 3B: 转录本装配 (StringTie)

**做什么**：从比对结果中重建转录本结构，包括参考注释中没有的新转录本。

**为什么需要装配**：
- 非模式生物的基因组注释不完整，很多 lncRNA 没有被注释
- StringTie 通过 reads 的覆盖度和剪接信号推断转录本的外显子结构

**三阶段**：

#### 3B-1: 单样本装配 (STRINGTIE_ASSEMBLE)

每个样本独立装配：
```
stringtie sample.bam -G reference.gtf -o sample.stringtie.gtf
```

- `-G reference.gtf`：以参考注释为指导（guide-based assembly），不是从头装配
- 输出包含两类转录本：
  - 与参考匹配的已知转录本（标记为已知）
  - 参考中没有的新转录本（标记为 novel，前缀 MSTRG/STRG）

#### 3B-2: 跨样本合并 (STRINGTIE_MERGE)

将所有样本的装配结果合并成统一的转录本集合：
```
stringtie --merge -G reference.gtf -o merged.gtf *.stringtie.gtf
```

**为什么需要合并**：
- 同一个新转录本在不同样本中可能有略微不同的边界
- 合并后取最可靠的结构，形成统一坐标用于后续定量
- 低表达/单样本特异的转录本在合并时被过滤

#### 3B-3: 与参考比较 (GFFCOMPARE)

将合并后的 GTF 与参考注释逐转录本比较：
```
gffcompare -r reference.gtf -o gffcmp merged.gtf
```

**核心输出**：每个转录本获得一个 **class code**，表示它与参考注释的关系：

| Code | 含义 | 是否可能是 lncRNA |
|------|------|-------------------|
| `=` | 与参考完全匹配 | 否（已知） |
| `c` | 被参考转录本包含 | 否（已知的子集） |
| `j` | 新的剪接形式 | 可能（新异构体） |
| **`u`** | **基因间区（intergenic）** | **最可能** |
| **`i`** | **完全在内含子中** | **可能** |
| **`o`** | **与已知基因外显子重叠** | **可能** |
| **`x`** | **反义链重叠** | **可能** |

#### 3B-4: 新候选筛选 (FILTER_NOVEL)

从 GffCompare 结果中筛选可能是 lncRNA 的转录本：

**筛选标准**：
1. **Class code 过滤**：只保留 `u, i, o, x`（默认）
   - 这些是与已知蛋白编码基因无直接关系的转录本
   - `=` 和 `c` 是已知转录本，`j` 是已知基因的新异构体——都不是"新 lncRNA"
2. **长度过滤**：≥ 200 nt（默认）
   - lncRNA 的定义门槛是 200 nt（区分于 small RNA）
3. **外显子数过滤**：≥ 2 个外显子（默认）
   - 单外显子转录本很多是基因组 DNA 污染或未成熟 RNA
   - 多外显子证明经过了剪接加工

**同时提取 FASTA 序列**：根据基因组坐标拼接外显子序列，负链做反义互补。

### Step 4B: 编码潜力评估 (多工具投票)

**核心问题**：筛选出来的新转录本，哪些真的是非编码的（lncRNA），哪些实际上是蛋白编码基因？

**为什么用多工具投票**：
- 没有单一工具能 100% 准确区分编码和非编码 RNA
- 不同工具基于不同特征（ORF、k-mer、二级结构），有互补性
- 多数一致（majority voting）比任何单一工具更可靠
- 这是 lncRNA 研究领域的标准做法

> 当前默认启用 4 个工具（CPAT/CPC2/FEELnc/PLEK），LncFinder 因上游 R 包源码 bug 暂时禁用。架构上仍是 5 工具设计，恢复 LncFinder 只需 `--skip_lncfinder false`。

#### 4 个工具各做什么（LncFinder 已默认禁用）

| 工具 | 版本 | 方法 | 判定依据 | 默认启用 |
|------|------|------|---------|--------|
| **CPAT** | 3.0.5 | 逻辑回归 | ORF 长度 + Fickett score（密码子使用偏好）+ hexamer 频率 | ✅ |
| **CPC2** | 1.0.1 | SVM | ORF 质量 + 蛋白序列同源性 + Fickett score | ✅ |
| **FEELnc** | 0.2.1 | 随机森林 | 多维序列特征（k-mer、GC 含量、ORF、剪接信号等） | ✅ |
| **PLEK** | 1.2 | SVM | k-mer 使用模式（无需训练数据，物种无关） | ✅ |
| **LncFinder** | 1.1.5 | SVM | k-mer 频率 + 二级结构能量 | ❌ 上游 R 包源码 bug，详见 [docs/RESOURCES.md](RESOURCES.md#lncfinder-状态) |

**每个工具的判定逻辑**：
- CPAT：ORF 概率 < cutoff → 非编码。cutoff 来自物种 `<Species>_cutoff.txt`（如 human=0.364），未提供时回退到 0.5。
- CPC2：分类标签 = "noncoding" → 非编码
- FEELnc：分类标签 = "noncoding" → 非编码
- PLEK：分类标签包含 "Non" → 非编码
- LncFinder（如启用）：分类标签 = "noncoding" → 非编码

#### 投票决策

```python
noncoding_votes = sum(每个工具是否判定为 noncoding)
pass_voting = (noncoding_votes >= min_vote)  # 默认 min_vote = 2（4 工具时占 50%）
```

即：**4 个工具中至少 2 个认为是非编码的，才通过投票。** 如重新启用 LncFinder，可同时设 `--min_vote 3` 恢复严格度。

#### Pfam 排除（可选但推荐）

通过投票的转录本，再用 HMMER 扫描 Pfam 蛋白结构域数据库：

```
候选转录本 → TransDecoder 翻译 → hmmscan 搜索 Pfam-A → 有蛋白结构域？→ 排除
```

**原理**：如果一个转录本能翻译出具有已知蛋白结构域的序列，它很可能是蛋白编码基因。

**最终判定**：
```
is_lncRNA = 通过投票 AND 无 Pfam 命中
```

#### UpSet 图

可视化 5 个工具的一致性：哪些转录本被哪些工具的组合共同判定为非编码。用于评估工具间的一致程度。

### Step 5B: lncRNA 分类 (FEELnc Classifier)

**做什么**：将确认的 lncRNA 按照与最近蛋白编码基因的位置关系分类。

**分类体系**：

| 类别 | 含义 | 调控意义 |
|------|------|---------|
| **Intergenic** | 位于两个基因之间 | 可能通过增强子/启动子顺式调控 |
| **Genic sense** | 与已知基因外显子重叠（同链） | 可能参与转录调控 |
| **Genic antisense** | 与已知基因外显子重叠（反义链） | 典型的反义调控 |
| **Intronic sense** | 在已知基因内含子中（同链） | 可能影响剪接 |
| **Intronic antisense** | 在已知基因内含子中（反义链） | 可能影响宿主基因表达 |

**为什么重要**：lncRNA 的功能机制与它相对于蛋白编码基因的位置密切相关，分类有助于后续功能研究的方向选择。

### Step 6B: 定量与差异分析

#### featureCounts 计数

**为什么 Track B 不用 Salmon**：
- Salmon 需要预建的转录本索引
- Track B 的新 lncRNA 注释是流程中动态生成的，无法预建索引
- featureCounts 直接从 BAM 和 GTF 计数，适合动态注释

```
featureCounts -a confirmed_lncrna.gtf -o gene_counts.txt -T {CPUs} *.bam
```

**关键参数**：
- `-p --countReadPairs`：双端测序按 fragment（片段对）计数
- `-B`：只计数两端都比对上的 read pair
- `-C`：丢弃嵌合 reads（两端比对到不同染色体）
- `-s 2`：反链特异性计数（根据建库方法调整）

#### DESeq2 差异分析

与 Track A 相同，但输入是 featureCounts 的 count matrix 而非 tximport object。

---

## 设计决策说明

### 为什么用两条路线而不是一条

| 考虑 | Track A | Track B |
|------|---------|---------|
| 注释质量 | GENCODE 注释完整 | 注释不完整，需要发现新转录本 |
| 定量精度 | Salmon 概率模型更准确 | 只能用 featureCounts（注释动态生成） |
| 计算量 | 较轻（跳过装配+编码潜力） | 较重（装配 + 5 工具评估） |
| 适用物种 | 人/小鼠 | 任意物种 |

### 为什么用 5 个工具投票而不是只用一个

单一工具的准确率约 85-90%，5 工具投票可提升到 95%+：
- 假阳性控制：要求多数一致，减少单个工具的误判
- 互补性：基于不同特征的工具犯不同类型的错
- 可追溯：UpSet 图清楚展示每个 lncRNA 被哪些工具支持

### 为什么 lncRNA 筛选标准是 200 nt + 2 外显子

- **200 nt**：国际通行标准，区分 lncRNA 和 small RNA（miRNA ~22 nt, snoRNA ~70 nt）
- **2 外显子**：单外显子转录本中 70%+ 是 DNA 污染或转录噪音，2 外显子要求证明了 RNA 经过剪接加工

### 为什么 Pfam 排除放在投票之后

投票通过 → Pfam 排除，这个顺序的原因：
1. Pfam 扫描计算量大（需要 ORF 翻译 + HMM 搜索）
2. 先用快速的序列特征投票过滤掉大部分编码 RNA
3. 再对通过投票的少量候选做精确的蛋白结构域检查
4. 这样计算效率最高

---

## 参数调优建议

### 测试数据 vs 真实数据

| 参数 | 测试值 | 真实数据建议值 | 说明 |
|------|--------|--------------|------|
| `min_vote` | 1 | **2** | 默认 2（4 工具，LncFinder 禁用）；启用 LncFinder 时建议 3 |
| `min_transcript_length` | 100 | **200** | 200 nt 是 lncRNA 的定义标准 |
| `min_exon_count` | 1 | **2** | 单外显子假阳性高 |
| `deseq2_fdr` | 0.1 | **0.05** | 测试数据少需要宽松；正式分析用标准阈值 |
| `deseq2_lfc` | 0.5 | **1.0** | 2 倍变化是常用标准 |
| `skip_coding_potential` | true | **false** | 正式分析必须开启 |

### 物种特异模型

非人类物种建议提供 CPAT 物种特异模型（通过 `--cpat_hexamer` + `--cpat_model`），否则使用 Human 默认模型可能导致误判。可用物种模型见 `docs/download_guide.md`。
