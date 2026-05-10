# 数据库与模型下载指南

lncrna-nf 不会自动随流程附带大型数据库与物种模型。本文档说明如何获取所有外部资源，以及在国内网络环境下的镜像方案。

---

## 一键下载

`bin/download_references.py` 是统一入口：

```bash
python bin/download_references.py --list                          # 列出所有 target
python bin/download_references.py --target arabidopsis            # 下载拟南芥参考
python bin/download_references.py --target pfam                   # Pfam-A.hmm + 自动 hmmpress
python bin/download_references.py --target cpat_models            # CPAT 官方模型 (human/mouse/fly/zebrafish)
python bin/download_references.py --target plant_models           # 植物模型 (含拟南芥)
python bin/download_references.py --target all --mirror cn        # 全部，国内镜像
```

下载内容默认保存到 `./refs/`，已通过 `.gitignore` 排除。

---

## 资源清单

| target | Track | 大小 | 说明 |
|---|---|---|---|
| `test` | A+B | ~15 MB | 酵母测试数据（CI/烟雾测试用）|
| `human` | A | ~4 GB | GENCODE v47 GRCh38 |
| `mouse` | A | ~3 GB | GENCODE M36 GRCm39 |
| `arabidopsis` | B | ~45 MB | TAIR10（Ensembl Plants r59）|
| `sorghum` | B | ~220 MB | Ensembl Plants r59 |
| `pfam` | B | ~1.5 GB | Pfam-A.hmm；下载后自动 `hmmpress` |
| `cpat_models` | B | ~500 KB | 官方 4 物种（human/mouse/fly/zebrafish）|
| `plant_models` | B | ~150 KB | xuechantian/Plant-LncRNA-pipline 训练 |

---

## CPAT 物种支持

CPAT 官方仓库 [`liguowang/cpat`](https://github.com/liguowang/cpat) 仅提供 4 个预训练模型：

| 物种 | hexamer 表 | logit 模型 | cutoff |
|---|---|---|---|
| human     | `Human_Hexamer.tsv`     | `Human_logitModel.RData`     | `Human_cutoff.txt` (≈0.364) |
| mouse     | `Mouse_Hexamer.tsv`     | `Mouse_logitModel.RData`     | `Mouse_cutoff.txt` |
| fly       | `fly_Hexamer.tsv`       | `Fly_logitModel.RData`       | `fly_cutoff.txt` |
| zebrafish | `zebrafish_Hexamer.tsv` | `Zebrafish_logitModel.RData` | `zebrafish_cutoff.txt` |

> ⚠️ **大小写陷阱**：zebrafish/fly 的 hexamer 文件名是小写，logitModel 是 TitleCase。`download_references.py` 已按官方命名保存，请勿手动重命名。

### 拟南芥 / 植物

CPAT 官方**没有**植物模型。我们使用社区训练的 pan-plant 模型（已被多篇植物 lncRNA 论文采用）：

- 来源：[xuechantian/Plant-LncRNA-pipline](https://github.com/xuechantian/Plant-LncRNA-pipline)
- 文件：`Plant_Hexamer.tsv` + `Plant_logitModel.RData`
- 无 cutoff 文件 → `voting_filter.py` 自动回退到 `0.5`

```bash
python bin/download_references.py --target plant_models --mirror cn
```

运行流程（推荐：用 `--cpat_species` 自动解析模型路径）：

```bash
nextflow run main.nf --mode novel \
    --genome_fasta refs/arabidopsis/genome.fa \
    --gtf refs/arabidopsis/annotation.gtf \
    --cpat_species plant \
    --pfam_db      refs/pfam/Pfam-A.hmm \
    --input samplesheet.csv -profile conda
```

`--cpat_species` 会从 `${projectDir}/refs/cpat_models/` 自动选取对应文件名（可用 `--cpat_models_dir <path>` 指向其它位置）。也可用显式路径覆盖：

```bash
--cpat_hexamer refs/cpat_models/Plant_Hexamer.tsv \
--cpat_model   refs/cpat_models/Plant_logitModel.RData
```

如需训练拟南芥专属模型（而非 pan-plant），用 TAIR10 CDS + CANTATAdb/GreeNC lncRNA：

```bash
make_hexamer_tab.py -c CDS.fa -n lncRNA.fa > Athaliana_Hexamer.tsv
make_logitModel.py  -x Athaliana_Hexamer.tsv -c CDS.fa -n lncRNA.fa -o Athaliana
```

---

## Pfam 数据库

```bash
python bin/download_references.py --target pfam
# 自动执行：
# 1. 从 EBI 下载 Pfam-A.hmm.gz（~1.5 GB）
# 2. gunzip
# 3. hmmpress -f Pfam-A.hmm  → 生成 .h3m / .h3i / .h3f / .h3p
```

> 流程内的 `PFAM_PREPARE` 进程也会幂等地检查并构建索引，因此下载脚本失败重跑是安全的。

国内下载实测：EBI 的 HTTPS（CloudFront）从中国通常 2–5 MB/s，整体 10–30 分钟可完成。

---

## 国内镜像（`--mirror cn`）

下载脚本对 GitHub raw 资源（CPAT/plant 模型）支持镜像加速：

| 资源 | 主路径 | 备用 |
|---|---|---|
| GitHub raw | `cdn.jsdelivr.net/gh/...`（jsDelivr CDN）| `mirror.ghproxy.com/...`（自动重试）|
| Pfam | `ftp.ebi.ac.uk` HTTPS | — |
| GENCODE | `ftp.ebi.ac.uk` HTTPS | — |
| Ensembl Plants | `ftp.ensemblgenomes.org` | — |

```bash
python bin/download_references.py --target cpat_models --mirror cn
```

如仍受网络限制，使用 SOCKS5 代理：

```bash
python bin/download_references.py --target cpat_models --proxy socks5h://127.0.0.1:1080
```

---

## LncFinder 状态

LncFinder 在测试中遇到两个**未解决**的问题：

1. R 依赖版本与 Bioconda 通道不兼容
2. 上游 R 包源码 bug，AI 修复后仍然报错

因此 `params.skip_lncfinder = true` 已设为默认。投票工具数从 5 → 4，`min_vote` 默认从 3 → 2 以保持 ≥50% 一致性。

模块代码（`modules/local/lncfinder/main.nf`）保留以便未来上游修复后恢复。如要强行启用：

```bash
nextflow run main.nf --skip_lncfinder false --min_vote 3 ...
```

---

## 缓存目录

通过 `--cache_dir` 统一管理 conda 环境缓存与 singularity 镜像缓存：

```bash
nextflow run main.nf --cache_dir /shared/lncrna-cache ...
```

默认指向 `${projectDir}/.cache/`，已通过 `.gitignore` 排除。
