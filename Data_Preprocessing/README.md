# Data Preprocessing — 宏基因组数据预处理

营养级传递（Trophic transfer）项目分析流程的**数据预处理模块**：
双端宏基因组测序数据的 **fastp 质控** 与 **bowtie2 去宿主**。

## 流程概览

```
raw paired-end reads (*_1.fastq.gz / *_2.fastq.gz)
        │
        ▼  fastp_qc.sh         质控: 去接头 + 质量/长度过滤
QC reads (*_R1.clean.fastq.gz / *_R2.clean.fastq.gz) + JSON/HTML 报告
        │
        ▼  bowtie2_dehost.sh   比对宿主基因组, 去除宿主来源 reads
clean reads (*_R1.host_removed.fastq.gz / *_R2.host_removed.fastq.gz)
        │                        + host_mapping_stats.tsv 宿主比对率统计
        ▼
下游分析 (Kraken2/Bracken 分类、组装等)
```

## 目录结构

```
Data_Preprocessing/
├── README.md              # 本说明文件
├── environments.md        # 软件版本与环境记录
├── fastp_qc.sh            # 步骤1: fastp 质控（批量并行）
└── bowtie2_dehost.sh      # 步骤2: bowtie2 去宿主（批量并行）
```

## 依赖软件

| 工具 | 版本* | 用途 | 本服务器 conda 环境 |
|------|-------|------|-------------------|
| fastp | 0.23.4 | 质控 | `fastp` |
| bowtie2 | 2.5.5 | 去宿主比对 | `HUMAnN3` |
| samtools | 1.24 | 比对统计 | `HUMAnN3` |
| GNU parallel | 20240122 | 批量并行（可选，缺失时自动串行） | `Biosoft` |
| python3 | 3.6+ | 汇总统计表（可选） | 系统自带 |

\* 版本为本服务器实际运行版本，详见 [environments.md](environments.md)。

## 使用方法

### 步骤 1: fastp 质控

```bash
conda activate fastp

bash fastp_qc.sh -i /path/to/rawdata -o /path/to/01_fastp_qc -t 16 -j 10
```

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-i, --input` | 原始双端数据目录（必需） | — |
| `-o, --output` | 输出目录 | `./01_fastp_qc` |
| `-t, --threads` | fastp 单样本线程数 | 16 |
| `-j, --jobs` | 并行样本数（内存/IO 平衡） | 10 |
| `-1, --suffix1` | R1 文件后缀 | `_1.fastq.gz` |
| `-2, --suffix2` | R2 文件后缀 | `_2.fastq.gz` |
| `-f, --force` | 强制覆盖已有输出 | 跳过已完成样本 |

**质控阈值**（脚本顶部变量区可改）：`-q 20`（合格碱基 Phred≥20）、`-u 40`（未达标碱基≤40%）、`--length_required 50`（最短 50 bp）。

**输出**：
- `{sample}_R1.clean.fastq.gz` / `{sample}_R2.clean.fastq.gz` — 质控后 reads
- `{sample}.json` / `{sample}.html` — fastp 报告
- `logs/{sample}.fastp.log` — 运行日志
- `fastp_qc_summary.tsv` — 全部样本 QC 汇总表（总 reads、Q20/Q30、GC、重复率等）

```bash
# 整体 QC 报告（可选，需安装 MultiQC）
multiqc -o /path/to/01_fastp_qc/multiqc /path/to/01_fastp_qc
```

### 步骤 2: bowtie2 去宿主

```bash
conda activate HUMAnN3

bash bowtie2_dehost.sh -i /path/to/01_fastp_qc -o /path/to/02_dehost \
    --host_index /path/to/host_genome_prefix -t 16 -j 10
```

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-i, --input` | fastp 输出目录（必需） | — |
| `--host_index` | 宿主 bowtie2 索引前缀（**必需**） | — |
| `-o, --output` | 输出目录 | `./02_dehost` |
| `-t, --threads` | bowtie2 单样本线程数 | 16 |
| `-j, --jobs` | 并行样本数 | 10 |
| `-1/-2, --suffix1/2` | 输入 R1/R2 后缀 | `_R1.clean.fastq.gz` / `_R2.clean.fastq.gz` |
| `-f, --force` | 强制覆盖已有输出 | 跳过已完成样本 |

**宿主索引准备**（脚本仅参数化，需自行构建）：

```bash
# 下载宿主参考基因组 fasta 后构建索引
bowtie2-build /path/to/host_genome.fna /path/to/host_genome_prefix
```

**输出**：
- `{sample}_R1.host_removed.fastq.gz` / `{sample}_R2.host_removed.fastq.gz` — 去宿主后 reads（下游分析输入）
- `logs/{sample}.flagstat.txt` — samtools flagstat 比对统计
- `logs/{sample}.bowtie2.log` — bowtie2 运行日志
- `host_mapping_stats.tsv` — 宿主比对率汇总表（样本、总 reads、宿主比对 reads、比对率 %）

### 文件命名兼容

输入文件后缀可通过 `-1/-2` 参数适配不同命名习惯：

```bash
# 标准命名: Sample1_1.fastq.gz / Sample1_2.fastq.gz（默认值，无需指定）
bash fastp_qc.sh -i /path/to/rawdata -o /path/to/01_fastp_qc

# 其他命名: AirX1_1.fq.gz / AirX1_2.fq.gz
bash fastp_qc.sh -i /path/to/air_data -o /path/to/01_fastp_qc -1 "_1.fq.gz" -2 "_2.fq.gz"
```

## 其他说明

- **断点续跑**：脚本默认跳过输出已齐全的样本，中断后重跑同一命令即可续跑；`-f` 可强制全部重跑
- **仅支持双端数据**：R2 缺失的样本会给出警告并跳过
- **宿主比对率**：汇总表记录每个样本的宿主污染比例，可用于评估去宿主效果；若比对率异常偏高，请核对宿主基因组是否匹配样本物种
- **并行度建议**：`-j` 与 `-t` 的乘积不宜超过服务器总线程数（本服务器 80 线程，默认 10×16 已接近上限；内存密集时可降低 `-j`）

## TODO

- [x] License: MIT（见仓库根目录 [LICENSE](../LICENSE)）
- [x] 已核对：无密码/token/账号凭据，仅含服务器文件路径与环境名
