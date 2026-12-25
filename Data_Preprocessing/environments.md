# Data_Preprocessing — 软件环境记录

> 记录本模块脚本运行时的软件版本，确保分析可重复。
> 记录日期: 2026-12-24

## 本服务器（CentOS 8, 80 线程, 503 GB 内存）

| 工具 | 版本 | Conda 环境 | 用途 |
|------|------|-----------|------|
| fastp | 0.23.4 | `fastp` | 双端测序数据质控（`fastp_qc.sh`） |
| bowtie2 | 2.5.5 | `HUMAnN3` | reads 比对宿主基因组（`bowtie2_dehost.sh`） |
| samtools | 1.24 | `HUMAnN3` | 比对结果统计（flagstat） |
| GNU parallel | 20240122 | `Biosoft` | 样本批量并行处理 |
| python3 | 3.6.8 | 系统自带 | fastp JSON 汇总表生成（可选） |

## 使用前激活环境

```bash
# 运行 fastp_qc.sh 前
conda activate fastp

# 运行 bowtie2_dehost.sh 前
conda activate HUMAnN3

# 需要 GNU parallel 时
conda activate Biosoft   # 或使用系统自带 parallel
```

> 脚本本身不硬编码 conda 环境名（保持跨平台通用性），
> 请根据实际环境自行安装/激活上述工具。
> 未检测到 GNU parallel 时脚本会自动退化为串行执行。

## 其他环境（其他服务器/个人电脑）

建议通过 conda 一键创建同等环境：

```bash
conda create -n preprocess -c bioconda -c conda-forge \
    fastp=0.23.4 bowtie2=2.5.5 samtools=1.24 parallel=20240122
```

## 宿主参考基因组

去宿主步骤需要宿主（昆虫）基因组的 bowtie2 索引，由使用者自行准备：

```bash
# 下载宿主参考基因组后构建索引（示例）
bowtie2-build /path/to/host_genome.fna /path/to/host_genome_prefix
```

本项目宿主基因组下载链接列表见项目数据目录 `insect_genomes/host_genomes.txt`（NCBI GenBank）。
