# Read_analysis — 软件环境记录

> 记录本模块脚本运行时的软件版本与数据库，确保分析可重复。
> 记录日期: 2026-12-24

## 本服务器（CentOS 8, 80 线程, 503 GB 内存）

| 脚本 | 软件 | 版本 | Conda 环境 |
|------|------|------|-----------|
| `ARG_VFG_annotation.sh` | ARGs-OAP | 3.2.4 | `args_oap` |
| `ARG_VFG_annotation.sh` | bwa / diamond / blastn | 环境自带 | `args_oap` |
| `ARG_mechanism_risk.sh` | python3 + pandas | 1.1.5 | `mobileOG`（或任意含 pandas 的环境） |
| `Taxonomy_annotation.sh` | Kraken2 | 2.1.3 | `Kraken2` |
| `Taxonomy_annotation.sh` | Bracken | 2.9 | `Kraken2` |
| `Taxonomy_annotation.sh` | kreport2mpa.py / combine_bracken_outputs.py | KrakenTools | `Kraken2` |
| `Strain_annotation.sh` | MetaPhlAn | 4.2.4 | `metaphlan4` |
| `Strain_annotation.sh` | StrainPhlAn | 4.2.4 | `metaphlan4` |
| `Strain_annotation.sh` | sample2markers.py | 4.2.4 | `metaphlan4` |
| `Strain_annotation.sh` | bowtie2 / samtools | 2.5.4 / 1.20 | `metaphlan4` |
| 各脚本（批量并行） | GNU parallel | 20240122（需 ≥ 20180722，支持 `--halt`） | `Biosoft` |
| 各脚本（内嵌辅助） | python3 | 3.6+ | 系统自带 |

## 使用前激活环境

```bash
# ARG/VFG reads 注释（ARGs-OAP）
conda activate args_oap

# ARG 机制/风险注释（需 pandas）
conda activate mobileOG

# 物种注释（Kraken2 + Bracken）
conda activate Kraken2

# 菌株注释（MetaPhlAn + StrainPhlAn）
conda activate metaphlan4

# GNU parallel（可选）
conda activate Biosoft
```

> 脚本本身不硬编码 conda 环境名（保持跨平台通用性），
> 请根据实际环境自行安装/激活上述工具。
> 未检测到 GNU parallel 时脚本会自动退化为串行执行。

## 数据库清单

| 用途 | 路径 | 备注 |
|------|------|------|
| ARG 注释（SARG） | ARGs-OAP 包内置 `sarg.fasta` | 默认数据库，首次运行自动建索引 |
| VFG 注释（VFDB） | `/mnt/LONG/Database/VFDB/ForARGs_oap/VFDBsetB.fa` | 已用 `args_oap make_db` 构建 diamond + BLAST 索引 |
| VFG 结构层级 | `/mnt/LONG/Database/VFDB/ForARGs_oap/structure.txt` | 列名即输出层级名（VF_gene_id/symbol/category） |
| ARG 风险排序表 | `/mnt/LONG/Database/SARGv3.2.1-S/ARGriskRank/riskranking_20220927_rankI_225.txt` | variant/rank(I-IV)/Mechanism.group 等列（Zhang et al. 2021） |
| Kraken2 物种分类 | `/mnt/LONG/Database/Kraken2/` | 标准库，hash.k2d 约 **72 GB**（单进程需等量内存） |
| MetaPhlAn/StrainPhlAn | `/mnt/LONG/Database/Metaphlan4/ChocoPhlAn_vJan25/` | 含 `mpa_latest` 指针、`mpa_vJan25_CHOCOPhlAnSGB_202503`（bt2l 索引 6.7 GB + pkl 标记库 164 MB） |

## 其他环境（其他服务器/个人电脑）

建议通过 conda 一键创建同等环境：

```bash
conda create -n read_analysis -c bioconda -c conda-forge \
    args_oap=3.2.4 kraken2=2.1.3 bracken=2.9 metaphlan=4.2.4 strainphlan=4.2.4 \
    bowtie2=2.5.4 samtools=1.20 parallel=20240122
```

> ARGs-OAP 与 MetaPhlAn/StrainPhlAn 建议分开建环境避免依赖冲突。

## 关键参数记录（与论文分析一致）

| 步骤 | 参数 |
|------|------|
| ARGs-OAP stage_one | 16S E-value 1e-10；细胞标记 E-value 3 / 一致性 45%（工具默认） |
| ARGs-OAP stage_two | `--e 1e-7 --id 80 --qcov 75 --length 25`（工具默认） |
| Kraken2 | `--confidence 0`，`--threads 40` |
| Bracken | `-r 150 -l S/G`（读长与库的 kmer_distrib 匹配） |
| MetaPhlAn | `--nproc 32 -t rel_ab_w_read_stats`（含覆盖度与 reads 数统计） |
| StrainPhlAn | `--print_clades_only` 列分支后按 `-c` 指定分支建树 |
| ARG 机制/风险注释 | 左连接: 丰度表 gene ↔ 风险表 variant，注释 Mechanism.group / rank |

## 内存/资源注意

- **Kraken2**：数据库整载入内存（约 72 GB/进程），503 GB 内存建议 `-j 2~4`
- **MetaPhlAn**：bowtie2 索引约 6.7 GB，单进程约 16 GB，`-j 2` 起步
- **ARGs-OAP stage_one**：逐文件串行处理（本项目 180 文件约数天），建议 nohup 后台运行
