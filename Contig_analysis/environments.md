# Contig_analysis — 软件环境记录

> 记录本模块脚本运行时的软件版本与数据库，确保分析可重复。
> 记录日期: 2026-12-24

## 本服务器（CentOS 8, 80 线程, 503 GB 内存）

| 脚本 | 软件 | 版本 | Conda 环境 |
|------|------|------|-----------|
| `Megahit_assembly.sh` | MEGAHIT | 1.2.9 | `megahit` |
| `Quast_assembly_qc.sh` | QUAST | 5.2.0 | `quast` |
| `Contig_ARG_VFG_annotation.sh` | BLAST (blastn) | 2.15.0+ | `args_oap` |
| `Plasflow_plasmid_prediction.sh` | PlasFlow | 1.1.0 | `plasflow` |
| `Plasflow_plasmid_prediction.sh` | R | 3.3.2 | `plasflow` |
| `Plascad_plasmid_classification.sh` | PlasCAD | 1.17 | `Plascad` |
| `Plascad_plasmid_classification.sh` | blastp / prodigal / hmmsearch | (环境自带) | `Plascad` |
| `MobileOG_MGE_annotation.sh` | prodigal | 2.6.3 | `mobileOG` |
| `MobileOG_MGE_annotation.sh` | diamond | 2.1.9 | `mobileOG` |
| 各脚本（批量并行） | GNU parallel | 20240122 | `Biosoft` |
| 各脚本（内嵌辅助） | python3 | 3.6+ | 系统自带 |

## 使用前激活环境

```bash
# 组装
conda activate megahit

# 组装质量评估
conda activate quast

# contig ARG/VFG blastn 注释
conda activate args_oap

# PlasFlow 质粒预测（含 R 依赖，需设置 R_HOME，脚本会自动推断）
conda activate plasflow

# PlasCAD 质粒分型（依赖 blastp/prodigal/hmmsearch 须在 PATH）
conda activate Plascad

# mobileOG MGE 注释
conda activate mobileOG

# GNU parallel（可选）
conda activate Biosoft
```

> 脚本本身不硬编码 conda 环境名（保持跨平台通用性），
> 请根据实际环境自行安装/激活上述工具。
> 未检测到 GNU parallel 时脚本会自动退化为串行执行。

## 数据库清单（/mnt/LONG/Database/）

| 用途 | 路径 | 备注 |
|------|------|------|
| ARG 注释（blastn 库） | `SARGv3-L/Long_subdatabase/SARGblast` | SARG v3.0 Long 亚库 |
| ARG 结构注释 | `SARGv3-L/Long_subdatabase/Nucleotide_SARG_v3.0_Long_structure.txt` | 基因 ID → ARG 分类 |
| VFG 注释（blastn 库） | `VFDB/Forblast/VFGblast` | VFDB setB 核酸库 |
| VFG 结构注释 | `VFDB/Forblast/structure.txt` | VFGid → 毒力因子分类 |
| MGE 注释（diamond 库） | `mobileOG/mobileOG-db_beatrix-1.6.All.faa.dmnd` | mobileOG-db beatrix-1.6 |
| MGE 元数据 | `mobileOG/mobileOG-db-beatrix-1.6-All.csv` | 解析脚本用 |
| MGE 解析脚本 | `mobileOG/mobileOGs-pl-kyanite.py` | 须在其所在目录运行 |

## 其他环境（其他服务器/个人电脑）

建议通过 conda 一键创建同等环境：

```bash
conda create -n contig_analysis -c bioconda -c conda-forge \
    megahit=1.2.9 quast=5.2.0 blast=2.15 prodigal=2.6.3 diamond=2.1.9 \
    parallel=20240122

# PlasFlow 与 PlasCAD 依赖较老（Python 3.5 / R 3.3），建议单独建环境:
conda create -n plasflow -c bioconda -c conda-forge plasflow=1.1.0
conda create -n plascad -c bioconda -c conda-forge plascad=1.17
```

## 关键参数记录（与论文分析一致）

| 步骤 | 参数 |
|------|------|
| MEGAHIT 组装 | `--k-list 21,39,59,79,99,119,141 --min-contig-len 1000 -m 0.6` |
| QUAST 评估 | `-m 1000 --no-html --no-icarus --no-sv` |
| contig ARG/VFG blastn | `-evalue 1e-7 -perc_identity 80 -best_hit_score_edge 0.05 -best_hit_overhang 0.1 -max_target_seqs 1` + subject 覆盖度 ≥70% 过滤 |
| PlasFlow | `--threshold 0.7` |
| PlasCAD | 默认参数（prodigal meta 模式） |
| mobileOG | prodigal `-p meta`；diamond `-k 15 -e 1e-20 --id 90 --query-cover 90` |
