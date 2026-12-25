# Bin_analysis — 软件环境记录

> 记录本模块脚本运行时的软件版本与数据库，确保分析可重复。
> 记录日期: 2026-12-24

## 本服务器（CentOS 8, 80 线程, 503 GB 内存）

| 脚本 | 软件 | 版本 | Conda 环境 |
|------|------|------|-----------|
| `Metawrap_binning.sh` | metaWRAP-mg（含 metabat2/maxbin2/concoct/bwa/samtools） | 1.3.2 | `metawrap` |
| `Metawrap_bin_refinement.sh` | metaWRAP-mg | 1.3.2 | `metawrap` |
| `Checkm_MAG_qc.sh` | CheckM | 1.0.12 | `metawrap` |
| `Drep_dereplicate.sh` | dRep（含 mash 2.3 / fastANI / prodigal） | 3.4.5 | `drep` |
| `Drep_dereplicate.sh` | CheckM（dRep 内部调用，须在 PATH） | 1.0.12 | `checkm` |
| `Gtdbtk_classify.sh` | GTDB-Tk（含 pplacer/prodigal/fastANI） | 2.4.0 | `gtdbtk` |
| `MAG_ARG_VFG_MGE_annotation.sh` | BLAST (blastn) | 2.15.0+ | `args_oap` |
| `Metachip_HGT_analysis.sh` | MetaCHIP | 1.10.13 | `MetaCHIP` |
| `Metachip_HGT_analysis.sh` | blast / prodigal / hmmsearch / FastTree | 外部工具 | `/disk/tools` |
| 各脚本（批量并行） | GNU parallel | 20240122 | `Biosoft` |
| 各脚本（内嵌辅助） | python3 | 3.6+ | 系统自带 |

## 使用前激活环境

```bash
# 分箱 / bins 提纯 / CheckM 质检
conda activate metawrap

# dRep 去冗余（checkm 须在 PATH）
conda activate drep
conda activate checkm    # 与 drep 环境不可同时激活时，将 checkm 环境 bin 加入 PATH

# GTDB-Tk 分类
conda activate gtdbtk

# MAG ARG/VFG 注释（blastn）
conda activate args_oap

# MetaCHIP HGT 检测（外部依赖须在 PATH）
conda activate MetaCHIP
export PATH=/disk/tools/ncbi-blast-2.10.1+/bin:/disk/tools:$PATH
```

> 脚本本身不硬编码 conda 环境名（保持跨平台通用性），
> 请根据实际环境自行安装/激活上述工具。
> 未检测到 GNU parallel 时脚本会自动退化为串行执行。

## 数据库清单

| 用途 | 路径 | 备注 |
|------|------|------|
| ARG 注释（blastn 库） | `/mnt/LONG/Database/SARGv3-L/Long_subdatabase/SARGblast` | SARG v3.0 Long 亚库（与 contig 层一致） |
| ARG 结构注释 | `.../Long_subdatabase/Nucleotide_SARG_v3.0_Long_structure.txt` | Type/Subtype/机制 |
| VFG 注释（blastn 库） | `/mnt/LONG/Database/VFDB/Forblast/VFGblast` | VFDB setB |
| VFG 结构注释 | `/mnt/LONG/Database/VFDB/Forblast/structure.txt` | VFGid → 毒力因子大类 |
| GTDB-Tk 参考数据 | `/disk/long1996/miniconda3/envs/gtdbtk/share/gtdbtk-2.4.0/db/release220` | GTDB r220（也可用 `--db` 指定） |
| CheckM 参考数据 | 随 CheckM 安装 | checkm 环境自带 |
| MGE 注释（映射来源） | contig 层 mobileOG 输出目录 | `MAG_ARG_VFG_MGE_annotation.sh --mge_summary` 指向 |

## 其他环境（其他服务器/个人电脑）

```bash
conda create -n bin_analysis -c bioconda -c conda-forge \
    metawrap-mg=1.3.2 checkm-genome=1.0.12 drep=3.4.5 gtdbtk=2.4.0 \
    blast=2.15 parallel=20240122
# MetaCHIP 依赖老版 blast 2.10.1，建议单独环境:
conda create -n metachip -c bioconda -c conda-forge metachip=1.10.13
```

## 关键参数记录（与论文分析一致）

| 步骤 | 参数 |
|------|------|
| 分箱 | metabat2 + maxbin2（+ concoct），`-t 24 -m 100` |
| bins 提纯 | `-c 50 -x 10`（完整度 ≥50%、污染度 ≤10%） |
| CheckM 质检 | `lineage_wf -x fa -t 32 --pplacer_threads 32 --tab_table`，对象 binsAB |
| dRep 去冗余 | `-sa 0.95 -nc 0.30 -comp 50 -con 10 -p 56` |
| GTDB-Tk | `classify_wf --skip_ani_screen --prefix tax`，r220 |
| MAG ARG/VFG 注释 | 与 contig 层一致：`-evalue 1e-7 -perc_identity 80` + best-hit + subject 覆盖度 ≥70% |
| MetaCHIP | BP 阈值 `-ip 90 -cov 75 -al 200 -ei 80`；HQ 筛选 d__Bacteria、完整度 ≥90%、污染度 ≤5% |

## 注意

- **dRep**：checkm 必须在 PATH（drep 环境不自带，脚本启动时检查）
- **MetaCHIP**：报错时常以退出码 0 结束，脚本以结果目录实际生成为成功判据；不要用 `-force`（会删除整个输出目录）
- **GTDB-Tk**：输入已 dRep 去冗余时跳过 ANI 初筛（`--skip_ani_screen`），未去冗余输入用 `--run_ani_screen`
