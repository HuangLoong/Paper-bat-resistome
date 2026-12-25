# Contig Analysis — contigs 组装与注释

营养级传递（Trophic transfer）项目分析流程的 **contigs 分析模块**：
MEGAHIT 组装 → QUAST 质量评估 → ARG/VFG 注释 → 质粒预测与分型 → MGE 注释。

## 流程概览

```
去宿主 clean reads (*_R1.host_removed.fastq.gz / _R2)
        │
        ▼  Megahit_assembly.sh        每样本单独组装（--min-contig-len 1000）
{样本}_final.contigs.fa
        │
        ▼  Quast_assembly_qc.sh       组装质量评估（N50/auN/L50 等）
quast 报告（transposed_report.tsv）
        │
        ▼  Contig_ARG_VFG_annotation.sh   合并 contigs → blastn 注释 ARG/VFG
merged.fasta + SARGblast.txt / VFGblast.txt
        │
        ├───────────────┬───────────────────────────┐
        ▼               ▼                           ▼
 Plasflow_plasmid   Plascad_plasmid           MobileOG_MGE_annotation
 _prediction.sh     _classification.sh        .sh
        │               │                           │
 ACC/VCC 提取      PlasFlow 预测质粒            ACC/VCC MGE 注释
        │           （_plasmids.fasta）           （mobileOG-db）
 PlasFlow 预测           │
 （质粒/染色体/          ▼
 未分类 fasta）     PlasCAD 分型
                  （接合型/可移动型等）
```

两条互补线索：
- **遗传定位**：PlasFlow/PlasCAD 回答"ARG/VFG 是否位于质粒上、质粒能否接合转移"
- **移动元件关联**：mobileOG 回答"ARG/VFG-carrying contigs 与哪些 MGE（噬菌体/IS/整合元件/质粒）关联"

## 目录结构

```
Contig_analysis/
├── README.md                          # 本说明文件
├── environments.md                    # 软件版本、环境与数据库记录
├── Megahit_assembly.sh                # 1. MEGAHIT 组装（每样本）
├── Quast_assembly_qc.sh               # 2. QUAST 组装质量评估
├── Contig_ARG_VFG_annotation.sh       # 3. contigs ARG/VFG 注释（blastn）
├── Plasflow_plasmid_prediction.sh     # 4. PlasFlow 质粒预测
├── Plascad_plasmid_classification.sh  # 5. PlasCAD 质粒分型
└── MobileOG_MGE_annotation.sh         # 6. mobileOG MGE 注释
```

## 依赖软件与数据库

软件版本、conda 环境名与数据库路径详见 [environments.md](environments.md)。

## 使用方法

### 1. MEGAHIT 组装

```bash
conda activate megahit
bash Megahit_assembly.sh -i /path/to/02_dehost -o /path/to/06_megahit -t 32 -j 2
```

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-i` | 去宿主 reads 目录（必需） | — |
| `-o` | 输出根目录 | `./06_megahit` |
| `-t` / `-j` | 单任务线程 / 并行样本数 | 32 / 2 |
| `-m` | 内存上限比例 | 0.6 |
| `--k-list` | k-mer 列表 | `21,39,59,79,99,119,141` |
| `--min-contig-len` | 最短 contig 长度 | 1000 bp |
| `-1/-2` | 输入 R1/R2 后缀 | `_R1.host_removed.fastq.gz` 等 |
| `-f` | 强制重跑 | 断点续跑 |

**输出**：`{样本}/{样本}_final.contigs.fa`（重命名副本）+ megahit 原生输出（log、options.json 等）。

### 2. QUAST 组装质量评估

```bash
conda activate quast
bash Quast_assembly_qc.sh -i /path/to/06_megahit -o /path/to/quast_result -m 1000 -t 12 -j 4
```

- 自动按**第一层子目录分组**：每个子目录 = 一个 QUAST 任务 = 一份独立报告
  （指向 `contig_analysis/{habitat}/` 结构时即按 habitat 出报告，与项目一致）
- `--full_report` 可恢复 HTML/Icarus 完整报告（默认跳过以加速）
- 输出：`{组名}/report.tsv`、`transposed_report.tsv`（下游分析用）等

### 3. contigs ARG/VFG 注释（blastn）

```bash
conda activate args_oap
bash Contig_ARG_VFG_annotation.sh -i /path/to/06_megahit -o /path/to/contig_annotation -t 32
```

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-i` 或 `--merged_fasta` | 每样本 contigs 目录 / 已合并 fasta（二选一） | — |
| `-m` | 注释类型: both / sarg / vfg | both |
| `--sarg_db` / `--vfdb_db` | blastn 数据库 | `/mnt/LONG/Database` 下 SARG/VFDB |
| `--sarg_structure` / `--vfdb_structure` | 结构注释文件 | 同上 |

- 合并步骤给 contig ID 加 `_{样本}` 后缀（组装时已按 ≥1000 bp 过滤，无需再过滤）
- 比对参数：`-evalue 1e-7 -perc_identity 80 -best_hit_score_edge 0.05 -best_hit_overhang 0.1 -max_target_seqs 1`
- **subject 覆盖度过滤**：比对长度/基因全长 ≥ 0.7（避免长 contig 上基因被 `-qcov_hsp_perc` 漏检）
- 输出：`merged.fasta`、`SARGblast.txt` / `VFGblast.txt`（过滤后）、`*_merged.txt`（结构注释）

### 4. PlasFlow 质粒预测

```bash
conda activate plasflow
bash Plasflow_plasmid_prediction.sh -i /path/to/contig_annotation \
    --sarg_ann /path/to/contig_annotation/SARGblast.txt \
    --vfg_ann /path/to/contig_annotation/VFGblast.txt \
    -o /path/to/plasflow_prediction -j 32
```

- 从注释结果提取 **ACC**（ARG-carrying）/ **VCC**（VFG-carrying）contigs（也可 `--acc_fasta/--vcc_fasta` 直接提供）
- 分块并行预测（PlasFlow 单线程，分块加速；逐 contig 独立预测，结果不变），taskset 锁核避免超订
- 输出：`ACC/VCC_plasflow.tsv` + `_plasmids/_chromosomes/_unclassified.fasta`
- R_HOME 自动从 conda 环境推断

### 5. PlasCAD 质粒分型

```bash
conda activate Plascad
bash Plascad_plasmid_classification.sh -i /path/to/plasflow_prediction \
    -o /path/to/plascad_classification -j 2
```

- 自动匹配输入目录中 `*_plasflow.tsv_plasmids.fasta`（第 4 步直接输出），每个文件一个任务
- 注意：PlasCAD 依赖 blastp/prodigal/hmmsearch **必须在 PATH 上**（脚本会逐一检查）
- 输出：每任务子目录下 `_plasmids_plasmids_classification_sum.txt`（分类汇总）、`_Conj_plasmids_loc_sum.txt`（接合质粒定位）、`_Conjugative_plasmids_map`、`_mob_unconj_plasmids_loc_sum.txt`

### 6. mobileOG MGE 注释

```bash
conda activate mobileOG
bash MobileOG_MGE_annotation.sh -i /path/to/plasflow_prediction \
    -o /path/to/mobileOG_annotation -j 20
```

- 自动匹配输入目录中 `ACC.fasta` / `VCC.fasta`（第 4 步提取输出），也可显式指定
- 流程：分块 → prodigal `-p meta` 并行基因预测 → diamond blastp（`-k 15 -e 1e-20 --id 90 --query-cover 90`）→ mobileOGs-pl-kyanite.py 解析
- 输出：`{标签}/{标签}.fasta.mobileOG.Alignment.Out.csv`（注释明细）、`{标签}.fasta.summary.csv`（噬菌体/IS/整合元件/质粒分类汇总）

## 其他说明

- **断点续跑**：所有脚本默认跳过已完成步骤/样本（以关键输出文件为完成标志），`-f` 强制重跑
- **并行度**：MEGAHIT 内存大户（`-j 2`），PlasFlow 用 taskset 锁核（`-j 32 × 2 核`）；`-j × 每任务线程` 不宜超过服务器 80 线程
- **数据衔接**：步骤间默认参数互相匹配（后缀、命名），按顺序执行可直接串联
- **样本后缀**：合并 contigs 时 ID 追加 `_{样本}`，下游可按后缀拆分样本来源

## TODO

- [x] License: MIT（见仓库根目录 [LICENSE](../LICENSE)）
- [x] 已核对：无密码/token/账号凭据，仅含服务器文件路径与环境名
