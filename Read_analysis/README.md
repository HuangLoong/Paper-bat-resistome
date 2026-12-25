# Read Analysis — reads 水平注释

营养级传递（Trophic transfer）项目分析流程的 **reads 水平注释模块**：
ARG/VFG 注释（ARGs-OAP）、物种注释（Kraken2 + Bracken）、菌株注释（MetaPhlAn + StrainPhlAn）。

## 流程概览

```
去宿主 clean reads (*_R1.host_removed.fastq.gz / _R2)
        │
        ├───────────────┬─────────────────────────────┬───────────────────┐
        ▼               ▼                             ▼                   ▼
 ARG_VFG_annotation.sh  Taxonomy_annotation.sh        Strain_annotation.sh
 ARG/VFG 注释           Kraken2 + Bracken 物种注释      MetaPhlAn + StrainPhlAn
 (ARGs-OAP)             (群落物种组成/丰度)             菌株注释（SGB 层级 + 菌株树）
        │               │                             │
  ARG/VFG 丰度表         物种/属/科...丰度表            物种/SGB 丰度谱
  (ppm/rpkm/tpm/        (combined.tsv)                (merged_abundance_table.txt)
   normalized_16S/      │                             + 每样本 SAM/共识标记
   normalized_cell)     │                             + StrainPhlAn 菌株系统发育树
        │
        ▼  ARG_mechanism_risk.sh（基于 normalized_cell.gene.txt）
  ARG 抗性机制 + 风险等级注释（Mechanism.group / rank I-IV）
```

## 目录结构

```
Read_analysis/
├── README.md                       # 本说明文件
├── environments.md                 # 软件版本、环境与数据库记录
├── ARG_VFG_annotation.sh           # ARG/VFG reads 注释（ARGs-OAP）
├── ARG_mechanism_risk.sh           # ARG 抗性机制与风险等级注释
├── Taxonomy_annotation.sh          # 物种注释（Kraken2 + Bracken）
└── Strain_annotation.sh            # 菌株注释（MetaPhlAn + StrainPhlAn）
```

## 依赖软件与数据库

软件版本、conda 环境名与数据库路径详见 [environments.md](environments.md)。

## 使用方法

### 1. ARG/VFG 注释（ARGs-OAP）

```bash
conda activate args_oap
# ARG 注释（默认 SARG 数据库）
bash ARG_VFG_annotation.sh -i /path/to/02_dehost -o /path/to/03_args_oap/ARG -t 40
# VFG 注释（自定义 VFDB 数据库）
bash ARG_VFG_annotation.sh -i /path/to/02_dehost -o /path/to/03_args_oap/VFG -t 40 \
    -m vfg \
    --database /mnt/LONG/Database/VFDB/ForARGs_oap/VFDBsetB.fa \
    --structure1 /mnt/LONG/Database/VFDB/ForARGs_oap/structure.txt
```

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-i` / `-o` | 输入目录 / 输出根目录 | — / `./03_args_oap` |
| `-m` | 注释模式: sarg（ARG）/ vfg（VFG） | sarg |
| `-t` | 线程数 | 40 |
| `--database` | VFG 模式必需（make_db 索引过的数据库） | — |
| `--structure1/2/3` | VFG 模式需 `--structure1`；输出层级名取自 structure 列名 | — |
| `-f` | 强制重跑 | 断点续跑 |

- 内部流程：软链接改名（`{样本}_1.fq.gz`，ARGs-OAP 按 `_1/_2` 合并双端）→ `stage_one`（提取候选序列 + metadata.txt）→ `stage_two`（BLAST 验证 + 丰度表）
- 输出：`metadata.txt`、`extracted.fa`、`blastout.filtered.txt`、`ppm/rpkm/tpm/normalized_16S/normalized_cell` 丰度表
- stage_one 逐文件串行（本项目 180 文件约数天），建议 nohup 后台运行

### 2. ARG 抗性机制与风险等级注释

```bash
bash ARG_mechanism_risk.sh -i /path/to/normalized_cell.gene.txt -o /path/to/out
# 分组运行（输出加组名前缀）
bash ARG_mechanism_risk.sh -i /path/to/normalized_cell.gene.txt \
    -o /path/to/out --prefix Insect_ -m both
```

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-i` | ARGs-OAP 丰度表 `normalized_cell.gene.txt`（含 gene 列） | — |
| `--risk_table` | ARG 风险排序表（variant/rank/Mechanism.group 列） | `/mnt/LONG/Database/SARGv3.2.1-S/ARGriskRank/` |
| `-m` | 注释类型: both / mechanism / risk | both |
| `--prefix` | 输出文件名前缀（如 `Insect_` → `Insect_mechanism_cell.gene.txt`） | 空 |

- 左连接：丰度表 `gene` ↔ 风险表 `variant`（Zhang et al. 2021 risk ranking，rank I-IV），未匹配基因保留、注释列留空
- 输出：`mechanism_cell.gene.txt`（+`Mechanism.group` 抗性机制列）、`risk_cell.gene.txt`（+`rank` 风险等级列）
- 依赖 python3 + pandas（本服务器 `conda activate mobileOG` 后可用）

### 3. 物种注释（Kraken2 + Bracken）

```bash
conda activate Kraken2
bash Taxonomy_annotation.sh -i /path/to/02_dehost \
    --db /mnt/LONG/Database/Kraken2 -o /path/to/04_kraken2_bracken \
    -t 40 -j 2 -r 150 -l "S G"
```

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-i` / `--db` | 输入目录 / Kraken2 数据库（均必需） | — |
| `-t` / `-j` | Kraken2 线程 / 并行样本数 | 40 / 2 |
| `-r` | Bracken 读长（与库 kmer_distrib 匹配） | 150 |
| `-l` | Bracken 层级，空格分隔多层级 | S |
| `--confidence` / `--threshold` | Kraken2 置信度 / Bracken 阈值 | 0 / 工具默认 |

- **内存注意**：Kraken2 数据库整载入内存（约 72 GB/进程），`-j` 按 72GB/进程估算
- 输出：`kraken2/{样本}.report`；`bracken_{层级}/` 下报告、丰度明细、mPA 层级路径表、全样本合并表 `{层级}_combined.tsv`

### 4. 菌株注释（MetaPhlAn + StrainPhlAn）

```bash
conda activate metaphlan4
# 第一步: 物种/菌株丰度谱（默认行为）
bash Strain_annotation.sh -i /path/to/02_dehost \
    --db /mnt/LONG/Database/Metaphlan4/ChocoPhlAn_vJan25 \
    -o /path/to/05_strain_annotation -t 32 -j 2

# 第二步: 列出 StrainPhlAn 候选分支（需先完成第一步）
bash Strain_annotation.sh -i /path/to/02_dehost --db ... -o ... \
    -g /path/to/group_metadata.txt --print_clades

# 第三步: 对指定分支构建菌株系统发育树
bash Strain_annotation.sh -i /path/to/02_dehost --db ... -o ... \
    -g /path/to/group_metadata.txt --clades "t__SGB10005 t__SGB10118"
```

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-i` / `--db` | 输入目录 / MetaPhlAn 数据库目录（均必需） | — |
| `-t` / `-j` | 线程（metaphlan 上限 32）/ 并行样本数 | 32 / 2 |
| `-g` | 分组文件（TSV: Sample⇥Group），StrainPhlAn 按组分析 | 缺省 All 组 |
| `--print_clades` | 仅列候选分支（建树前先跑） | — |
| `--clades` | 指定分支建树 | — |
| `--reference` / `--phylophlan_mode` | 参考基因组 / 建树模式 | — |

- 内部流程：metaphlan 丰度谱（`-t rel_ab_w_read_stats`）→ 合并丰度表 → `sample2markers.py` 共识标记 → StrainPhlAn 建树
- 输出：`profiles/`、`merged_abundance_table.txt`、`Sam/`、`Mapout/`、`consensus_markers/`、`strainphlan/{组}/{分支}/RAxML_bestTree.*.tre`

## 其他说明

- **断点续跑**：三个脚本均支持（关键输出文件存在即跳过），`-f` 强制重跑
- **输入衔接**：默认输入后缀均为 `_R1.host_removed.fastq.gz` / `_R2`（去宿主步骤输出），步骤间可直接串联
- **层级命名**：ARGs-OAP 输出层级名（type/subtype/gene 或 VFDB 列名）自动取自结构文件；Bracken 层级由 `-l` 指定；MetaPhlAn 为 clade_name 层级路径
- **StrainPhlAn 注意**：`-s` 接收的是共识标记 json 文件（由 sample2markers 生成），非 SAM 文件

## TODO

- [x] License: MIT（见仓库根目录 [LICENSE](../LICENSE)）
- [x] 已核对：无密码/token/账号凭据，仅含服务器文件路径与环境名
