# Bin Analysis — MAGs 分箱与基因组分析

营养级传递（Trophic transfer）项目分析流程的 **MAGs 分析模块**：
分箱 → bins 提纯 → 质量评估 → 去冗余 → GTDB 分类 → MAG 层 ARG/VFG/MGE 注释 → HGT 检测。

## 流程概览

```
每样本组装 contigs + 去宿主 reads
        │
        ▼  Metawrap_binning.sh            metabat2/maxbin2(concoct) 分箱
binning_{样本}/{分箱器}_bins/
        │
        ▼  Metawrap_bin_refinement.sh     bins 提纯（完整度≥50%，污染度≤10%）
bin_refinement_{样本}/50_10_MAGs/ + 50_10_MAGs.tsv
        │
        ▼  Checkm_MAG_qc.sh               CheckM 质检（binsAB 全候选池）
bin_refinement_{样本}/quality_report.tsv
        │
        ▼  Drep_dereplicate.sh            汇集全部 MAGs，ANI 95% 去冗余
result/dereplicated_genomes/（非冗余代表 MAGs）
        │
        ├───────────────────────────┬───────────────────────────┐
        ▼                           ▼                           ▼
 Gtdbtk_classify.sh         MAG_ARG_VFG_MGE_annotation.sh   Metachip_HGT_analysis.sh
 GTDB-Tk 分类注释            MAG 层 ARG/VFG/MGE 注释           HGT 检测（HQ MAGs）
 classify/*.summary.tsv     MAG_ARGblast_merged.txt 等        tax/Habitat_HGT_result/
        │  (--infer: de novo 树)
        │
        └── 分类结果（annotation.txt）与质量信息（Genome_info）供 MetaCHIP 使用
```

## 目录结构

```
Bin_analysis/
├── README.md                            # 本说明文件
├── environments.md                      # 软件版本、环境与数据库记录
├── Metawrap_binning.sh                  # 1. 分箱（每样本多分箱器）
├── Metawrap_bin_refinement.sh           # 2. bins 提纯（50_10_MAGs）
├── Checkm_MAG_qc.sh                     # 3. CheckM 质量评估
├── Drep_dereplicate.sh                  # 4. dRep 去冗余
├── Gtdbtk_classify.sh                   # 5. GTDB-Tk 分类注释
├── MAG_ARG_VFG_MGE_annotation.sh        # 6. MAG 层 ARG/VFG/MGE 注释
└── Metachip_HGT_analysis.sh             # 7. MetaCHIP HGT 检测
```

## 依赖软件与数据库

软件版本、conda 环境名与数据库路径详见 [environments.md](environments.md)。

## 使用方法

### 1. 分箱（metaWRAP binning）

```bash
conda activate metawrap
bash Metawrap_binning.sh -a /path/to/06_megahit -r /path/to/02_dehost \
    -o /path/to/07_binning -t 24 -m 100 -j 2 --binners "metabat2 maxbin2 concoct"
```

- 按样本 ID 自动配对组装 contigs 与去宿主 reads；`-j×-t`、`-j×-m` 勿超服务器上限
- 输出：`binning_{样本}/{metabat2,maxbin2,concoct}_bins/`

### 2. bins 提纯（metaWRAP bin_refinement）

```bash
bash Metawrap_bin_refinement.sh -i /path/to/07_binning \
    -o /path/to/08_bin_refinement -c 50 -x 10 -t 16 -j 2
```

- `-A/-B/-C` 指定分箱器（默认 metabat2_bins/maxbin2_bins，`-C` 可接 concoct_bins）
- 输出重命名为项目命名：`bin_refinement_{样本}/50_10_MAGs/` + `50_10_MAGs.tsv`（质量表）
- 自动清理 CheckM 临时目录（binsA.checkm/、binsA.tmp/）

### 3. CheckM 质量评估

```bash
bash Checkm_MAG_qc.sh -i /path/to/08_bin_refinement -t 32 -j 2
```

- 默认对 `binsAB`（各分箱器合并后的全部候选 bins）质检——下游可按**任意**完整度/污染度阈值重新筛选 MAGs；最终提纯 MAGs 用 `--bins_dir 50_10_MAGs`
- 报告就地写入：`bin_refinement_{样本}/quality_report.tsv` + `checkm/`

### 4. dRep 去冗余

```bash
conda activate drep
bash Drep_dereplicate.sh -i /path/to/08_bin_refinement \
    -o /path/to/10_drep -sa 0.95 -nc 0.30 -comp 50 -con 10 -p 56
```

- 汇集各样本 `50_10_MAGs/*.fa` 并重命名为 `{样本}_{bin}.fa`；**checkm 必须在 PATH**
- 输出：`result/dereplicated_genomes/`（非冗余代表 MAGs）、`data_tables/Wdb.csv`（聚类）、`genomeInfo.csv`

### 5. GTDB-Tk 分类注释

```bash
conda activate gtdbtk
bash Gtdbtk_classify.sh -i /path/to/10_drep/result/dereplicated_genomes \
    -o /path/to/11_gtdbtk -t 32
# 分类 + de novo 建树
bash Gtdbtk_classify.sh -i ... -o ... -t 32 --infer
```

- 默认 `--skip_ani_screen`（输入已去冗余）；输出 `classify/tax.bac120.summary.tsv`、`tax.ar53.summary.tsv`（域到种分类）

### 6. MAG 层 ARG/VFG/MGE 注释

```bash
conda activate args_oap
bash MAG_ARG_VFG_MGE_annotation.sh -i /path/to/10_drep/result/dereplicated_genomes \
    -o /path/to/12_MAG_annotation \
    --grouping /path/to/customized_grouping.txt \
    --taxonomy /path/to/annotation.txt \
    --mge_summary /path/to/mobileOG_annotation -t 32
```

- ARG/VFG 为**直接注释**（与 contig 层同库同参数）；MGE 为 **contig 映射法**（复用 contig 层 mobileOG 结果，`--mge_summary` 指定）
- contig ID 改写为 `MAG名|原始ID`；输出逐 MAG 汇总表（`MAG_ARG_annotation.tsv`、`MAG_MGE_annotation.tsv`）

### 7. MetaCHIP HGT 检测（高质量 MAGs）

```bash
conda activate MetaCHIP
export PATH=/disk/tools/ncbi-blast-2.10.1+/bin:/disk/tools:$PATH
bash Metachip_HGT_analysis.sh -i /path/to/dereplicated_genomes \
    -o /path/to/13_MetaCHIP \
    --quality /path/to/genome_quality.tsv \
    --taxonomy /path/to/annotation.txt \
    --grouping /path/to/customized_grouping.txt -t 36
```

- HQ 筛选（d__Bacteria、完整度 ≥90%、污染度 ≤5%）或 `--hq_list` 直接给列表
- 六层级（门→种）+ `--grouping` 时额外 Habitat 组间；输出 `tax_HGT_result/`、`Habitat_HGT_result/`

## 其他说明

- **断点续跑**：所有脚本按步骤/样本独立检查（关键输出存在即跳过），`-f` 强制重跑
- **数据衔接**：步骤间默认命名互配（`50_10_MAGs`、`{样本}_{bin}.fa`、`dereplicated_genomes`），按顺序可直接串联
- **bins 中间目录**：`binsAB`（全候选池）建议保留用于换阈值重筛；`binsA`/`binsB` 与原始分箱输出重复可删
- **MetaCHIP 成功判据**：工具报错时常退出码为 0，以结果目录实际生成为准

## TODO

- [x] License: MIT（见仓库根目录 [LICENSE](../LICENSE)）
- [x] 已核对：无密码/token/账号凭据，仅含服务器文件路径与环境名
