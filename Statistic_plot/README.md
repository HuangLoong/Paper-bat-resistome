# Statistic Plot — 统计分析与绘图

营养级传递（Trophic transfer）项目分析流程的 **统计分析与绘图模块**，
涵盖 ARG/VFG/细菌群落的计数统计、群落组装、共现网络、溯源、距离衰减、
相关性与各类发表级图绘制。

## 分析内容总览

```
【群落结构与组装】
  Rarefaction_curves_all_samples.R    稀释曲线（测序深度充分性）
  NCM_analysis.R                      中性群落模型（随机过程贡献）
  NST_analysis.R                      tNST 标准化随机性比率 + 留一/bootstrap 稳健性
  PLS-PM_analysis.R                   偏最小二乘路径模型（变量间因果路径）

【ARG/VFG 统计与可视化】
  Contig_ARG_VFG_MGE_statistics.py    ARG/VFG/MGE contigs 及共现计数统计
  ARG_VFG_MGE_venn_proportional.R     面积比例 Venn 图
  ARG_VFG_location_plot.py            遗传定位（染色体/质粒/未分类）三元图
  Strain_ARG_VFG_correlation.py       菌株-ARG/VFG 共丰度关联（Spearman+BH）

【群落组成与溯源】
  Top30_genus_stacked_bar.R           Top30 细菌属相对丰度堆叠柱状图
  Antibiotic_BC_betweenGroups.R       抗生素组间 Bray-Curtis 距离 + 检验 + 柱状图
  FEAST_source_tracking.R             FEAST 溯源分析（源贡献比例）

【梯度与网络】
  Distance_decay_analysis.R           距离衰减模式（丰度/相似性/Mantel/PCoA）
  Cooccurrence_network_analysis.R     共现网络 + 拓扑参数 + 留一法稳健性
  Leaveoneout_robustness_plot.R       留一稳健性点图
```

## 目录结构

```
Statistic_plot/
├── README.md / environments.md        本说明与环境记录
├── 群落结构与组装（4）
│   ├── Rarefaction_curves_all_samples.R
│   ├── NCM_analysis.R
│   ├── NST_analysis.R
│   └── PLS-PM_analysis.R
├── ARG/VFG 统计与可视化（4）
│   ├── Contig_ARG_VFG_MGE_statistics.py
│   ├── ARG_VFG_MGE_venn_proportional.R
│   ├── ARG_VFG_location_plot.py
│   └── Strain_ARG_VFG_correlation.py
├── 群落组成与溯源（3）
│   ├── Top30_genus_stacked_bar.R
│   ├── Antibiotic_BC_betweenGroups.R
│   └── FEAST_source_tracking.R
└── 梯度与网络（3）
    ├── Distance_decay_analysis.R
    ├── Cooccurrence_network_analysis.R
    └── Leaveoneout_robustness_plot.R
```

## 依赖

R（`Rsoftware` 环境 + `/disk/long1996/Rlibs`）与 Python 依赖详见
[environments.md](environments.md)。

## 使用方法

### 群落结构与组装

```bash
conda activate Rsoftware

# 稀释曲线
Rscript Rarefaction_curves_all_samples.R \
    --species species.txt --metadata metadata.txt --output_prefix Rarefaction_curves

# 中性群落模型（每组独立拟合 + 拟合图/饼图）
Rscript NCM_analysis.R --counts species.txt --metadata metadata.txt \
    --groups "UnderAir NearAir FarAir UnderSoil NearSoil FarSoil Bat Water Soil Insect" \
    --output_dir ./NCM

# tNST（分阶段: run -> resampling -> figure）
Rscript NST_analysis.R --mode run \
    --counts "ARG=ARG_counts.txt,VFG=VFG_counts.txt,Bacteria=species.txt" \
    --metadata metadata.txt --output_dir ./NST
Rscript NST_analysis.R --mode resampling --output_dir ./NST \
    --contrast_file contrasts.csv    # 可选: g1,g2,type 对比表（森林图）
Rscript NST_analysis.R --mode figure --output_dir ./NST

# PLS-PM 路径模型（模型结构由配置文件定义）
Rscript PLS-PM_analysis.R --data metadata.xlsx \
    --model plspm_model.tsv --paths plspm_paths.tsv --output_dir ./PLS-PM
```

### ARG/VFG 统计与可视化

```bash
# 计数统计（--total 提供各栖息地总 contigs 数时输出占比表）
python3 Contig_ARG_VFG_MGE_statistics.py --base /path/to/Contig_analysis \
    --habitats "Water Soil Insect Bat UNFsoil Air" --total habitat_totals.tsv

# 面积比例 Venn 图
Rscript ARG_VFG_MGE_venn_proportional.R \
    --input ACC_VCC_MGE_counts.tsv --output_prefix ARG_VFG_MGE_venn

# 遗传定位三元图
python3 ARG_VFG_location_plot.py --input_dir /path/to/genetic_location \
    --sample Air --output_prefix Air_ARG_VFG_location

# 菌株关联
python3 Strain_ARG_VFG_correlation.py --strain strain_abundance.tsv \
    --arg ARG_subtype.txt --vfg VFG_gene.txt --output_dir ./corr
```

### 群落组成与溯源

```bash
# Top30 属堆叠柱状图
Rscript Top30_genus_stacked_bar.R --input genus_top30_group_mean.tsv \
    --output_prefix genus_top30_stacked_bar \
    --groups "Water Soil Insect Bat UnderSoil NearSoil FarSoil UnderAir NearAir FarAir"

# 抗生素组间 BC 距离
Rscript Antibiotic_BC_betweenGroups.R --abundance subtype.txt \
    --metadata metadata.txt --group_col group --output_prefix BC

# FEAST 溯源（ARG/VFG/细菌三面板各跑一次）
Rscript FEAST_source_tracking.R --counts subtype_counts.txt \
    --metadata metadata.txt --output_dir ./FEAST_out --outfile UNF
```

### 梯度与网络

```bash
# 距离衰减（源组 + 距离映射）
Rscript Distance_decay_analysis.R --abundance subtype.txt --metadata metadata.txt \
    --panel ARG --source_group Bat \
    --distance_map "Bat=0,UnderAir=0,NearAir=10,FarAir=30" --output_dir ./DD

# 共现网络（网络 -> 拓扑 -> 留一法）
Rscript Cooccurrence_network_analysis.R --abundance genus.txt \
    --taxonomy tax.csv --output_dir ./network --mode all

# 留一稳健性点图
Rscript Leaveoneout_robustness_plot.R \
    --rounds "UnderSoil=./UnderSoil/robustness_leaveoneout_rounds.csv,NearSoil=..." \
    --output_prefix leaveoneout
```

## 其他说明

- **输入衔接**：统计脚本（py）产出计数/汇总表 → 绘图脚本（R）读取绘制；
  共现网络分析 → 留一法绘图、NST run → resampling → figure 均为链式衔接
- **随机种子**：所有含随机性的分析固定种子（默认 123），结果可重复
- **输出格式**：数据表一律 TSV/CSV；图一律 PDF（矢量，投稿首选）+ PNG（300/600 dpi）
- **项目特有参数**：各脚本的项目默认值（阈值、分组顺序、对比表等）均为参考脚本
  实际运行值，复现本项目时可直接使用；用于其他项目时通过命令行参数调整

## TODO

- [x] License: MIT（见仓库根目录 [LICENSE](../LICENSE)）
- [x] 已核对：无密码/token/账号凭据，仅含服务器文件路径与环境名
