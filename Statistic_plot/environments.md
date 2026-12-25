# Statistic_plot — 软件环境记录

> 记录本模块脚本运行时的软件版本与依赖，确保分析可重复。
> 记录日期: 2026-12-25

## 本服务器（CentOS 8, 80 线程, 503 GB 内存）

### R 环境

| 项目 | 详情 |
|------|------|
| Conda 环境 | `Rsoftware`（R 4.3.3） |
| 附加库路径 | `/disk/long1996/Rlibs`（Hmisc、igraph 等部分包安装于此，脚本自动尝试加入） |
| 关键 R 包 | 见下表 |

| 脚本 | 关键 R 包 |
|------|-----------|
| `ARG_VFG_MGE_venn_proportional.R` | ggplot2 |
| `Top30_genus_stacked_bar.R` | ggplot2 + ggsci |
| `Rarefaction_curves_all_samples.R` | vegan + tidyverse |
| `Antibiotic_BC_betweenGroups.R` | vegan + dplyr + ggplot2 + RColorBrewer |
| `FEAST_source_tracking.R` | FEAST（`devtools::install_github("cozygene/FEAST")`）+ dplyr/tidyr/tibble/stringr |
| `Distance_decay_analysis.R` | vegan + ggplot2 + dplyr |
| `Cooccurrence_network_analysis.R` | Hmisc + igraph |
| `Leaveoneout_robustness_plot.R` | ggplot2 |
| `NCM_analysis.R` | minpack.lm + Hmisc + ggplot2 + patchwork |
| `NST_analysis.R` | microeco + NST + ggsci + multcompView + ggrepel |
| `PLS-PM_analysis.R` | plspm + readxl + ggplot2 + dplyr |

### Python 环境

| 脚本 | 依赖 | Conda 环境 |
|------|------|-----------|
| `Contig_ARG_VFG_MGE_statistics.py` | 仅标准库 | 任意 python3 |
| `ARG_VFG_location_plot.py` | pandas + matplotlib | `HUMAnN3`（matplotlib 3.11） |
| `Strain_ARG_VFG_correlation.py` | numpy + pandas + scipy | 含科学计算包的环境 |

## 使用前激活环境

```bash
# R 脚本（本模块大多数脚本）
conda activate Rsoftware

# Python 绘图/统计脚本
conda activate HUMAnN3   # pandas + matplotlib

# 共现网络 / NCM（Hmisc、igraph 等）
# 脚本会自动尝试加入 /disk/long1996/Rlibs 库路径
```

## 注意事项

- **FEAST**：非 CRAN 包，需 `devtools::install_github("cozygene/FEAST")` 安装；
  其 `Load_metadata` 返回格式因版本而异，脚本已做兼容处理
- **igraph 2.x**：距离类指标（介数/接近/直径）在无权副本上计算；
  拓扑步骤不要 `simplify()`（会丢弃 weight 以外的边属性）
- **microeco/NST**：零模型计算耗时（rand=1000），建议后台运行
- **plspm**：路径矩阵必须为下三角；NOMINAL 块的变量自动转 factor
- 所有 R 绘图脚本输出 PDF（cairo/Type 42 可编辑字体）+ PNG（300/600 dpi）

## 关键参数记录（与论文分析一致）

| 分析 | 关键参数 |
|------|---------|
| 共现网络 | Spearman \|rho\|>0.8、BH p<0.01、低丰度过滤 ≥0.1% |
| 留一法稳健性 | 每轮剔除 1 样本重建；bootstrap B=1000 有放回、权重=n_i·n_j |
| NCM | nlsLM 拟合 pbeta 模型（start m=0.001）、Wilson 95% CI、Poisson 对比 |
| NST | tNST、filter_thres=0.0001、bray+丰度加权、rand=1000、nworker=8、seed=123 |
| PLS-PM | plspm、bootstrap 1000 次、seed=123 |
| 稀释曲线 | 300 个对数均匀深度点（1e3~最大深度） |
| 距离衰减 | BC 相似性、Mantel/置换 9999 次、BH 校正 |
| 菌株关联 | Spearman \|rho\|≥0.8、q_BH<0.01、菌株平均丰度 ≥0.01%、检出样本 ≥5 |
| FEAST 溯源 | different_sources_flag=0、EM_iterations=1000 |
