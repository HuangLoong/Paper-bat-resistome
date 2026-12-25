# Paper-bat-resistome

Companion analysis code and scripts for the study: *Strain-level genetic context reveals the transmission of emerging contaminants across foraging areas and bat roosts.*
<img width="3002" height="1278" alt="Long&#39;s First Illustration300dpi" src="https://github.com/user-attachments/assets/17f2c614-09ad-4a77-bc25-ab40976acab7" />

营养级传递（Trophic transfer）项目论文分析的完整代码库，
涵盖从原始测序数据预处理到统计分析与绘图的全部流程。

## 模块总览

| 模块 | 内容 | 脚本数 |
|------|------|-------|
| [`Data_Preprocessing/`](Data_Preprocessing/) | fastp 质控、bowtie2 去宿主 | 2 |
| [`Read_analysis/`](Read_analysis/) | ARG/VFG 注释、物种注释、菌株注释、机制/风险注释 | 4 |
| [`Contig_analysis/`](Contig_analysis/) | MEGAHIT 组装、QUAST 评估、contig ARG/VFG 注释、质粒预测与分型、MGE 注释 | 6 |
| [`Bin_analysis/`](Bin_analysis/) | 分箱、提纯、CheckM 质检、dRep 去冗余、GTDB 分类、MAG 注释、MetaCHIP HGT | 7 |
| [`Statistic_plot/`](Statistic_plot/) | 群落组装（NCM/NST/PLS-PM）、网络、溯源、距离衰减、相关性与绘图 | 14 |
| [`Metadata/`](Metadata/) | 样本元数据表（含 SRA 登录号）与论文图件 | — |

## 分析流程

```
原始 reads → 质控/去宿主 → reads 水平注释 → 组装 → contig 注释/质粒/MGE
                                          ↘ 分箱 → MAGs → 分类/注释/HGT
所有层面结果 → 统计分析与发表级绘图
```

## 使用说明

- **每个模块目录内有独立的 README.md 和 environments.md**：
  README 包含该模块的流程说明、各脚本用法与示例命令；
  environments 记录软件版本、conda 环境名与数据库路径
- 脚本均为通用化设计：命令行参数化输入输出，默认值取自论文实际运行参数；
  步骤间命名互相衔接，按模块顺序可直接串联
- 各脚本默认**断点续跑**（关键输出存在即跳过），`-f` 强制重跑
- R 脚本输出 PDF（矢量）+ PNG，数据表为 TSV/CSV，随机分析均固定种子

## 复现提示

1. 按各模块 environments.md 创建 conda 环境并准备数据库
2. 从 `Data_Preprocessing/` 开始，按 README 中的示例命令依次执行
3. 默认参数即论文分析所用参数，用于其他项目时通过命令行调整

## TODO

- [x] License: 本仓库采用 MIT 许可证（见 [LICENSE](LICENSE)）
- [x] 已核对：仓库仅含服务器文件路径与 conda 环境名，无密码/token/账号凭据
