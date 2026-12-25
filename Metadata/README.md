# Metadata — 样本元数据与论文图件

## 文件说明

| 文件 | 内容 |
|------|------|
| `metadata.xlsx` | 样本元数据表：Sample ID / Habitat / Sampling date / Clean reads / Clean bases (Gbp) / Q30 (%) / Accession No. (SRA 登录号) / Antibiotics detection |
| `Conceptual_diagram.png` | 论文概念示意图 |
| `Bioinfomatics_workflow.tif` | 生物信息学分析流程图（高分辨率 TIFF） |

## 说明

- `metadata.xlsx` 为全部模块共用的样本信息表：脚本中的 `--metadata` 参数、
  各模块 README 示例命令引用的分组信息均与此表对应
- 序列数据原始文件存于 NCBI SRA（Accession No. 列），本仓库不包含测序数据
