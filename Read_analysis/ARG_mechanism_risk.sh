#!/bin/bash
# ============================================================
# ARG_mechanism_risk.sh — ARGs 抗性机制与风险等级注释通用脚本
#
# 目的    : 对 ARGs-OAP 丰度表（normalized_cell.gene.txt）中的 ARG 基因，
#           按 ARG 风险排序表（Zhang et al. 2021 risk ranking, rank I-IV）
#           注释其抗性机制（Mechanism.group）与风险等级（rank）
# 输入    : ARGs-OAP stage_two 输出的 normalized_cell.gene.txt
#           （表头: gene + 样本列；行 = ARG 基因，值 = 按细胞数标准化丰度）
# 输出    : {prefix}mechanism_cell.gene.txt   丰度表 + Mechanism.group 列
#           {prefix}risk_cell.gene.txt        丰度表 + rank 列
# 依赖    : python3 + pandas
#
# 数据库（风险排序表，默认值来自本服务器）:
#   /mnt/LONG/Database/SARGv3.2.1-S/ARGriskRank/riskranking_20220927_rankI_225.txt
#   关键列: variant（基因 ID）、rank（风险等级 I-IV）、Mechanism.group（抗性机制）
#
# 用法示例:
#   # 同时注释机制与风险（输出默认名）
#   bash ARG_mechanism_risk.sh -i /path/to/normalized_cell.gene.txt -o /path/to/out
#
#   # 分组运行（输出加组名前缀，如 Insect_mechanism_cell.gene.txt）
#   bash ARG_mechanism_risk.sh -i /path/to/normalized_cell.gene.txt \
#       -o /path/to/out --prefix Insect_
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_FILE=""                                # 丰度表 normalized_cell.gene.txt（必需）
OUTPUT_DIR="."                               # 输出目录
PREFIX=""                                    # 输出文件名前缀（如 Insect_）
RISK_TABLE="/mnt/LONG/Database/SARGv3.2.1-S/ARGriskRank/riskranking_20220927_rankI_225.txt"
MODE="both"                                  # both|mechanism|risk
PYTHON=""                                    # python3 路径（留空=自动查找，需含 pandas）
FORCE=0                                      # 1 = 强制重跑；0 = 输出已存在则跳过
# --------------------------------

usage() {
    cat <<EOF
用法: bash ARG_mechanism_risk.sh -i <normalized_cell.gene.txt> [选项]

必需参数:
  -i, --input     <file>  ARGs-OAP 丰度表（normalized_cell.gene.txt，含 gene 列）

可选参数:
  -o, --output    <dir>   输出目录（默认: ./）
      --prefix    <str>   输出文件名前缀（如 Insect_ -> Insect_mechanism_cell.gene.txt）
      --risk_table <file> 风险排序表（默认: /mnt/LONG/Database/SARGv3.2.1-S/ARGriskRank/）
  -m, --mode      <str>   注释类型: both（默认）| mechanism | risk
      --python    <path>  python3 路径（留空=自动查找，需含 pandas）
  -f, --force             强制重跑（默认输出已存在则跳过）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)      INPUT_FILE="$2";  shift 2 ;;
        -o|--output)     OUTPUT_DIR="$2";  shift 2 ;;
        --prefix)        PREFIX="$2";      shift 2 ;;
        --risk_table)    RISK_TABLE="$2";  shift 2 ;;
        -m|--mode)       MODE="$2";        shift 2 ;;
        --python)        PYTHON="$2";      shift 2 ;;
        -f|--force)      FORCE=1;          shift 1 ;;
        -h|--help)       usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_FILE}" ]] || { echo "错误: 必须指定输入文件 -i"; usage; exit 1; }
[[ -f "${INPUT_FILE}" ]] || { echo "错误: 输入文件不存在: ${INPUT_FILE}"; exit 1; }
[[ -f "${RISK_TABLE}" ]] || { echo "错误: 风险排序表不存在: ${RISK_TABLE}"; exit 1; }
[[ "${MODE}" == "both" || "${MODE}" == "mechanism" || "${MODE}" == "risk" ]] || {
    echo "错误: -m 仅支持 both/mechanism/risk"; usage; exit 1; }

# python3（需 pandas）
if [[ -n "${PYTHON}" ]]; then
    [[ -f "${PYTHON}" ]] || { echo "错误: --python 指定的解释器不存在: ${PYTHON}"; exit 1; }
else
    PYTHON=$(command -v python3 2>/dev/null || true)
fi
[[ -n "${PYTHON}" ]] || { echo "错误: 未找到 python3"; exit 1; }
"${PYTHON}" -c "import pandas" 2>/dev/null || {
    echo "错误: python3 缺少 pandas（本服务器可 conda activate mobileOG 后运行）"
    exit 1
}

mkdir -p "${OUTPUT_DIR}"

# ---------- 映射注释（左连接: 丰度表.gene ↔ 风险表.variant） ----------
run_map() {
    # $1 = 注释列（Mechanism.group 或 rank）；$2 = 输出文件名
    local col="$1"; local outname="$2"
    local outfile="${OUTPUT_DIR}/${PREFIX}${outname}"
    [[ ${FORCE} -eq 1 || ! -s ${outfile} ]] || { echo "[跳过] ${outfile} 已存在"; return 0; }

    echo "[注释 ${col}] ${INPUT_FILE} -> ${outfile}"
    "${PYTHON}" - "${INPUT_FILE}" "${RISK_TABLE}" "${outfile}" "${col}" <<'PYEOF'
import sys
import pandas as pd

ab_file, risk_file, out_file, col = sys.argv[1:5]

# 丰度表: gene + 样本列
ab = pd.read_csv(ab_file, sep="\t")
# 风险排序表: 提取 variant 与目标注释列
risk = pd.read_csv(risk_file, sep="\t")
risk_sub = risk[["variant", col]]

# 左连接: 丰度表基因 ↔ 风险表 variant（未匹配基因保留，注释列为空）
merged = pd.merge(ab, risk_sub, how="left", left_on="gene", right_on="variant")
merged.to_csv(out_file, sep="\t", index=False)

n_total = len(merged)
n_hit = merged[col].notna().sum()
print(f"完成: {n_total} 个基因, {n_hit} 个获得 {col} 注释", file=sys.stderr)
PYEOF
}

if [[ "${MODE}" == "both" || "${MODE}" == "mechanism" ]]; then
    run_map "Mechanism.group" "mechanism_cell.gene.txt"
fi
if [[ "${MODE}" == "both" || "${MODE}" == "risk" ]]; then
    run_map "rank" "risk_cell.gene.txt"
fi

echo ""
echo "ARG 机制/风险注释完成。输出目录: ${OUTPUT_DIR}"
echo "  机制注释: ${PREFIX}mechanism_cell.gene.txt（Mechanism.group 列）"
echo "  风险注释: ${PREFIX}risk_cell.gene.txt（rank 列: I 级最高风险）"
