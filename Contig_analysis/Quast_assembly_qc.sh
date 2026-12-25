#!/bin/bash
# ============================================================
# Quast_assembly_qc.sh — contigs 组装质量评估通用脚本（QUAST）
#
# 目的    : 对 MEGAHIT 组装得到的 contigs 批量运行 QUAST，评估组装质量
#           （N50/auN/L50、contig 数量与长度、GC 等指标）
# 输入    : 组装结果目录（默认查找 *_final.contigs.fa，模式可自定义）
#           自动按第一层子目录分组: 每个子目录 = 一个 QUAST 任务 = 一份报告
#           （与项目 quast_result 按 habitat 分组组织一致）
# 输出    : {输出目录}/{组名}/ 下的 QUAST 完整报告（report.tsv/txt/pdf、transposed_report.tsv 等）
# 依赖    : quast v5.2.0（conda 环境: quast）
#           GNU parallel（可选，缺失时串行）
#
# 关键参数（与项目实际运行一致）:
#   -m 1000                   最小 contig 长度 1000 bp（对应 quast_result_min1000）
#   --no-html --no-icarus --no-sv   跳过 HTML/Icarus/SV 检测（加速，如需完整报告用 --full_report）
#   -t 12                     每任务 12 线程 × 并行任务数 ≈ 总线程（按服务器 80 线程估算）
#
# 用法示例:
#   # 对按 habitat 子目录组织的组装结果评估（每 habitat 一份报告）
#   bash Quast_assembly_qc.sh -i /path/to/contig_analysis -o /path/to/quast_result \
#       -m 1000 -t 12 -j 6
#
#   # 对 MEGAHIT 每样本子目录输出评估（每样本一份报告）
#   bash Quast_assembly_qc.sh -i /path/to/06_megahit -o /path/to/quast_result -t 12 -j 4
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                  # 组装结果目录（必需）
OUTPUT_DIR="./quast_result"
PATTERN="*_final.contigs.fa"  # contigs fasta 匹配模式
MIN_CONTIG=1000               # 最小 contig 长度 bp（-m）
THREADS=12                    # 每个 QUAST 任务的线程数
JOBS=4                        # 并行任务数（-j × -t ≈ 总线程，按服务器线程数估算）
FULL_REPORT=0                 # 1 = 生成完整报告（含 HTML/Icarus）；0 = 跳过以加速
FORCE=0                       # 1 = 强制重跑；0 = 跳过已完成组（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Quast_assembly_qc.sh -i <组装结果目录> [选项]

必需参数:
  -i, --input     <dir>   组装结果目录（递归查找 *_final.contigs.fa）

可选参数:
  -o, --output    <dir>   输出根目录（默认: ./quast_result）
      --pattern   <str>   contigs fasta 匹配模式（默认: *_final.contigs.fa）
  -m, --min-contig <int>  最小 contig 长度 bp（默认: 1000）
  -t, --threads   <int>   每个 QUAST 任务的线程数（默认: 12）
  -j, --jobs      <int>   并行任务数（默认: 4；-j × -t 不宜超过服务器总线程数）
      --full_report       生成完整报告（含 HTML/Icarus/SV；默认跳过以加速）
  -f, --force             强制重跑（默认跳过已完成组）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)        INPUT_DIR="$2";    shift 2 ;;
        -o|--output)       OUTPUT_DIR="$2";   shift 2 ;;
        --pattern)         PATTERN="$2";      shift 2 ;;
        -m|--min-contig)   MIN_CONTIG="$2";   shift 2 ;;
        -t|--threads)      THREADS="$2";      shift 2 ;;
        -j|--jobs)         JOBS="$2";         shift 2 ;;
        --full_report)     FULL_REPORT=1;     shift 1 ;;
        -f|--force)        FORCE=1;           shift 1 ;;
        -h|--help)         usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
command -v quast.py >/dev/null 2>&1 || { echo "错误: 未找到 quast.py（本服务器: conda activate quast）"; exit 1; }

# 转为绝对路径
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)

mkdir -p "${OUTPUT_DIR}"

# ---------- 收集任务分组（第一层子目录 = 一个组；根目录下的 fasta 归为 all 组） ----------
groups=()
shopt -s nullglob

# 根目录直接包含 fasta -> all 组
root_fastas=("${INPUT_DIR}"/${PATTERN})
[[ ${#root_fastas[@]} -gt 0 ]] && groups+=("all")

# 每个第一层子目录内的 fasta -> 以子目录名为组
for sub in "${INPUT_DIR}"/*/; do
    sub_name=$(basename "${sub}")
    sub_fastas=("${sub}"${PATTERN})
    [[ ${#sub_fastas[@]} -gt 0 ]] && groups+=("${sub_name}")
done

[[ ${#groups[@]} -gt 0 ]] || {
    echo "错误: ${INPUT_DIR} 中未找到匹配 ${PATTERN} 的 fasta 文件（含一级子目录）"; exit 1; }

echo "共发现 ${#groups[@]} 个 QUAST 任务组: ${groups[*]}"

# ---------- 单组 QUAST 任务函数（供 GNU parallel 调用） ----------
# 用法: run_quast <组名>（组名 all 表示扫描根目录，其余扫描同名子目录）
run_quast() {
    set -euo pipefail   # parallel 子 shell 不继承脚本选项，须在函数内重设
    local group="$1"
    local scan_dir="${INPUT_DIR}"
    [[ "${group}" != "all" ]] && scan_dir="${INPUT_DIR}/${group}"

    local odir="${OUTPUT_DIR}/${group}"
    local olog="${OUTPUT_DIR}/${group}.log"
    local flag="${odir}/transposed_report.tsv"

    # 断点续跑: 报告已存在则跳过
    if [[ ${FORCE} -eq 0 && -s ${flag} ]]; then
        echo "[跳过] ${group} QUAST 报告已存在"
        return 0
    fi

    # 重新收集本组 fasta（避免在子进程中传递数组）
    mapfile -t fastas < <(find "${scan_dir}" -maxdepth 1 -name "${PATTERN}" -type f | sort)
    [[ ${#fastas[@]} -gt 0 ]] || { echo "警告: ${group} 无匹配 fasta，跳过"; return 0; }

    echo "[QUAST 开始] ${group}（${#fastas[@]} 个装配）"
    local qargs=( "${fastas[@]}" -t "${THREADS}" -m "${MIN_CONTIG}" -o "${odir}" )
    [[ ${FULL_REPORT} -eq 0 ]] && qargs+=( --no-html --no-icarus --no-sv )

    quast.py "${qargs[@]}" > "${olog}" 2>&1
    echo "[QUAST 完成] ${group} -> ${odir}"
}
export -f run_quast
# 导出子进程所需变量（GNU parallel 子进程只能看到已 export 的变量）
export INPUT_DIR OUTPUT_DIR PATTERN MIN_CONTIG THREADS FULL_REPORT FORCE

# ---------- 批量执行（优先 GNU parallel，缺失时串行） ----------
if command -v parallel >/dev/null 2>&1; then
    # --halt soon,fail=1: 任一任务失败即停止调度并返回非零退出码
    printf '%s\n' "${groups[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 run_quast
else
    echo "提示: 未检测到 GNU parallel，按串行方式处理"
    for g in "${groups[@]}"; do run_quast "${g}"; done
fi

# ---------- 结果校验与汇总 ----------
echo ""
echo "QUAST 评估完成。各组报告校验:"
for g in "${groups[@]}"; do
    flag="${OUTPUT_DIR}/${g}/transposed_report.tsv"
    if [[ -s ${flag} ]]; then
        n=$(( $(wc -l < "${flag}") - 1 ))   # 首行为表头，减 1 为装配数
        echo "OK   ${g}: ${n} 个装配 -> ${flag}"
    else
        echo "FAIL ${g}: 未生成 transposed_report.tsv（详见 ${OUTPUT_DIR}/${g}.log）"
    fi
done

echo ""
echo "提示: 各组 transposed_report.tsv 可合并为总表用于下游分析；"
echo "      完整报告（report.tsv/txt/pdf）位于各组目录；如需 HTML 报告重跑并加 --full_report"
