#!/bin/bash
# ============================================================
# Metawrap_bin_refinement.sh — bins 提纯通用脚本（metaWRAP bin_refinement）
#
# 目的    : 整合多个分箱器的 bins，按完整度/污染度阈值提纯为高质量 MAGs
# 输入    : binning 输出目录（含 binning_{样本}/{分箱器}_bins/，即
#           Metawrap_binning.sh 的输出）
# 输出    : bin_refinement_{样本}/{c}_{x}_MAGs/（提纯后 bins，c=完整度阈值
#           x=污染度阈值，由 metawrap_{c}_{x}_bins 重命名，与项目命名一致）
#           + {c}_{x}_MAGs.tsv（CheckM 评估表）
# 依赖    : metawrap-mg 1.3.2（conda 环境: metawrap，内部调用 CheckM）
#           GNU parallel（可选，缺失时自动串行）
#
# 用法示例:
#   bash Metawrap_bin_refinement.sh -i /path/to/07_binning \
#       -o /path/to/08_bin_refinement -c 50 -x 10 -t 16 -j 2
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                  # binning 输出目录（必需）
OUTPUT_DIR="./08_bin_refinement"
BINNER_A="metabat2_bins"      # -A: 分箱器 A 的 bins 目录
BINNER_B="maxbin2_bins"       # -B: 分箱器 B 的 bins 目录
BINNER_C=""                   # -C: 分箱器 C（可选，如 concoct_bins）
COMPLETENESS=50               # -c: 完整度阈值 %
CONTAMINATION=10              # -x: 污染度阈值 %
THREADS=16                    # 单样本提纯线程数
JOBS=2                        # 并行样本数
FORCE=0                       # 1 = 强制重跑；0 = 跳过已完成样本（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Metawrap_bin_refinement.sh -i <binning输出目录> [选项]

必需参数:
  -i, --input     <dir>   binning 输出目录（含 binning_{样本}/{分箱器}_bins/）

可选参数:
  -o, --output    <dir>   输出根目录（默认: ./08_bin_refinement）
  -A, --binner_a  <str>   分箱器 A 的 bins 目录名（默认: metabat2_bins）
  -B, --binner_b  <str>   分箱器 B 的 bins 目录名（默认: maxbin2_bins）
  -C, --binner_c  <str>   分箱器 C 的 bins 目录名（可选，如 concoct_bins）
  -c, --completeness <int>  完整度阈值 %（默认: 50）
  -x, --contamination <int> 污染度阈值 %（默认: 10）
  -t, --threads   <int>   单样本提纯线程数（默认: 16）
  -j, --jobs      <int>   并行样本数（默认: 2）
  -f, --force             强制重跑（默认跳过已完成样本）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)         INPUT_DIR="$2";       shift 2 ;;
        -o|--output)        OUTPUT_DIR="$2";      shift 2 ;;
        -A|--binner_a)      BINNER_A="$2";        shift 2 ;;
        -B|--binner_b)      BINNER_B="$2";        shift 2 ;;
        -C|--binner_c)      BINNER_C="$2";        shift 2 ;;
        -c|--completeness)  COMPLETENESS="$2";    shift 2 ;;
        -x|--contamination) CONTAMINATION="$2";   shift 2 ;;
        -t|--threads)       THREADS="$2";         shift 2 ;;
        -j|--jobs)          JOBS="$2";            shift 2 ;;
        -f|--force)         FORCE=1;              shift 1 ;;
        -h|--help)          usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
command -v metawrap >/dev/null 2>&1 || { echo "错误: 未找到 metawrap（本服务器: conda activate metawrap）"; exit 1; }

# 转为绝对路径
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)

mkdir -p "${OUTPUT_DIR}"

# ---------- 收集样本列表（按 binning_{样本} 目录推断，并核对分箱器 bins 是否齐全） ----------
shopt -s nullglob
bin_dirs=("${INPUT_DIR}"/binning_*/)
[[ ${#bin_dirs[@]} -gt 0 ]] || { echo "错误: ${INPUT_DIR} 中未找到 binning_* 目录"; exit 1; }

samples=()
for d in "${bin_dirs[@]}"; do
    sid=$(basename "${d}")
    sid="${sid#binning_}"
    ok=1
    [[ -d "${d}${BINNER_A}" ]] || ok=0
    [[ -d "${d}${BINNER_B}" ]] || ok=0
    [[ -n "${BINNER_C}" && ! -d "${d}${BINNER_C}" ]] && ok=0
    if [[ ${ok} -eq 0 ]]; then
        echo "警告: 样本 ${sid} 缺少分箱器 bins（-A ${BINNER_A} / -B ${BINNER_B}${BINNER_C:+ / -C ${BINNER_C}}），已跳过"
        continue
    fi
    samples+=("${sid}")
done
[[ ${#samples[@]} -gt 0 ]] || { echo "错误: 没有 bins 齐全的样本"; exit 1; }

echo "共发现 ${#samples[@]} 个可提纯样本"
echo "阈值: 完整度 ≥ ${COMPLETENESS}%，污染度 ≤ ${CONTAMINATION}%"

# ---------- 单样本提纯函数（供 GNU parallel 调用） ----------
run_refine() {
    set -euo pipefail   # parallel 子 shell 不继承脚本选项，须在函数内重设
    local sid="$1"
    local odir="${OUTPUT_DIR}/bin_refinement_${sid}"
    local mags_out="${odir}/${COMPLETENESS}_${CONTAMINATION}_MAGs"   # 项目命名（重命名后）

    # 断点续跑: 提纯 MAGs 目录非空则跳过
    if [[ ${FORCE} -eq 0 && -d ${mags_out} && -n "$(ls -A "${mags_out}" 2>/dev/null)" ]]; then
        echo "[跳过] ${sid} 提纯结果已存在"
        return 0
    fi

    # metaWRAP 要求输出目录不存在，重跑前清理
    rm -rf "${odir}"

    echo "[提纯开始] ${sid}"
    local cargs=()
    [[ -n "${BINNER_C}" ]] && cargs=(-C "${INPUT_DIR}/binning_${sid}/${BINNER_C}")
    metawrap bin_refinement \
        -o "${odir}" \
        -A "${INPUT_DIR}/binning_${sid}/${BINNER_A}" \
        -B "${INPUT_DIR}/binning_${sid}/${BINNER_B}" \
        "${cargs[@]}" \
        -c "${COMPLETENESS}" -x "${CONTAMINATION}" \
        -t "${THREADS}" \
        > "${OUTPUT_DIR}/bin_refinement_${sid}.log" 2>&1

    # 重命名为项目命名（50_10_MAGs / 50_10_MAGs.tsv，参考 metawrap_result）
    local raw_bins="${odir}/metawrap_${COMPLETENESS}_${CONTAMINATION}_bins"
    mv "${raw_bins}" "${mags_out}"
    [[ -f "${raw_bins}.stats" ]] && mv "${raw_bins}.stats" "${mags_out}.tsv"

    # 清理 CheckM 临时工作目录（质量表已保留于 {c}_{x}_MAGs.tsv）
    rm -rf "${odir}/binsA.checkm" "${odir}/binsA.tmp"

    local n
    n=$(ls "${mags_out}"/*.fa 2>/dev/null | wc -l || true)
    echo "[提纯完成] ${sid}: ${n} 个 MAGs（质量表见 ${mags_out}.tsv）"
}
export -f run_refine
# 导出子进程所需变量（GNU parallel 子进程只能看到已 export 的变量）
export INPUT_DIR OUTPUT_DIR BINNER_A BINNER_B BINNER_C COMPLETENESS CONTAMINATION THREADS FORCE

# ---------- 批量执行（优先 GNU parallel，缺失时串行） ----------
if command -v parallel >/dev/null 2>&1; then
    # --halt soon,fail=1: 任一任务失败即停止调度并返回非零退出码
    printf '%s\n' "${samples[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 run_refine
else
    echo "提示: 未检测到 GNU parallel，按串行方式处理"
    for sid in "${samples[@]}"; do run_refine "${sid}"; done
fi

echo ""
echo "bins 提纯完成。输出目录: ${OUTPUT_DIR}"
echo "  bin_refinement_{样本}/${COMPLETENESS}_${CONTAMINATION}_MAGs/*.fa   提纯后 MAGs"
echo "  bin_refinement_{样本}/${COMPLETENESS}_${CONTAMINATION}_MAGs.tsv    CheckM 质量评估表"
