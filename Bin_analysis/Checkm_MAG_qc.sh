#!/bin/bash
# ============================================================
# Checkm_MAG_qc.sh — bins/MAGs 质量评估通用脚本（CheckM lineage_wf）
#
# 目的    : 对 bin_refinement 输出的 bins 运行 CheckM 谱系工作流，
#           评估每个 bin 的完整度/污染度/菌株异质性等质量指标
# 输入    : bin_refinement 输出目录（含 bin_refinement_{样本}/{bins_dir}/）
# 输出    : 就地写入各样本目录（与项目 metawrap_result/bin_refinement 布局一致）:
#             bin_refinement_{样本}/quality_report.tsv    CheckM 质量评估表（--tab_table 制表符格式）
#             bin_refinement_{样本}/checkm/               CheckM 工作目录
# 依赖    : checkm-genome 1.0.12（conda 环境: metawrap，含 CheckM 参考数据库）
#           GNU parallel（可选，缺失时自动串行）
#
# 说明    : 项目实际对 binsAB（各分箱器合并后的全部候选 bins）做质检，
#           下游按完整度/污染度进一步筛选 MAGs；如只评估最终提纯 bins，
#           可用 --bins_dir 50_10_MAGs
#
# 用法示例:
#   bash Checkm_MAG_qc.sh -i /path/to/08_bin_refinement -t 32 -j 2
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                    # bin_refinement 输出目录（必需）
BINS_DIR="binsAB"               # 待质检的 bins 子目录名（项目实际值；最终提纯 bins 为 50_10_MAGs）
EXT="fa"                        # bins 文件扩展名（-x）
THREADS=32                      # CheckM 线程数（-t）
PPLACER_THREADS=32              # pplacer 线程数（--pplacer_threads，上限 32）
JOBS=2                          # 并行样本数（-j × -t 勿超服务器总线程）
FORCE=0                         # 1 = 强制重跑；0 = 跳过已完成样本（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Checkm_MAG_qc.sh -i <bin_refinement输出目录> [选项]

必需参数:
  -i, --input     <dir>   bin_refinement 输出目录（含 bin_refinement_{样本}/{bins_dir}/）

可选参数:
      --bins_dir  <str>   待质检的 bins 子目录名（默认: binsAB；最终提纯 bins 为 50_10_MAGs）
      --ext       <str>   bins 文件扩展名（默认: fa）
  -t, --threads   <int>   CheckM 线程数（默认: 32）
      --pplacer_threads <int>  pplacer 线程数（默认: 32，工具上限 32）
  -j, --jobs      <int>   并行样本数（默认: 2）
  -f, --force             强制重跑（默认跳过已完成样本）
  -h, --help              显示本帮助信息

说明: 质检报告就地写入 bin_refinement_{样本}/（quality_report.tsv + checkm/），
     与项目 metawrap_result/bin_refinement 布局一致。
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)          INPUT_DIR="$2";        shift 2 ;;
        --bins_dir)          BINS_DIR="$2";         shift 2 ;;
        --ext)               EXT="$2";              shift 2 ;;
        -t|--threads)        THREADS="$2";          shift 2 ;;
        --pplacer_threads)   PPLACER_THREADS="$2";  shift 2 ;;
        -j|--jobs)           JOBS="$2";             shift 2 ;;
        -f|--force)          FORCE=1;               shift 1 ;;
        -h|--help)           usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
command -v checkm >/dev/null 2>&1 || { echo "错误: 未找到 checkm（本服务器: conda activate metawrap）"; exit 1; }

# 转为绝对路径
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)

# ---------- 收集样本列表（按 bin_refinement_{样本} 目录推断，并核对 bins 目录） ----------
shopt -s nullglob
ref_dirs=("${INPUT_DIR}"/bin_refinement_*/)
[[ ${#ref_dirs[@]} -gt 0 ]] || { echo "错误: ${INPUT_DIR} 中未找到 bin_refinement_* 目录"; exit 1; }

samples=()
for d in "${ref_dirs[@]}"; do
    sid=$(basename "${d}")
    sid="${sid#bin_refinement_}"
    if [[ ! -d "${d}${BINS_DIR}" ]]; then
        echo "警告: 样本 ${sid} 缺少 ${BINS_DIR} 目录，已跳过（可 --bins_dir 指定其他子目录）"
        continue
    fi
    samples+=("${sid}")
done
[[ ${#samples[@]} -gt 0 ]] || { echo "错误: 没有含 ${BINS_DIR} 的样本"; exit 1; }

echo "共发现 ${#samples[@]} 个待质检样本。bins 子目录: ${BINS_DIR}"

# ---------- 单样本质检函数（供 GNU parallel 调用） ----------
run_checkm() {
    set -euo pipefail   # parallel 子 shell 不继承脚本选项，须在函数内重设
    local sid="$1"
    local sdir="${INPUT_DIR}/bin_refinement_${sid}"
    local bins="${sdir}/${BINS_DIR}"
    local report="${sdir}/quality_report.tsv"
    local work="${sdir}/checkm"

    # 断点续跑: 质量报告已存在则跳过
    if [[ ${FORCE} -eq 0 && -s ${report} ]]; then
        echo "[跳过] ${sid} 质检报告已存在"
        return 0
    fi

    local n_bins
    n_bins=$(ls "${bins}"/*."${EXT}" 2>/dev/null | wc -l || true)
    [[ ${n_bins} -gt 0 ]] || { echo "警告: ${sid} 的 ${BINS_DIR} 无 *.${EXT} 文件，跳过"; return 0; }

    # CheckM 要求工作目录不存在，重跑前清理
    rm -rf "${work}"

    echo "[CheckM 开始] ${sid}（${n_bins} 个 bins）"
    # lineage_wf: 谱系特异工作流（完整度/污染度/菌株异质性）；
    # --tab_table 输出制表符格式；报告与工作目录就地写入样本目录
    checkm lineage_wf \
        -x "${EXT}" \
        -t "${THREADS}" \
        --pplacer_threads "${PPLACER_THREADS}" \
        --tab_table \
        -f "${report}" \
        "${bins}" \
        "${work}" \
        > "${INPUT_DIR}/checkm_${sid}.log" 2>&1

    echo "[CheckM 完成] ${sid} -> ${report}"
}
export -f run_checkm
# 导出子进程所需变量（GNU parallel 子进程只能看到已 export 的变量）
export INPUT_DIR BINS_DIR EXT THREADS PPLACER_THREADS FORCE

# ---------- 批量执行（优先 GNU parallel，缺失时串行） ----------
if command -v parallel >/dev/null 2>&1; then
    # --halt soon,fail=1: 任一任务失败即停止调度并返回非零退出码
    printf '%s\n' "${samples[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 run_checkm
else
    echo "提示: 未检测到 GNU parallel，按串行方式处理"
    for sid in "${samples[@]}"; do run_checkm "${sid}"; done
fi

# ---------- 结果校验与汇总 ----------
echo ""
echo "CheckM 质检完成。各样本报告校验:"
for sid in "${samples[@]}"; do
    report="${INPUT_DIR}/bin_refinement_${sid}/quality_report.tsv"
    if [[ -s ${report} ]]; then
        n=$(( $(wc -l < "${report}") - 1 ))
        echo "OK   ${sid}: ${n} 个 bins -> ${report}"
    else
        echo "FAIL ${sid}: 未生成 quality_report.tsv（详见 ${INPUT_DIR}/checkm_${sid}.log）"
    fi
done

echo ""
echo "提示: quality_report.tsv 含 Bin Id / Completeness / Contamination / Strain heterogeneity 等列，"
echo "      可用于按质量阈值（如完整度 ≥70%、污染度 ≤10%）筛选高质量 MAGs"
