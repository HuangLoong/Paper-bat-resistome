#!/bin/bash
# ============================================================
# Plascad_plasmid_classification.sh — 质粒 contigs PlasCAD 分型通用脚本
# （对 PlasFlow 预测的质粒 contigs 进行 MOB/MPF 分型，判断可接合/可移动性）
#
# 目的    : 对 PlasFlow 预测为质粒的 contigs（*_plasflow.tsv_plasmids.fasta）
#           运行 PlasCAD，输出质粒分类汇总（接合型/可移动不可接合型等）
# 流程    : 输入质粒 fasta 复制到输出目录 -> 逐任务运行 Plascad -i
#           （PlasCAD 输出固定在输入 fasta 同目录，故在输出目录内运行）
# 输入    : 输入目录中的质粒 fasta（默认匹配 *_plasflow.tsv_plasmids.fasta，
#           即 Plasflow_plasmid_prediction.sh 的直接输出，后缀可自定义）
# 输出    : {标签}_plasmids_plasmids_classification_sum.txt   质粒分类汇总
#           {标签}_plasmids_Conj_plasmids_loc_sum.txt          接合质粒定位汇总
#           {标签}_plasmids_Conjugative_plasmids_map           接合质粒图谱
#           {标签}_plasmids_mob_unconj_plasmids_loc_sum.txt    可移动非接合质粒汇总
# 依赖    : Plascad v1.17 + blastp/prodigal/hmmsearch/makeblastdb
#           （conda 环境: Plascad，运行前需先激活使其依赖进入 PATH）
#           GNU parallel（可选，缺失时串行）
#
# 用法示例:
#   # 处理 PlasFlow 输出目录中的所有质粒 fasta（ACC/VCC 各一个任务）
#   bash Plascad_plasmid_classification.sh -i /path/to/plasflow_prediction \
#       -o /path/to/plascad_classification -j 2
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                              # 输入目录（必需，含质粒 fasta）
OUTPUT_DIR="./plascad_classification"
SUFFIX="_plasflow.tsv_plasmids.fasta"     # 质粒 fasta 文件后缀（PlasFlow 输出命名）
PLASCAD=""                                # Plascad 路径（留空=自动查找 PATH）
JOBS=2                                    # 并行任务数
FORCE=0                                   # 1 = 强制重跑；0 = 跳过已完成任务（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Plascad_plasmid_classification.sh -i <输入目录> [选项]

必需参数:
  -i, --input     <dir>   输入目录（含 *_plasflow.tsv_plasmids.fasta 质粒 fasta）

可选参数:
  -o, --output    <dir>   输出目录（默认: ./plascad_classification）
      --suffix    <str>   质粒 fasta 文件后缀（默认: _plasflow.tsv_plasmids.fasta）
      --plascad   <path>  Plascad 路径（留空=自动查找 PATH）
  -j, --jobs      <int>   并行任务数（默认: 2）
  -f, --force             强制重跑（默认跳过已完成任务）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)      INPUT_DIR="$2";  shift 2 ;;
        -o|--output)     OUTPUT_DIR="$2"; shift 2 ;;
        --suffix)        SUFFIX="$2";     shift 2 ;;
        --plascad)       PLASCAD="$2";    shift 2 ;;
        -j|--jobs)       JOBS="$2";       shift 2 ;;
        -f|--force)      FORCE=1;         shift 1 ;;
        -h|--help)       usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }

[[ -n "${PLASCAD}" ]] || PLASCAD=$(command -v Plascad 2>/dev/null || true)
[[ -n "${PLASCAD}" && -f "${PLASCAD}" ]] || {
    echo "错误: 未找到 Plascad（本服务器: conda activate Plascad，或用 --plascad 指定）"; exit 1; }

# PlasCAD 依赖检查（其内部按 PATH 调用 blastp/prodigal/hmmsearch）
for dep in blastp prodigal hmmsearch makeblastdb; do
    command -v "${dep}" >/dev/null 2>&1 || {
        echo "错误: 未找到 ${dep}。请先 conda activate Plascad 再运行本脚本"; exit 1; }
done

# 转为绝对路径
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)

mkdir -p "${OUTPUT_DIR}"

# ---------- 收集任务（每个匹配的质粒 fasta = 一个任务，标签 = 文件前缀） ----------
shopt -s nullglob
fa_files=("${INPUT_DIR}"/*"${SUFFIX}")
[[ ${#fa_files[@]} -gt 0 ]] || { echo "错误: ${INPUT_DIR} 中未找到匹配 *${SUFFIX} 的文件"; exit 1; }

tags=()
for f in "${fa_files[@]}"; do
    tags+=("$(basename "${f}" "${SUFFIX}")")
done
echo "共发现 ${#tags[@]} 个 PlasCAD 任务: ${tags[*]}"

# ---------- 单任务函数（供 GNU parallel 调用） ----------
run_plascad() {
    set -euo pipefail   # parallel 子 shell 不继承脚本选项，须在函数内重设
    local tag="$1"
    local src="${INPUT_DIR}/${tag}${SUFFIX}"
    local work="${OUTPUT_DIR}/${tag}"
    local done_flag="${work}/${tag}_plasmids_plasmids_classification_sum.txt"

    # 断点续跑: 分类汇总已存在则跳过
    if [[ ${FORCE} -eq 0 && -s ${done_flag} ]]; then
        echo "[跳过] ${tag} PlasCAD 结果已存在"
        return 0
    fi

    echo "[PlasCAD 开始] ${tag}"
    # 每个任务独立子目录: 复制质粒 fasta 后运行，PlasCAD 输出固定在同目录
    mkdir -p "${work}"
    cp "${src}" "${work}/${tag}_plasmids.fasta"

    # 记录质粒条数
    local n_plas
    n_plas=$(grep -c '^>' "${work}/${tag}_plasmids.fasta" || true)

    (
        cd "${work}"
        "${PLASCAD}" -i "${tag}_plasmids.fasta" > "${tag}_plascad.log" 2>&1
    )

    if [[ -s ${done_flag} ]]; then
        echo "[PlasCAD 完成] ${tag}（${n_plas} 条质粒）"
    else
        echo "[PlasCAD 异常] ${tag}: 未生成分类汇总，详见 ${work}/${tag}_plascad.log"
        return 1
    fi
}
export -f run_plascad
# 导出子进程所需变量（GNU parallel 子进程只能看到已 export 的变量）
export INPUT_DIR OUTPUT_DIR SUFFIX PLASCAD FORCE

# ---------- 批量执行（优先 GNU parallel，缺失时串行） ----------
if command -v parallel >/dev/null 2>&1; then
    # --halt soon,fail=1: 任一任务失败即停止调度并返回非零退出码
    printf '%s\n' "${tags[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 run_plascad
else
    echo "提示: 未检测到 GNU parallel，按串行方式处理"
    for tag in "${tags[@]}"; do run_plascad "${tag}"; done
fi

# ---------- 结果汇总 ----------
echo ""
echo "PlasCAD 质粒分型完成。输出目录: ${OUTPUT_DIR}"
for tag in "${tags[@]}"; do
    sum_file="${OUTPUT_DIR}/${tag}/${tag}_plasmids_plasmids_classification_sum.txt"
    if [[ -s ${sum_file} ]]; then
        echo "== ${tag} 分类汇总 =="
        cat "${sum_file}"
    else
        echo "== ${tag}: 失败（详见 ${tag}/${tag}_plascad.log） =="
    fi
done
