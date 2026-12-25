#!/bin/bash
# ============================================================
# Megahit_assembly.sh — clean reads contig 组装通用脚本
# （MEGAHIT 宏基因组组装：每样本单独组装）
#
# 目的    : 对去宿主后的双端 clean reads 进行 de novo 组装，生成 contigs
# 输入    : 去宿主后双端 reads（默认 *_R1.host_removed.fastq.gz / _R2，后缀可自定义）
# 输出    : 每样本一个输出目录，含 megahit 完整输出 + 重命名的
#           {sample}_final.contigs.fa（与项目 megahit_result 命名一致）
# 依赖    : megahit v1.2.9（conda 环境: megahit）
#           GNU parallel（可选，缺失时自动串行）
#
# 关键参数（与项目实际运行一致）:
#   --k-list 21,39,59,79,99,119,141   k-mer 列表
#   --min-contig-len 1000             最短 contig 长度（1000 bp，对应 quast_result_min1000）
#   -m 0.6                             内存上限比例（默认 0.6 = 可用内存的 60%）
#
# 用法示例:
#   bash Megahit_assembly.sh -i /path/to/02_dehost -o /path/to/06_megahit -t 32 -j 2
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                              # 输入目录（必需）
OUTPUT_DIR="./06_megahit"
THREADS=32                                # megahit 单任务线程数（-t）
JOBS=2                                    # 并行样本数（megahit 内存大户，按内存估算）
MEM=0.6                                   # megahit -m 内存上限比例（0.6 = 60% 可用内存）
K_LIST="21,39,59,79,99,119,141"           # k-mer 列表（项目实际使用值）
MIN_CONTIG_LEN=1000                       # 最短 contig 长度（bp）
SUFFIX1="_R1.host_removed.fastq.gz"       # 输入 R1 后缀（去宿主输出默认命名）
SUFFIX2="_R2.host_removed.fastq.gz"       # 输入 R2 后缀
FORCE=0                                   # 1 = 强制重跑；0 = 跳过已完成样本（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Megahit_assembly.sh -i <输入目录> [选项]

必需参数:
  -i, --input     <dir>   去宿主后双端 clean reads 目录

可选参数:
  -o, --output    <dir>   输出根目录（默认: ./06_megahit）
  -t, --threads   <int>   megahit 单任务线程数（默认: 32）
  -j, --jobs      <int>   并行样本数（默认: 2，megahit 内存大户，勿设过大）
  -m, --memory    <num>   megahit 内存上限比例（默认: 0.6，即可用内存的 60%）
      --k-list    <str>   k-mer 列表（默认: 21,39,59,79,99,119,141）
      --min-contig-len <int>
                          最短 contig 长度 bp（默认: 1000）
  -1, --suffix1   <str>   输入 R1 后缀（默认: _R1.host_removed.fastq.gz）
  -2, --suffix2   <str>   输入 R2 后缀（默认: _R2.host_removed.fastq.gz）
  -f, --force             强制重跑（默认跳过已完成任务）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)          INPUT_DIR="$2";       shift 2 ;;
        -o|--output)         OUTPUT_DIR="$2";      shift 2 ;;
        -t|--threads)        THREADS="$2";         shift 2 ;;
        -j|--jobs)           JOBS="$2";            shift 2 ;;
        -m|--memory)         MEM="$2";             shift 2 ;;
        --k-list)            K_LIST="$2";          shift 2 ;;
        --min-contig-len)    MIN_CONTIG_LEN="$2";  shift 2 ;;
        -1|--suffix1)        SUFFIX1="$2";         shift 2 ;;
        -2|--suffix2)        SUFFIX2="$2";         shift 2 ;;
        -f|--force)          FORCE=1;              shift 1 ;;
        -h|--help)           usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
[[ "${SUFFIX1}" != "${SUFFIX2}" ]] || { echo "错误: R1/R2 后缀不能相同"; exit 1; }
command -v megahit >/dev/null 2>&1 || { echo "错误: 未找到 megahit（本服务器: conda activate megahit）"; exit 1; }

# 转为绝对路径
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)

mkdir -p "${OUTPUT_DIR}"

# ---------- 收集样本列表（按 R1 文件推断样本 ID，并核对 R2 是否成对） ----------
shopt -s nullglob
r1_files=("${INPUT_DIR}"/*"${SUFFIX1}")
[[ ${#r1_files[@]} -gt 0 ]] || { echo "错误: ${INPUT_DIR} 中未找到匹配 *${SUFFIX1} 的文件"; exit 1; }

samples=()
for f in "${r1_files[@]}"; do
    base=$(basename "${f}")
    sid="${base%${SUFFIX1}}"
    if [[ ! -f "${INPUT_DIR}/${sid}${SUFFIX2}" ]]; then
        echo "警告: 样本 ${sid} 缺少 R2 文件 (${sid}${SUFFIX2})，已跳过"
        continue
    fi
    samples+=("${sid}")
done
[[ ${#samples[@]} -gt 0 ]] || { echo "错误: 没有找到完整的双端样本"; exit 1; }

echo "共发现 ${#samples[@]} 个双端样本"
echo "组装参数: --k-list ${K_LIST}；--min-contig-len ${MIN_CONTIG_LEN}；-m ${MEM}"

# ---------- 单样本组装函数（供 GNU parallel 调用） ----------
# 用法: run_megahit <样本ID> <R1> <R2>
run_megahit() {
    set -euo pipefail   # parallel 子 shell 不继承脚本选项，须在函数内重设
    local task="$1"; shift
    local r1="$1"; shift
    local r2="$1"
    local odir="${OUTPUT_DIR}/${task}"
    local done_flag="${odir}/${task}_final.contigs.fa"

    # 断点续跑: 完成标志存在则跳过
    if [[ ${FORCE} -eq 0 && -s ${done_flag} ]]; then
        echo "[跳过] ${task} 组装结果已存在"
        return 0
    fi

    # 残留的不完整输出目录（上次失败）删除后重建；组装中间文件可再生
    if [[ -d ${odir} ]]; then
        echo "[清理] ${task} 输出目录不完整，删除重建"
        rm -rf "${odir}"
    fi

    echo "[组装开始] ${task}"
    megahit -1 "${r1}" -2 "${r2}" \
        -t "${THREADS}" -m "${MEM}" \
        --k-list "${K_LIST}" \
        --min-contig-len "${MIN_CONTIG_LEN}" \
        -o "${odir}" \
        > "${odir}".log 2>&1

    # 重命名最终 contigs，与项目 megahit_result 命名一致（保留原始 final.contigs.fa）
    cp "${odir}/final.contigs.fa" "${done_flag}"
    echo "[组装完成] ${task} -> ${done_flag}"
}
export -f run_megahit
# 导出子进程所需变量（GNU parallel 子进程只能看到已 export 的变量）
export INPUT_DIR OUTPUT_DIR THREADS MEM K_LIST MIN_CONTIG_LEN FORCE

# ---------- 每样本单独组装（优先 GNU parallel，缺失时串行） ----------
if command -v parallel >/dev/null 2>&1; then
    # --halt soon,fail=1: 任一任务失败即停止调度并返回非零退出码
    printf '%s\n' "${samples[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 \
        run_megahit {} "${INPUT_DIR}/{}${SUFFIX1}" "${INPUT_DIR}/{}${SUFFIX2}"
else
    echo "提示: 未检测到 GNU parallel，按串行方式处理"
    for sid in "${samples[@]}"; do
        run_megahit "${sid}" "${INPUT_DIR}/${sid}${SUFFIX1}" "${INPUT_DIR}/${sid}${SUFFIX2}"
    done
fi

echo ""
echo "组装完成。输出目录: ${OUTPUT_DIR}"
echo "  {sample}/{sample}_final.contigs.fa   最终 contigs（重命名副本）"
echo "  {sample}/final.contigs.fa            megahit 原始输出"
echo "  {sample}/log、options.json           megahit 运行日志与参数记录"
echo ""
echo "提示: 可用 QUAST 评估组装质量（本服务器: conda activate quast）:"
echo "  quast.py ${OUTPUT_DIR}/*/*_final.contigs.fa -t 40 -o quast_result_min${MIN_CONTIG_LEN}"
