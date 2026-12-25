#!/bin/bash
# ============================================================
# Metawrap_binning.sh — contigs 分箱通用脚本（metaWRAP binning，每样本独立分箱）
#
# 目的    : 对每样本组装 contigs 用多个分箱器进行宏基因组分箱，生成 bins（MAG 候选）
# 输入    : 每样本组装 contigs（{sample}_final.contigs.fa）+ 对应去宿主双端 reads
# 输出    : binning_{样本}/{分箱器}_bins/（如 metabat2_bins、maxbin2_bins、concoct_bins）
# 依赖    : metawrap-mg 1.3.2（conda 环境: metawrap，内含 metabat2/maxbin2/concoct/
#           checkm/bwa/samtools）；GNU parallel（可选，缺失时自动串行）
#
# 用法示例:
#   bash Metawrap_binning.sh -a /path/to/06_megahit -r /path/to/02_dehost \
#       -o /path/to/07_binning -t 24 -m 100 -j 2 --binners "metabat2 maxbin2 concoct"
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
ASM_DIR=""                                # 组装 contigs 目录（必需）
READS_DIR=""                              # 去宿主 reads 目录（必需）
OUTPUT_DIR="./07_binning"
THREADS=24                                # 单样本分箱线程数
MEM=100                                   # 单样本内存上限（GB）
JOBS=2                                    # 并行样本数（-j × -t ≤ 总线程；-j × -m ≤ 总内存）
BINNERS="metabat2 maxbin2"                # 分箱器（空格分隔，可选: metabat2 maxbin2 concoct）
CONTIG_SUFFIX="_final.contigs.fa"         # 组装 contigs 文件后缀
SUFFIX1="_R1.host_removed.fastq.gz"       # 输入 R1 后缀（去宿主输出默认命名）
SUFFIX2="_R2.host_removed.fastq.gz"       # 输入 R2 后缀
FORCE=0                                   # 1 = 强制重跑；0 = 跳过已完成样本（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Metawrap_binning.sh -a <组装目录> -r <reads目录> [选项]

必需参数:
  -a, --assembly  <dir>   组装 contigs 目录（含 {sample}_final.contigs.fa）
  -r, --reads     <dir>   去宿主双端 reads 目录

可选参数:
  -o, --output    <dir>   输出根目录（默认: ./07_binning）
  -t, --threads   <int>   单样本分箱线程数（默认: 24）
  -m, --memory    <int>   单样本内存上限 GB（默认: 100）
  -j, --jobs      <int>   并行样本数（默认: 2；-j×-t 与 -j×-m 勿超服务器上限）
      --binners   <str>   分箱器列表，空格分隔（默认: "metabat2 maxbin2"，可加 concoct）
      --contig_suffix <str>  组装 contigs 文件后缀（默认: _final.contigs.fa）
  -1, --suffix1   <str>   reads R1 后缀（默认: _R1.host_removed.fastq.gz）
  -2, --suffix2   <str>   reads R2 后缀（默认: _R2.host_removed.fastq.gz）
  -f, --force             强制重跑（默认跳过已完成样本）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -a|--assembly)      ASM_DIR="$2";       shift 2 ;;
        -r|--reads)         READS_DIR="$2";     shift 2 ;;
        -o|--output)        OUTPUT_DIR="$2";    shift 2 ;;
        -t|--threads)       THREADS="$2";       shift 2 ;;
        -m|--memory)        MEM="$2";           shift 2 ;;
        -j|--jobs)          JOBS="$2";          shift 2 ;;
        --binners)          BINNERS="$2";       shift 2 ;;
        --contig_suffix)    CONTIG_SUFFIX="$2"; shift 2 ;;
        -1|--suffix1)       SUFFIX1="$2";       shift 2 ;;
        -2|--suffix2)       SUFFIX2="$2";       shift 2 ;;
        -f|--force)         FORCE=1;            shift 1 ;;
        -h|--help)          usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${ASM_DIR}" ]] || { echo "错误: 必须指定组装目录 -a"; usage; exit 1; }
[[ -d "${ASM_DIR}" ]] || { echo "错误: 组装目录不存在: ${ASM_DIR}"; exit 1; }
[[ -n "${READS_DIR}" ]] || { echo "错误: 必须指定 reads 目录 -r"; usage; exit 1; }
[[ -d "${READS_DIR}" ]] || { echo "错误: reads 目录不存在: ${READS_DIR}"; exit 1; }
[[ "${SUFFIX1}" != "${SUFFIX2}" ]] || { echo "错误: R1/R2 后缀不能相同"; exit 1; }
command -v metawrap >/dev/null 2>&1 || { echo "错误: 未找到 metawrap（本服务器: conda activate metawrap）"; exit 1; }

# 校验分箱器名称（metaWRAP 命令行开关在子进程函数内重建，数组无法 export）
for b in ${BINNERS}; do
    case "${b}" in
        metabat2|maxbin2|concoct) ;;
        *) echo "错误: 未知分箱器 ${b}（可选: metabat2 maxbin2 concoct）"; exit 1 ;;
    esac
done

# 转为绝对路径
ASM_DIR=$(cd "${ASM_DIR}" && pwd)
READS_DIR=$(cd "${READS_DIR}" && pwd)

mkdir -p "${OUTPUT_DIR}"

# ---------- 收集样本列表（按组装 contigs 推断样本 ID，并核对 reads 是否成对） ----------
shopt -s nullglob
asm_files=("${ASM_DIR}"/*"${CONTIG_SUFFIX}")
[[ ${#asm_files[@]} -gt 0 ]] || { echo "错误: ${ASM_DIR} 中未找到匹配 *${CONTIG_SUFFIX} 的文件"; exit 1; }

samples=()
for f in "${asm_files[@]}"; do
    base=$(basename "${f}")
    sid="${base%${CONTIG_SUFFIX}}"
    if [[ ! -f "${READS_DIR}/${sid}${SUFFIX1}" || ! -f "${READS_DIR}/${sid}${SUFFIX2}" ]]; then
        echo "警告: 样本 ${sid} 缺少 reads（${sid}${SUFFIX1}/${SUFFIX2}），已跳过"
        continue
    fi
    samples+=("${sid}")
done
[[ ${#samples[@]} -gt 0 ]] || { echo "错误: 没有组装与 reads 齐全的样本"; exit 1; }

echo "共发现 ${#samples[@]} 个可分箱样本。分箱器: ${BINNERS}"
echo "资源: ${JOBS} 样本并行 × ${THREADS} 线程 × ${MEM} GB 内存"

# ---------- 单样本分箱函数（供 GNU parallel 调用） ----------
run_binning() {
    set -euo pipefail   # parallel 子 shell 不继承脚本选项，须在函数内重设
    local sid="$1"
    local odir="${OUTPUT_DIR}/binning_${sid}"
    local done_flag=1

    # 断点续跑: 所有分箱器的输出目录均非空则跳过
    if [[ ${FORCE} -eq 0 ]]; then
        for b in ${BINNERS}; do
            [[ -d "${odir}/${b}_bins" ]] && [[ -n "$(ls -A "${odir}/${b}_bins" 2>/dev/null)" ]] || { done_flag=0; break; }
        done
        [[ ${done_flag} -eq 1 ]] && { echo "[跳过] ${sid} 分箱结果已存在"; return 0; }
    fi

    # metaWRAP 要求输出目录不存在，重跑前清理（分箱中间文件可再生）
    rm -rf "${odir}"

    echo "[分箱开始] ${sid}"
    # 从 BINNERS 字符串重建分箱器开关（metaWRAP 命令行参数）
    local bargs=()
    for b in ${BINNERS}; do
        case "${b}" in
            metabat2) bargs+=(--metabat2) ;;
            maxbin2)  bargs+=(--maxbin2) ;;
            concoct)  bargs+=(--concoct) ;;
        esac
    done
    metawrap binning \
        -o "${odir}" \
        -a "${ASM_DIR}/${sid}${CONTIG_SUFFIX}" \
        -t "${THREADS}" -m "${MEM}" \
        "${bargs[@]}" \
        "${READS_DIR}/${sid}${SUFFIX1}" "${READS_DIR}/${sid}${SUFFIX2}" \
        > "${OUTPUT_DIR}/binning_${sid}.log" 2>&1

    # 统计各分箱器 bin 数
    for b in ${BINNERS}; do
        local n
        n=$(ls "${odir}/${b}_bins"/*.fa 2>/dev/null | wc -l || true)
        echo "[${b}] ${sid}: ${n} 个 bins"
    done
    echo "[分箱完成] ${sid}"
}
export -f run_binning
# 导出子进程所需变量（GNU parallel 子进程只能看到已 export 的变量）
export OUTPUT_DIR ASM_DIR READS_DIR THREADS MEM CONTIG_SUFFIX SUFFIX1 SUFFIX2 FORCE BINNERS

# ---------- 批量执行（优先 GNU parallel，缺失时串行） ----------
if command -v parallel >/dev/null 2>&1; then
    # --halt soon,fail=1: 任一任务失败即停止调度并返回非零退出码
    printf '%s\n' "${samples[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 run_binning
else
    echo "提示: 未检测到 GNU parallel，按串行方式处理"
    for sid in "${samples[@]}"; do run_binning "${sid}"; done
fi

echo ""
echo "分箱完成。输出目录: ${OUTPUT_DIR}"
echo "  binning_{样本}/{分箱器}_bins/*.fa   各分箱器的 bins（供 bin_refinement 使用）"
echo "提示: 下一步运行 Metawrap_bin_refinement.sh 对 bins 提纯"
