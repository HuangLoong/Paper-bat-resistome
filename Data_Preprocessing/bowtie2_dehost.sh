#!/bin/bash
# ============================================================
# bowtie2_dehost.sh — 双端测序数据通用去宿主脚本（批量并行）
#
# 目的    : 将质控后的 reads 比对到宿主参考基因组，去除宿主来源 reads
# 输入    : fastp 质控后的双端 clean reads（默认 *_R1.clean.fastq.gz）
# 输出    : 去宿主 reads（{sample}_R1.host_removed.fastq.gz / _R2）、
#           每样本 flagstat 统计、bowtie2 日志、host_mapping_stats.tsv 汇总表
# 依赖    : bowtie2 + samtools；GNU parallel（可选，缺失时自动串行）
# 用法示例:
#   bash bowtie2_dehost.sh -i ./01_fastp_qc -o ./02_dehost \
#       --host_index /path/to/host_genome_prefix -t 16 -j 10
# 宿主索引构建方法（需自行准备宿主参考基因组 fasta）:
#   bowtie2-build /path/to/host_genome.fna /path/to/host_genome_prefix
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                      # 输入目录（fastp 输出目录，必需）
OUTPUT_DIR="./02_dehost"
HOST_INDEX=""                     # 宿主 bowtie2 索引前缀（必需参数）
THREADS=16                        # bowtie2 单样本线程数（-p）
JOBS=10                           # 同时处理的样本数（GNU parallel -j）
SUFFIX1="_R1.clean.fastq.gz"      # R1 文件后缀（与 fastp_qc.sh 输出一致）
SUFFIX2="_R2.clean.fastq.gz"      # R2 文件后缀
PRESET="--very-sensitive"         # bowtie2 比对预设（灵敏度优先）
FORCE=0                           # 1 = 强制覆盖已有输出；0 = 跳过已完成样本
# --------------------------------

usage() {
    cat <<EOF
用法: bash bowtie2_dehost.sh -i <输入目录> --host_index <索引前缀> [选项]

必需参数:
  -i, --input        <dir>   fastp 质控后的双端 clean reads 目录
      --host_index   <path>  宿主 bowtie2 索引前缀（即 bowtie2-build 的 -x 参数）

可选参数:
  -o, --output       <dir>   输出目录（默认: ./02_dehost）
  -t, --threads      <int>   bowtie2 单样本线程数（默认: 16）
  -j, --jobs         <int>   并行处理的样本数（默认: 10）
  -1, --suffix1      <str>   R1 文件后缀（默认: _R1.clean.fastq.gz）
  -2, --suffix2      <str>   R2 文件后缀（默认: _R2.clean.fastq.gz）
  -f, --force                强制覆盖已有输出（默认跳过已完成样本）
  -h, --help                 显示本帮助信息

比对预设: ${PRESET}（可在脚本顶部 PRESET 变量修改）
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)       INPUT_DIR="$2";  shift 2 ;;
        -o|--output)      OUTPUT_DIR="$2"; shift 2 ;;
        --host_index)     HOST_INDEX="$2"; shift 2 ;;
        -t|--threads)     THREADS="$2";    shift 2 ;;
        -j|--jobs)        JOBS="$2";       shift 2 ;;
        -1|--suffix1)     SUFFIX1="$2";    shift 2 ;;
        -2|--suffix2)     SUFFIX2="$2";    shift 2 ;;
        -f|--force)       FORCE=1;         shift 1 ;;
        -h|--help)        usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
[[ -n "${HOST_INDEX}" ]] || { echo "错误: 必须指定宿主索引 --host_index"; usage; exit 1; }
# bowtie2 索引可能为 .bt2 或 .bt2l 后缀（后者由 bowtie2-build-l 生成）
[[ -f "${HOST_INDEX}.1.bt2" || -f "${HOST_INDEX}.1.bt2l" ]] || {
    echo "错误: 未找到宿主 bowtie2 索引: ${HOST_INDEX}"
    echo "请先构建索引，例如:"
    echo "  bowtie2-build /path/to/host_genome.fna ${HOST_INDEX}"
    exit 1
}
command -v bowtie2 >/dev/null 2>&1 || { echo "错误: 未找到 bowtie2，请先安装（本服务器: conda activate HUMAnN3）"; exit 1; }
command -v samtools >/dev/null 2>&1 || { echo "错误: 未找到 samtools，请先安装（本服务器: conda activate HUMAnN3）"; exit 1; }

mkdir -p "${OUTPUT_DIR}/logs"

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

echo "共发现 ${#samples[@]} 个双端样本，开始去宿主..."
echo "宿主索引: ${HOST_INDEX}"

# ---------- 单样本去宿主函数（供 GNU parallel 调用） ----------
run_dehost() {
    set -euo pipefail   # parallel 子 shell 不继承脚本选项，须在函数内重设
    local sid="$1"
    local r1="${INPUT_DIR}/${sid}${SUFFIX1}"
    local r2="${INPUT_DIR}/${sid}${SUFFIX2}"
    local o1="${OUTPUT_DIR}/${sid}_R1.host_removed.fastq.gz"
    local o2="${OUTPUT_DIR}/${sid}_R2.host_removed.fastq.gz"
    local tmp_pre="${OUTPUT_DIR}/${sid}.unaligned.tmp"   # bowtie2 会自动追加 .1/.2
    local flag="${OUTPUT_DIR}/logs/${sid}.flagstat.txt"
    local log="${OUTPUT_DIR}/logs/${sid}.bowtie2.log"

    # 断点续跑：输出齐全且未要求强制覆盖时跳过
    if [[ ${FORCE} -eq 0 && -f ${o1} && -f ${o2} && -f ${flag} ]]; then
        echo "[跳过] ${sid} 输出已存在"
        return 0
    fi

    echo "[开始] ${sid}"
    # --un-conc-gz: 将未比对到宿主的成对 reads 直接压缩写出（即去宿主后数据）
    # SAM 通过管道交给 samtools flagstat 统计宿主比对率，不落盘节省空间
    bowtie2 -x "${HOST_INDEX}" -1 "${r1}" -2 "${r2}" \
        ${PRESET} -p "${THREADS}" \
        --un-conc-gz "${tmp_pre}" \
        2> "${log}" \
        | samtools view -@ 4 -bS - | samtools flagstat - > "${flag}"

    # 将 bowtie2 输出的 .1/.2 临时文件改名为最终命名
    mv "${tmp_pre}.1" "${o1}"
    mv "${tmp_pre}.2" "${o2}"

    echo "[完成] ${sid} (统计见 ${flag})"
}
export -f run_dehost
# 导出子进程所需变量（GNU parallel 子进程只能看到已 export 的变量）
export INPUT_DIR OUTPUT_DIR HOST_INDEX THREADS PRESET SUFFIX1 SUFFIX2 FORCE

# ---------- 批量执行（优先 GNU parallel，缺失时串行） ----------
if command -v parallel >/dev/null 2>&1; then
    # --halt soon,fail=1: 任一任务失败即停止调度并返回非零退出码
    printf '%s\n' "${samples[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 run_dehost
else
    echo "提示: 未检测到 GNU parallel，按串行方式处理"
    for sid in "${samples[@]}"; do run_dehost "${sid}"; done
fi

# ---------- 汇总每个样本的 flagstat 结果，生成宿主比对率统计表 ----------
summary_file="${OUTPUT_DIR}/host_mapping_stats.tsv"
{
    printf "Sample\tTotal_reads\tHost_mapped_reads\tHost_mapping_rate(%%)\n"
    for sid in "${samples[@]}"; do
        flag="${OUTPUT_DIR}/logs/${sid}.flagstat.txt"
        [[ -f "${flag}" ]] || { printf "%s\tNA\tNA\tNA\n" "${sid}"; continue; }
        total=$(grep -m1 "in total" "${flag}" | awk '{print $1}')
        mapped=$(grep -m1 "mapped (" "${flag}" | awk '{print $1}')
        total=${total:-0}; mapped=${mapped:-0}
        if [[ "${total}" -gt 0 ]]; then
            rate=$(awk -v m="${mapped}" -v t="${total}" 'BEGIN{printf "%.2f", m/t*100}')
        else
            rate="NA"
        fi
        printf "%s\t%s\t%s\t%s\n" "${sid}" "${total}" "${mapped}" "${rate}"
    done
} > "${summary_file}"

echo "去宿主完成。输出目录: ${OUTPUT_DIR}"
echo "宿主比对率汇总表: ${summary_file}"
