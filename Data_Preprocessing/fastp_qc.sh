#!/bin/bash
# ============================================================
# fastp_qc.sh — 双端测序数据通用质控脚本（批量并行）
#
# 目的    : 对输入目录内所有双端测序数据执行 fastp 质控
# 输入    : 含 *_1.fastq.gz / *_2.fastq.gz（后缀可自定义）的目录
# 输出    : 质控后 clean reads（{sample}_R1.clean.fastq.gz / _R2）、
#           fastp JSON/HTML 报告、per-sample 日志、fastp_qc_summary.tsv 汇总表
# 依赖    : fastp；GNU parallel（可选，未安装时自动退化为串行执行）
#           解析汇总表需 python3（可选，缺失时跳过汇总步骤）
# 用法示例:
#   bash fastp_qc.sh -i /path/to/rawdata -o ./01_fastp_qc -t 16 -j 10
#   # 兼容 .fq.gz 命名（如 AirX1_1.fq.gz）:
#   bash fastp_qc.sh -i /path/to/dir -1 "_1.fq.gz" -2 "_2.fq.gz"
# ============================================================
set -euo pipefail

# ---------- 可调质控阈值（按需修改） ----------
QUAL=20             # -q: 碱基质量合格阈值（Phred）
UNQUAL_PERCENT=40   # -u: 允许的未达标碱基最大百分比
MIN_LENGTH=50       # --length_required: 保留 reads 的最短长度
# ------------------------------------------------

# ---------- 默认运行参数 ----------
INPUT_DIR=""            # 输入目录（必需）
OUTPUT_DIR="./01_fastp_qc"
THREADS=16              # fastp 单样本线程数（-w）
JOBS=10                 # 同时处理的样本数（GNU parallel -j，内存/IO 平衡）
SUFFIX1="_1.fastq.gz"   # R1 文件后缀
SUFFIX2="_2.fastq.gz"   # R2 文件后缀
FORCE=0                 # 1 = 强制覆盖已有输出；0 = 跳过已完成样本（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash fastp_qc.sh -i <输入目录> [选项]

必需参数:
  -i, --input    <dir>   存放双端原始测序数据的目录

可选参数:
  -o, --output   <dir>   输出目录（默认: ./01_fastp_qc）
  -t, --threads  <int>   fastp 单样本线程数（默认: 16）
  -j, --jobs     <int>   并行处理的样本数（默认: 10）
  -1, --suffix1  <str>   R1 文件后缀（默认: _1.fastq.gz）
  -2, --suffix2  <str>   R2 文件后缀（默认: _2.fastq.gz）
  -f, --force            强制覆盖已有输出（默认跳过已完成样本）
  -h, --help             显示本帮助信息

质控阈值（可在脚本顶部变量区修改）:
  质量合格阈值 -q ${QUAL}；未达标碱基上限 -u ${UNQUAL_PERCENT}%；
  最短长度 --length_required ${MIN_LENGTH} bp
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)   INPUT_DIR="$2";  shift 2 ;;
        -o|--output)  OUTPUT_DIR="$2"; shift 2 ;;
        -t|--threads) THREADS="$2";    shift 2 ;;
        -j|--jobs)    JOBS="$2";       shift 2 ;;
        -1|--suffix1) SUFFIX1="$2";    shift 2 ;;
        -2|--suffix2) SUFFIX2="$2";    shift 2 ;;
        -f|--force)   FORCE=1;         shift 1 ;;
        -h|--help)    usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
[[ "${SUFFIX1}" != "${SUFFIX2}" ]] || { echo "错误: R1/R2 后缀不能相同"; exit 1; }
command -v fastp >/dev/null 2>&1 || { echo "错误: 未找到 fastp，请先安装（本服务器: conda activate fastp）"; exit 1; }

mkdir -p "${OUTPUT_DIR}/logs"

# ---------- 收集样本列表（按 R1 文件推断样本 ID，并核对 R2 是否成对） ----------
shopt -s nullglob
r1_files=("${INPUT_DIR}"/*"${SUFFIX1}")
[[ ${#r1_files[@]} -gt 0 ]] || { echo "错误: ${INPUT_DIR} 中未找到匹配 *${SUFFIX1} 的文件"; exit 1; }

samples=()
for f in "${r1_files[@]}"; do
    base=$(basename "${f}")
    sid="${base%${SUFFIX1}}"                     # 去掉 R1 后缀得到样本 ID
    if [[ ! -f "${INPUT_DIR}/${sid}${SUFFIX2}" ]]; then
        echo "警告: 样本 ${sid} 缺少 R2 文件 (${sid}${SUFFIX2})，已跳过"
        continue
    fi
    samples+=("${sid}")
done
[[ ${#samples[@]} -gt 0 ]] || { echo "错误: 没有找到完整的双端样本"; exit 1; }

echo "共发现 ${#samples[@]} 个双端样本，开始质控..."

# ---------- 单样本 fastp 质控函数（供 GNU parallel 调用） ----------
run_fastp() {
    set -euo pipefail   # parallel 子 shell 不继承脚本选项，须在函数内重设
    local sid="$1"
    local r1="${INPUT_DIR}/${sid}${SUFFIX1}"
    local r2="${INPUT_DIR}/${sid}${SUFFIX2}"
    local o1="${OUTPUT_DIR}/${sid}_R1.clean.fastq.gz"
    local o2="${OUTPUT_DIR}/${sid}_R2.clean.fastq.gz"
    local jf="${OUTPUT_DIR}/${sid}.json"
    local hf="${OUTPUT_DIR}/${sid}.html"
    local log="${OUTPUT_DIR}/logs/${sid}.fastp.log"

    # 断点续跑：输出齐全且未要求强制覆盖时跳过
    if [[ ${FORCE} -eq 0 && -f ${o1} && -f ${o2} && -f ${jf} && -f ${hf} ]]; then
        echo "[跳过] ${sid} 输出已存在"
        return 0
    fi

    echo "[开始] ${sid}"
    # fastp 质控：去接头 + 质量过滤 + 长度过滤
    fastp \
        -i "${r1}" -I "${r2}" \
        -o "${o1}" -O "${o2}" \
        -w "${THREADS}" \
        -q "${QUAL}" -u "${UNQUAL_PERCENT}" --length_required "${MIN_LENGTH}" \
        -j "${jf}" -h "${hf}" \
        > "${log}" 2>&1

    # 从日志提取过滤结果，输出一行摘要
    local passed
    passed=$(grep -oE '[0-9.]+ [KMG]? reads passed filter' "${log}" | head -1 || true)
    echo "[完成] ${sid} (${passed:-见日志 ${log}})"
}
export -f run_fastp
# 导出子进程所需变量（GNU parallel 子进程只能看到已 export 的变量）
export INPUT_DIR OUTPUT_DIR THREADS QUAL UNQUAL_PERCENT MIN_LENGTH SUFFIX1 SUFFIX2 FORCE

# ---------- 批量执行（优先 GNU parallel，缺失时串行） ----------
if command -v parallel >/dev/null 2>&1; then
    # --halt soon,fail=1: 任一任务失败即停止调度并返回非零退出码
    printf '%s\n' "${samples[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 run_fastp
else
    echo "提示: 未检测到 GNU parallel，按串行方式处理"
    for sid in "${samples[@]}"; do run_fastp "${sid}"; done
fi

# ---------- 汇总所有 JSON 为一张 QC 统计表（需 python3） ----------
if command -v python3 >/dev/null 2>&1; then
    python3 - "${OUTPUT_DIR}" <<'PYEOF'
import glob, json, os, sys

out = sys.argv[1]
header = ["Sample", "Total_reads", "Total_bases", "Q20_rate(%)", "Q30_rate(%)",
          "GC_content(%)", "Read1_mean_length", "Read2_mean_length", "Duplication_rate(%)"]
rows = []

for jf in sorted(glob.glob(os.path.join(out, "*.json"))):
    sample = os.path.basename(jf)[:-5]
    try:
        with open(jf) as fh:
            d = json.load(fh)
        fr = d.get("summary", {}).get("filtering_result", {})
        dup = d.get("duplication", {}).get("rate", "NA")
        rows.append([
            sample,
            fr.get("total_reads", "NA"),
            fr.get("total_bases", "NA"),
            round(fr["q20_rate"] * 100, 2) if "q20_rate" in fr else "NA",
            round(fr["q30_rate"] * 100, 2) if "q30_rate" in fr else "NA",
            round(fr["gc_content"] * 100, 2) if "gc_content" in fr else "NA",
            fr.get("read1_mean_length", "NA"),
            fr.get("read2_mean_length", "NA"),
            round(dup * 100, 2) if isinstance(dup, (int, float)) else "NA",
        ])
    except Exception as e:  # 单个 JSON 损坏不影响整体汇总
        print(f"警告: 解析 {jf} 失败: {e}", file=sys.stderr)

with open(os.path.join(out, "fastp_qc_summary.tsv"), "w") as fh:
    fh.write("\t".join(header) + "\n")
    for r in rows:
        fh.write("\t".join(str(x) for x in r) + "\n")

print(f"已生成汇总表: {os.path.join(out, 'fastp_qc_summary.tsv')} (共 {len(rows)} 个样本)")
PYEOF
else
    echo "提示: 未找到 python3，跳过汇总表生成（可稍后手动合并 JSON 或使用 MultiQC）"
fi

echo "fastp 质控完成。输出目录: ${OUTPUT_DIR}"
echo "提示: 如需整体 QC 报告，可安装 MultiQC 后运行: multiqc -o ${OUTPUT_DIR}/multiqc ${OUTPUT_DIR}"
