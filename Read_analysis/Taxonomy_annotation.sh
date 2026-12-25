#!/bin/bash
# ============================================================
# Taxonomy_annotation.sh — clean reads 物种注释通用脚本
# （Kraken2 分类 + Bracken 丰度重新估计，批量并行）
#
# 目的    : 对去宿主后的双端 clean reads 进行物种分类注释（Kraken2），
#           并用 Bracken 在指定分类层级重新估计物种丰度
# 输入    : 去宿主后双端 reads（默认 *_R1.host_removed.fastq.gz / _R2，后缀可自定义）
# 输出    : Kraken2 分类报告、Bracken 丰度表（可多层级）、mPA 层级路径表、合并丰度表
# 依赖    : kraken2 v2.1.3 + bracken v2.9（conda 环境: Kraken2）
#           GNU parallel（可选，缺失时自动串行）
#
# 数据库说明:
#   本服务器数据库: /mnt/LONG/Database/Kraken2（标准库，hash.k2d 约 72 GB）
#   注意: Kraken2 将整个数据库加载进内存，单进程内存占用与 hash.k2d 大小相当，
#         并行样本数 -j 请按服务器内存/72GB 估算（503 GB 内存建议 -j 2~4）
#
# 用法示例:
#   bash Taxonomy_annotation.sh -i /path/to/02_dehost \
#       --db /mnt/LONG/Database/Kraken2 -o /path/to/04_kraken2_bracken \
#       -t 40 -j 2 -r 150 -l "S G"
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                              # 输入目录（必需）
DB_DIR=""                                 # Kraken2 数据库目录（必需，含 hash.k2d 等）
OUTPUT_DIR="./04_kraken2_bracken"
THREADS=40                                # kraken2 单样本线程数
JOBS=2                                    # 并行样本数（内存大户，按 72GB/进程估算）
SUFFIX1="_R1.host_removed.fastq.gz"       # 输入 R1 后缀（去宿主输出默认命名）
SUFFIX2="_R2.host_removed.fastq.gz"       # 输入 R2 后缀
READ_LEN=150                              # Bracken 读长（须与数据库 kmer_distrib 匹配）
LEVELS="S"                                # Bracken 分类层级（空格分隔，如 "S G F"）:
                                          # S=种 G=属 F=科 O=目 C=纲 P=门 D=域
CONFIDENCE=0                              # Kraken2 置信度过滤（0=不过滤）
BRACKEN_THRESHOLD=""                      # Bracken 最低 reads 数阈值（留空=工具默认 10）
FORCE=0                                   # 1 = 强制重跑；0 = 跳过已完成样本（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Taxonomy_annotation.sh -i <输入目录> --db <Kraken2数据库> [选项]

必需参数:
  -i, --input     <dir>   去宿主后双端 clean reads 目录
      --db        <dir>   Kraken2 数据库目录（含 hash.k2d / opts.k2d / taxo.k2d）

可选参数:
  -o, --output    <dir>   输出根目录（默认: ./04_kraken2_bracken）
  -t, --threads   <int>   Kraken2 单样本线程数（默认: 40）
  -j, --jobs      <int>   并行样本数（默认: 2；单进程内存约等于数据库大小，勿设过大）
  -1, --suffix1   <str>   输入 R1 后缀（默认: _R1.host_removed.fastq.gz）
  -2, --suffix2   <str>   输入 R2 后缀（默认: _R2.host_removed.fastq.gz）
  -r, --read_len  <int>   Bracken 读长（默认: 150，须与数据库 kmer_distrib 匹配）
  -l, --levels    <str>   Bracken 分类层级，空格分隔（默认: S；可 "S G F"）
  --confidence    <num>   Kraken2 置信度过滤（默认: 0）
  --threshold     <int>   Bracken 最低 reads 数阈值（留空=工具默认 10）
  -f, --force             强制重跑（默认跳过已完成样本）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)      INPUT_DIR="$2";      shift 2 ;;
        --db)            DB_DIR="$2";         shift 2 ;;
        -o|--output)     OUTPUT_DIR="$2";     shift 2 ;;
        -t|--threads)    THREADS="$2";        shift 2 ;;
        -j|--jobs)       JOBS="$2";           shift 2 ;;
        -1|--suffix1)    SUFFIX1="$2";        shift 2 ;;
        -2|--suffix2)    SUFFIX2="$2";        shift 2 ;;
        -r|--read_len)   READ_LEN="$2";       shift 2 ;;
        -l|--levels)     LEVELS="$2";         shift 2 ;;
        --confidence)    CONFIDENCE="$2";     shift 2 ;;
        --threshold)     BRACKEN_THRESHOLD="$2"; shift 2 ;;
        -f|--force)      FORCE=1;             shift 1 ;;
        -h|--help)       usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
[[ -n "${DB_DIR}" ]] || { echo "错误: 必须指定 Kraken2 数据库 --db"; usage; exit 1; }
[[ -d "${DB_DIR}" && -f "${DB_DIR}/hash.k2d" && -f "${DB_DIR}/opts.k2d" && -f "${DB_DIR}/taxo.k2d" ]] || {
    echo "错误: Kraken2 数据库不完整（需含 hash.k2d/opts.k2d/taxo.k2d）: ${DB_DIR}"; exit 1; }
# Bracken 读长须在数据库 kmer_distrib 覆盖范围内
[[ -f "${DB_DIR}/database${READ_LEN}mers.kmer_distrib" ]] || {
    echo "警告: 数据库缺少 database${READ_LEN}mers.kmer_distrib，Bracken -r ${READ_LEN} 可能失败"; }
[[ "${SUFFIX1}" != "${SUFFIX2}" ]] || { echo "错误: R1/R2 后缀不能相同"; exit 1; }
command -v kraken2 >/dev/null 2>&1 || { echo "错误: 未找到 kraken2（本服务器: conda activate Kraken2）"; exit 1; }
command -v bracken >/dev/null 2>&1 || { echo "错误: 未找到 bracken（本服务器: conda activate Kraken2）"; exit 1; }
command -v kreport2mpa.py >/dev/null 2>&1 || { echo "错误: 未找到 kreport2mpa.py（KrakenTools，conda activate Kraken2）"; exit 1; }
command -v combine_bracken_outputs.py >/dev/null 2>&1 || { echo "错误: 未找到 combine_bracken_outputs.py（KrakenTools）"; exit 1; }

# 转为绝对路径
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)
DB_DIR=$(cd "${DB_DIR}" && pwd)

# ---------- 解析分类层级（S -> species 目录名） ----------
read -ra LEVEL_ARR <<< "${LEVELS}"
LEVELS_STR="${LEVELS}"    # 供 GNU parallel 子进程使用（数组无法 export，用字符串传递）

# 层级代码 -> 目录名（函数形式，供主脚本与 parallel 子进程共用）
level_name() {
    case "$1" in
        S) echo species ;; G) echo genus ;; F) echo family ;; O) echo order ;;
        C) echo class ;; P) echo phylum ;; D) echo domain ;;
        *) echo "level_$1" ;;
    esac
}
export -f level_name

# ---------- 输出目录结构 ----------
KRAKEN_DIR="${OUTPUT_DIR}/kraken2"
LOG_DIR="${OUTPUT_DIR}/logs"
mkdir -p "${KRAKEN_DIR}" "${LOG_DIR}"
for L in "${LEVEL_ARR[@]}"; do
    mkdir -p "${OUTPUT_DIR}/bracken_$(level_name "${L}")"
done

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

echo "共发现 ${#samples[@]} 个双端样本，开始物种注释..."
echo "数据库: ${DB_DIR}；读长: ${READ_LEN}；层级: ${LEVELS}"

# ---------- 单样本处理函数（供 GNU parallel 调用） ----------
run_sample() {
    set -euo pipefail   # parallel 子 shell 不继承脚本选项，须在函数内重设
    local sid="$1"
    local r1="${INPUT_DIR}/${sid}${SUFFIX1}"
    local r2="${INPUT_DIR}/${sid}${SUFFIX2}"
    local krep="${KRAKEN_DIR}/${sid}.report"
    local klog="${LOG_DIR}/${sid}.kraken2.log"

    # ---- 步骤 1: Kraken2 分类（断点续跑: report 已存在则跳过） ----
    if [[ ${FORCE} -eq 1 || ! -s ${krep} ]]; then
        echo "[kraken2 开始] ${sid}"
        # --report 输出分类报告；分类明细（stdout）直接丢弃节省磁盘
        kraken2 --db "${DB_DIR}" --threads "${THREADS}" \
            --confidence "${CONFIDENCE}" --paired \
            --report "${krep}" \
            "${r1}" "${r2}" > /dev/null 2> "${klog}"
        echo "[kraken2 完成] ${sid}"
    else
        echo "[kraken2 跳过] ${sid} 报告已存在"
    fi

    # ---- 步骤 2: Bracken 丰度重新估计（每个层级分别计算） ----
    read -ra lvls <<< "${LEVELS_STR}"   # 子进程内重新解析层级字符串
    for L in "${lvls[@]}"; do
        local lname
        lname=$(level_name "${L}")
        local ldir="${OUTPUT_DIR}/bracken_${lname}"
        local wrep="${ldir}/${sid}_bracken_${lname}.report"   # -w: kreport 格式（含新估 reads）
        local otab="${ldir}/${sid}_${lname}"                  # -o: 丰度明细表
        local blog="${LOG_DIR}/${sid}.bracken_${lname}.log"

        if [[ ${FORCE} -eq 1 || ! -s ${wrep} || ! -s ${otab} ]]; then
            echo "[bracken ${L} 开始] ${sid}"
            local t_args=()
            [[ -n "${BRACKEN_THRESHOLD}" ]] && t_args=(-t "${BRACKEN_THRESHOLD}")
            bracken -d "${DB_DIR}" -i "${krep}" \
                -o "${otab}" -w "${wrep}" \
                -r "${READ_LEN}" -l "${L}" \
                "${t_args[@]}" \
                > "${blog}" 2>&1
            echo "[bracken ${L} 完成] ${sid}"
        else
            echo "[bracken ${L} 跳过] ${sid} 输出已存在"
        fi
    done
}

# ---------- 批量执行（优先 GNU parallel，缺失时串行） ----------
# 导出子进程所需变量（GNU parallel 子进程只能看到已 export 的变量/函数）
export INPUT_DIR DB_DIR OUTPUT_DIR KRAKEN_DIR LOG_DIR THREADS CONFIDENCE \
       READ_LEN BRACKEN_THRESHOLD FORCE SUFFIX1 SUFFIX2 LEVELS_STR
export -f run_sample level_name

if command -v parallel >/dev/null 2>&1; then
    # --halt soon,fail=1: 任一任务失败即停止调度并返回非零退出码
    printf '%s\n' "${samples[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 run_sample
else
    echo "提示: 未检测到 GNU parallel，按串行方式处理"
    for sid in "${samples[@]}"; do run_sample "${sid}"; done
fi

# ---------- 后处理: 每样本 mPA 层级路径表 + 合并丰度表 ----------
for L in "${LEVEL_ARR[@]}"; do
    lname=$(level_name "${L}")
    ldir="${OUTPUT_DIR}/bracken_${lname}"

    # kreport 转 mPA 格式（层级路径 + 丰度，便于下游 phyloseq/metaphlan 风格分析）
    for sid in "${samples[@]}"; do
        wrep="${ldir}/${sid}_bracken_${lname}.report"
        mpa="${ldir}/${sid}.mpa"
        [[ -s "${wrep}" ]] || continue
        [[ ${FORCE} -eq 1 || ! -s ${mpa} ]] && kreport2mpa.py -r "${wrep}" -o "${mpa}"
    done

    # 合并所有样本 Bracken 丰度明细表为一张表（行=物种，列=样本）
    otab_list=()
    name_list=()
    for sid in "${samples[@]}"; do
        otab="${ldir}/${sid}_${lname}"
        [[ -s "${otab}" ]] || continue
        otab_list+=("${otab}")
        name_list+=("${sid}")
    done
    if [[ ${#otab_list[@]} -gt 0 ]]; then
        combine_bracken_outputs.py \
            --files "${otab_list[@]}" \
            --names "$(IFS=,; echo "${name_list[*]}")" \
            -o "${ldir}/${lname}_combined.tsv"
        echo "已生成合并丰度表: ${ldir}/${lname}_combined.tsv（${#otab_list[@]} 个样本）"
    else
        echo "警告: 层级 ${L} 无有效 Bracken 输出，跳过合并"
    fi
done

echo ""
echo "物种注释完成。输出目录: ${OUTPUT_DIR}"
echo "  kraken2/{sample}.report                 Kraken2 分类报告"
echo "  bracken_<层级>/                          Bracken 报告/丰度明细/mPA 表"
echo "  bracken_<层级>/<层级>_combined.tsv       全样本合并丰度表"
