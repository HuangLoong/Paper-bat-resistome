#!/bin/bash
# ============================================================
# ARG_VFG_annotation.sh — clean reads ARG/VFG 注释通用脚本
# （基于 ARGs-OAP v3.2.4: stage_one 序列提取 + stage_two BLAST 验证与丰度计算）
#
# 目的    : 对去宿主后的双端 clean reads 进行 ARG（抗性基因）或 VFG（毒力因子）注释
# 输入    : 去宿主后双端 reads（默认 *_R1.host_removed.fastq.gz / _R2，后缀可自定义）
# 输出    : metadata.txt（样本 reads/16S/细胞数）、extracted.fa（ARG/VFG-like 序列）、
#           blastout.filtered.txt（注释明细）、丰度表（ppm/rpkm/tpm/normalized_16S/normalized_cell）
# 依赖    : args_oap v3.2.4（conda 环境: args_oap，内含 bwa/diamond/blastn）
#
# 数据库说明:
#   ARG 模式（默认）: 使用 ARGs-OAP 自带 SARG 数据库，无需额外参数
#   VFG 模式: 需 --database 指定经 make_db 索引的 VFDB 数据库，
#             并用 --structure1 指定层级结构文件（输出层级名称取自 structure 文件列名）
#
# 用法示例:
#   # ARG 注释（默认模式）
#   bash ARG_VFG_annotation.sh -i /path/to/02_dehost -o /path/to/03_args_oap/ARG -t 40
#
#   # VFG 注释
#   bash ARG_VFG_annotation.sh -i /path/to/02_dehost -o /path/to/03_args_oap/VFG -t 40 \
#       -m vfg \
#       --database /mnt/LONG/Database/VFDB/ForARGs_oap/VFDBsetB.fa \
#       --structure1 /mnt/LONG/Database/VFDB/ForARGs_oap/structure.txt
#
# 自定义数据库构建方法（新数据库需先索引一次）:
#   args_oap make_db -i /path/to/custom_db.fa   # 自动构建 diamond + BLAST 索引
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                              # 输入目录（必需）
OUTPUT_DIR="./03_args_oap"                # 输出根目录
MODE="sarg"                               # 注释模式: sarg=ARG 注释, vfg=VFG 注释
THREADS=40                                # 单文件处理线程数（服务器 80 线程，留一半）
SUFFIX1="_R1.host_removed.fastq.gz"       # 输入 R1 后缀（去宿主输出默认命名）
SUFFIX2="_R2.host_removed.fastq.gz"       # 输入 R2 后缀
DATABASE=""                               # 自定义数据库（VFG 模式必需；ARG 模式留空=自带 SARG）
STRUCTURE1=""                             # 单组分结构文件（VFG 模式必需）
STRUCTURE2=""                             # 二组分结构文件（可选，按需）
STRUCTURE3=""                             # 多组分结构文件（可选，按需）
EVALUE=""                                 # stage_two E-value 阈值（留空=工具默认 1e-7）
IDENTITY=""                               # stage_two 一致性阈值 %（留空=工具默认 80）
QCOV=""                                   # stage_two 覆盖度阈值 %（留空=工具默认 75）
LENGTH=""                                 # stage_two 比对长度阈值 aa（留空=工具默认 25）
FORCE=0                                   # 1 = 强制重跑；0 = 结果齐全则跳过（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash ARG_VFG_annotation.sh -i <输入目录> [选项]

必需参数:
  -i, --input     <dir>   去宿主后双端 clean reads 目录

可选参数:
  -o, --output    <dir>   输出根目录（默认: ./03_args_oap）
  -m, --mode      <str>   注释模式: sarg（ARG 注释，默认）| vfg（VFG 注释）
  -t, --threads   <int>   处理线程数（默认: 40）
  -1, --suffix1   <str>   输入 R1 后缀（默认: _R1.host_removed.fastq.gz）
  -2, --suffix2   <str>   输入 R2 后缀（默认: _R2.host_removed.fastq.gz）
      --database  <file>  自定义数据库 FASTA（VFG 模式必需，需先 args_oap make_db 索引）
      --structure1/2/3 <file>
                          结构文件: 单/二/多组分（VFG 模式至少需 --structure1）
      --e          <num>  stage_two E-value 阈值（留空=工具默认 1e-7）
      --id         <num>  stage_two 一致性阈值 %（留空=工具默认 80）
      --qcov       <num>  stage_two 覆盖度阈值 %（留空=工具默认 75）
      --length     <num>  stage_two 比对长度阈值 aa（留空=工具默认 25）
  -f, --force             强制重跑（默认结果齐全则跳过）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)      INPUT_DIR="$2";  shift 2 ;;
        -o|--output)     OUTPUT_DIR="$2"; shift 2 ;;
        -m|--mode)       MODE="$2";       shift 2 ;;
        -t|--threads)    THREADS="$2";    shift 2 ;;
        -1|--suffix1)    SUFFIX1="$2";    shift 2 ;;
        -2|--suffix2)    SUFFIX2="$2";    shift 2 ;;
        --database)      DATABASE="$2";   shift 2 ;;
        --structure1)    STRUCTURE1="$2"; shift 2 ;;
        --structure2)    STRUCTURE2="$2"; shift 2 ;;
        --structure3)    STRUCTURE3="$2"; shift 2 ;;
        --e)             EVALUE="$2";     shift 2 ;;
        --id)            IDENTITY="$2";   shift 2 ;;
        --qcov)          QCOV="$2";       shift 2 ;;
        --length)        LENGTH="$2";     shift 2 ;;
        -f|--force)      FORCE=1;         shift 1 ;;
        -h|--help)       usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
# 转为绝对路径，保证后续软链接目标有效
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)
[[ "${MODE}" == "sarg" || "${MODE}" == "vfg" ]] || { echo "错误: -m 仅支持 sarg 或 vfg"; usage; exit 1; }
[[ "${SUFFIX1}" != "${SUFFIX2}" ]] || { echo "错误: R1/R2 后缀不能相同"; exit 1; }
command -v args_oap >/dev/null 2>&1 || { echo "错误: 未找到 args_oap（本服务器: conda activate args_oap）"; exit 1; }

# VFG 模式必需参数检查
if [[ "${MODE}" == "vfg" ]]; then
    [[ -n "${DATABASE}" ]] || { echo "错误: VFG 模式必须指定 --database"; usage; exit 1; }
    [[ -n "${STRUCTURE1}" ]] || { echo "错误: VFG 模式必须指定 --structure1（结构层级文件）"; usage; exit 1; }
    for f in "${DATABASE}" "${STRUCTURE1}"; do
        [[ -f "${f}" ]] || { echo "错误: 文件不存在: ${f}"; exit 1; }
    done
    [[ -z "${STRUCTURE2}" || -f "${STRUCTURE2}" ]] || { echo "错误: 文件不存在: ${STRUCTURE2}"; exit 1; }
    [[ -z "${STRUCTURE3}" || -f "${STRUCTURE3}" ]] || { echo "错误: 文件不存在: ${STRUCTURE3}"; exit 1; }
    # 自定义数据库需已构建 diamond + BLAST 索引（args_oap make_db 一次性生成）
    [[ -f "${DATABASE}.dmnd" ]] || { echo "错误: 数据库缺少 diamond 索引 ${DATABASE}.dmnd"; echo "请先运行: args_oap make_db -i ${DATABASE}"; exit 1; }
    [[ -f "${DATABASE}.pdb" || -f "${DATABASE}.ndb" ]] || { echo "错误: 数据库缺少 BLAST 索引 ${DATABASE}.pdb/.ndb"; echo "请先运行: args_oap make_db -i ${DATABASE}"; exit 1; }
fi

# ---------- 输出目录结构 ----------
LINK_DIR="${OUTPUT_DIR}/input_links"   # 软链接改名后的输入（ARGs-OAP 要求 {sample}_1.fq.gz 命名）
RESULT_DIR="${OUTPUT_DIR}/results"     # stage_one + stage_two 输出（与项目 SARG_result/VFG_result 结构一致）
LOG_DIR="${OUTPUT_DIR}/logs"
mkdir -p "${LINK_DIR}" "${RESULT_DIR}" "${LOG_DIR}"

# ---------- 断点续跑: stage_one + stage_two 结果齐全则跳过 ----------
if [[ ${FORCE} -eq 0 && -f "${RESULT_DIR}/metadata.txt" && -f "${RESULT_DIR}/extracted.fa" ]] \
   && ls "${RESULT_DIR}"/ppm.*.txt >/dev/null 2>&1; then
    echo "检测到 ${RESULT_DIR} 已有完整结果，跳过（-f 可强制重跑）"
    echo "丰度表文件:"
    ls "${RESULT_DIR}"/{ppm,rpkm,tpm,normalized_16S,normalized_cell}.*.txt 2>/dev/null || true
    exit 0
fi

# ---------- 第 0 步: 软链接改名（ARGs-OAP 按 _1/_2/_R1/_R2 后缀自动合并双端） ----------
# 去宿主输出的 {sample}_R1.host_removed.fastq.gz 无法被工具识别为双端对，
# 因此用软链接改名为 {sample}_1.fq.gz / {sample}_2.fq.gz（不复制数据）
shopt -s nullglob
r1_files=("${INPUT_DIR}"/*"${SUFFIX1}")
[[ ${#r1_files[@]} -gt 0 ]] || { echo "错误: ${INPUT_DIR} 中未找到匹配 *${SUFFIX1} 的文件"; exit 1; }

n_linked=0
for f in "${r1_files[@]}"; do
    base=$(basename "${f}")
    sid="${base%${SUFFIX1}}"
    r2="${INPUT_DIR}/${sid}${SUFFIX2}"
    if [[ ! -f "${r2}" ]]; then
        echo "警告: 样本 ${sid} 缺少 R2 文件 (${sid}${SUFFIX2})，已跳过"
        continue
    fi
    ln -sfn "${f}" "${LINK_DIR}/${sid}_1.fq.gz"
    ln -sfn "${r2}" "${LINK_DIR}/${sid}_2.fq.gz"
    n_linked=$((n_linked + 1))
done
[[ ${n_linked} -gt 0 ]] || { echo "错误: 没有找到完整的双端样本"; exit 1; }
echo "共为 ${n_linked} 个样本建立软链接 -> ${LINK_DIR}"

# ---------- 第 1 步: stage_one — 提取 16S/细胞标记/ARG-like（或 VFG-like）序列 ----------
# 逐文件提取候选序列并统计每个样本的 reads 数、16S 拷贝数、细胞数（写入 metadata.txt）
echo "[1/2] 运行 args_oap stage_one ..."
STAGE1_ARGS=(-i "${LINK_DIR}" -o "${RESULT_DIR}" -t "${THREADS}" -f fq)
[[ -n "${DATABASE}" ]] && STAGE1_ARGS+=(--database "${DATABASE}")

args_oap stage_one "${STAGE1_ARGS[@]}" 2>&1 | tee "${LOG_DIR}/stage_one.log"

# ---------- 第 2 步: stage_two — BLAST 验证 + 注释 + 丰度计算 ----------
# 输出: blastout.filtered.txt（注释明细）、ppm/rpkm/tpm/normalized_16S/normalized_cell 丰度表
echo "[2/2] 运行 args_oap stage_two ..."
STAGE2_ARGS=(-i "${RESULT_DIR}" -t "${THREADS}")
[[ -n "${DATABASE}" ]] && STAGE2_ARGS+=(--database "${DATABASE}")
[[ -n "${STRUCTURE1}" ]] && STAGE2_ARGS+=(--structure1 "${STRUCTURE1}")
[[ -n "${STRUCTURE2}" ]] && STAGE2_ARGS+=(--structure2 "${STRUCTURE2}")
[[ -n "${STRUCTURE3}" ]] && STAGE2_ARGS+=(--structure3 "${STRUCTURE3}")
[[ -n "${EVALUE}" ]]   && STAGE2_ARGS+=(--e "${EVALUE}")
[[ -n "${IDENTITY}" ]] && STAGE2_ARGS+=(--id "${IDENTITY}")
[[ -n "${QCOV}" ]]     && STAGE2_ARGS+=(--qcov "${QCOV}")
[[ -n "${LENGTH}" ]]   && STAGE2_ARGS+=(--length "${LENGTH}")

args_oap stage_two "${STAGE2_ARGS[@]}" 2>&1 | tee "${LOG_DIR}/stage_two.log"

# ---------- 结果展示 ----------
echo ""
echo "注释完成（模式: ${MODE}）。结果目录: ${RESULT_DIR}"
echo "  metadata.txt、extracted.fa、blastout.filtered.txt"
echo "  ppm/rpkm/tpm/normalized_16S/normalized_cell 丰度表"
echo ""
echo "提示: stage_one 逐文件串行处理，样本多时耗时较长，建议 nohup 后台运行"
