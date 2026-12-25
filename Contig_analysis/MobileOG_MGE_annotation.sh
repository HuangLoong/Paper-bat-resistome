#!/bin/bash
# ============================================================
# MobileOG_MGE_annotation.sh — ARG/VFG-carrying contigs MGE 注释通用脚本
# （mobileOG-db：prodigal 基因预测 + diamond 比对 + MGE 分类合并）
#
# 目的    : 对携带 ARG（ACC）/ VFG（VCC）的 contigs 进行可移动遗传元件（MGE）
#           注释，判断其与噬菌体/插入序列/整合元件/质粒等的关联
# 流程    :
#   1. 分块: 按记录边界轮询拆分 fasta（prodigal 单线程较慢，分块并行加速；
#           逐条序列独立预测，分块不改变结果）
#   2. prodigal -p meta 并行基因预测 -> 合并 ORF 蛋白序列（*.faa）
#   3. diamond blastp 比对 mobileOG 库（-k 15 -e 1e-20 --id 90 --query-cover 90）
#   4. mobileOGs-pl-kyanite.py 合并 MGE 分类信息（Alignment.Out.csv + summary.csv）
#
# 输入    : 输入目录中的 ACC.fasta / VCC.fasta（Plasflow 脚本提取的
#           ARG/VFG-carrying contigs），或用 --acc_fasta/--vcc_fasta 显式指定
# 输出    : {输出目录}/{标签}/ 下 {标签}.fasta.faa / .tsv /
#           .mobileOG.Alignment.Out.csv / .summary.csv / run_info.txt
# 依赖    : prodigal 2.6.3 + diamond 2.1.9 + python3(pandas)
#           （conda 环境: mobileOG）；GNU parallel（可选，缺失时串行）
#
# 数据库（默认值来自本服务器 /mnt/LONG/Database/mobileOG）:
#   diamond 库:  mobileOG-db_beatrix-1.6.All.faa.dmnd
#   元数据:      mobileOG-db-beatrix-1.6-All.csv
#   解析脚本:    mobileOGs-pl-kyanite.py（须在其所在目录运行，内部用相对路径）
#
# 用法示例:
#   # 对 PlasFlow 提取的 ACC/VCC contigs 注释 MGE
#   bash MobileOG_MGE_annotation.sh -i /path/to/plasflow_prediction \
#       -o /path/to/mobileOG_annotation -j 20
#
#   # 只注释 ARG-carrying contigs
#   bash MobileOG_MGE_annotation.sh --acc_fasta /path/to/ACC.fasta -o /path/to/out
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                  # 输入目录（自动查找 ACC.fasta / VCC.fasta）
ACC_FASTA=""                  # ARG-carrying contigs fasta（显式指定）
VCC_FASTA=""                  # VFG-carrying contigs fasta（显式指定）
OUTPUT_DIR="./mobileOG_annotation"
JOBS=20                       # prodigal 并行分块数
DIAMOND_THREADS=32            # diamond blastp 线程数
DB="/mnt/LONG/Database/mobileOG/mobileOG-db_beatrix-1.6.All.faa.dmnd"
META="/mnt/LONG/Database/mobileOG/mobileOG-db-beatrix-1.6-All.csv"
PARSER_DIR="/mnt/LONG/Database/mobileOG"   # mobileOGs-pl-kyanite.py 所在目录
FORCE=0                       # 1 = 强制重跑；0 = 跳过已完成任务（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash MobileOG_MGE_annotation.sh (-i <输入目录> | --acc_fasta/--vcc_fasta <file>) [选项]

输入（至少提供其一）:
  -i, --input     <dir>   输入目录（自动查找 ACC.fasta / VCC.fasta）
      --acc_fasta <file>  ARG-carrying contigs fasta（显式指定）
      --vcc_fasta <file>  VFG-carrying contigs fasta（显式指定）

可选参数:
  -o, --output    <dir>   输出根目录（默认: ./mobileOG_annotation，每标签一个子目录）
  -j, --jobs      <int>   prodigal 并行分块数（默认: 20）
      --diamond_threads <int>  diamond 线程数（默认: 32）
      --db         <path>  mobileOG diamond 数据库（默认: /mnt/LONG/Database/mobileOG）
      --meta       <file>  mobileOG 元数据 CSV（默认: /mnt/LONG/Database/mobileOG）
      --parser_dir <dir>   mobileOGs-pl-kyanite.py 所在目录（默认: /mnt/LONG/Database/mobileOG）
  -f, --force              强制重跑（默认跳过已完成任务）
  -h, --help               显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)          INPUT_DIR="$2";       shift 2 ;;
        --acc_fasta)         ACC_FASTA="$2";       shift 2 ;;
        --vcc_fasta)         VCC_FASTA="$2";       shift 2 ;;
        -o|--output)         OUTPUT_DIR="$2";      shift 2 ;;
        -j|--jobs)           JOBS="$2";            shift 2 ;;
        --diamond_threads)   DIAMOND_THREADS="$2"; shift 2 ;;
        --db)                DB="$2";              shift 2 ;;
        --meta)              META="$2";            shift 2 ;;
        --parser_dir)        PARSER_DIR="$2";      shift 2 ;;
        -f|--force)          FORCE=1;              shift 1 ;;
        -h|--help)           usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
command -v prodigal >/dev/null 2>&1 || { echo "错误: 未找到 prodigal（本服务器: conda activate mobileOG）"; exit 1; }
command -v diamond >/dev/null 2>&1 || { echo "错误: 未找到 diamond（本服务器: conda activate mobileOG）"; exit 1; }
# 解析脚本需要 pandas: 优先使用与 diamond 同环境的 python3
PYTHON="$(dirname "$(command -v diamond)")/python3"
[[ -f "${PYTHON}" ]] || PYTHON=$(command -v python3 2>/dev/null || true)
[[ -n "${PYTHON}" ]] || { echo "错误: 未找到 python3（解析脚本需要 pandas，请 conda activate mobileOG）"; exit 1; }
[[ -f "${DB}" ]] || { echo "错误: mobileOG 数据库不存在: ${DB}"; exit 1; }
[[ -f "${META}" ]] || { echo "错误: mobileOG 元数据不存在: ${META}"; exit 1; }
[[ -f "${PARSER_DIR}/mobileOGs-pl-kyanite.py" ]] || { echo "错误: 未找到解析脚本: ${PARSER_DIR}/mobileOGs-pl-kyanite.py"; exit 1; }

# ---------- 收集任务（ACC / VCC） ----------
declare -A TAG_FASTA
if [[ -n "${ACC_FASTA}" ]]; then
    [[ -f "${ACC_FASTA}" ]] || { echo "错误: --acc_fasta 文件不存在: ${ACC_FASTA}"; exit 1; }
    TAG_FASTA["ACC"]="${ACC_FASTA}"
elif [[ -n "${INPUT_DIR}" && -f "${INPUT_DIR}/ACC.fasta" ]]; then
    TAG_FASTA["ACC"]="${INPUT_DIR}/ACC.fasta"
fi
if [[ -n "${VCC_FASTA}" ]]; then
    [[ -f "${VCC_FASTA}" ]] || { echo "错误: --vcc_fasta 文件不存在: ${VCC_FASTA}"; exit 1; }
    TAG_FASTA["VCC"]="${VCC_FASTA}"
elif [[ -n "${INPUT_DIR}" && -f "${INPUT_DIR}/VCC.fasta" ]]; then
    TAG_FASTA["VCC"]="${INPUT_DIR}/VCC.fasta"
fi
[[ ${#TAG_FASTA[@]} -gt 0 ]] || {
    echo "错误: 未找到输入（-i 目录中需有 ACC.fasta/VCC.fasta，或显式指定 --acc_fasta/--vcc_fasta）"; exit 1; }

mkdir -p "${OUTPUT_DIR}"
# 转为绝对路径（解析步骤需 cd 到 PARSER_DIR 运行，相对路径会失效）
OUTPUT_DIR=$(cd "${OUTPUT_DIR}" && pwd)

# 0 命中时的空注释文件表头（与 mobileOG 解析脚本输出格式一致）
ALIGN_HEADER=",Sequence Title,Query Title,Pident,Bitscore,Subject Sequence Length,e-value,Query Sequence Length,Start of Alignment in Subject,End of Alignment in Query,Start of Alignment in Query,End of Alignment in Query,mobileOG ID,Gene Name,Best Hit Accession ID,Major mobileOG Category,Minor mobileOG Category,Source Database,Evidence Type,Contig/ORF Name,ORF_Start_Stop_Strands,ORF_Start,ORF_End,Sense or Antisense Strand,Prodigal ID,Prodigal Designated Contigs,Unique_ORF,Partial Tag,Start Codon,RBS Motif,RBS Spacer,GC Content,Specific Contig,Final Sample Name"
SUM_HEADER=",Specific Contig,Bacteriophages,Insertion sequences,Integrative elements,Multiple,Plasmids,Total Number of Hits,Percent Bacteriophages,Percent Insertion sequences,Percent Integrative elements,Percent Plasmids,Percent Multiple,Amount of Unique ORFs"

# ---------- 单任务 MGE 注释函数 ----------
run_mobileog() {
    local tag="$1"
    local src_fa="${TAG_FASTA[$tag]}"
    local work="${OUTPUT_DIR}/${tag}"
    local base_fa="${work}/${tag}.fasta"
    local done_flag="${work}/${tag}.fasta.summary.csv"

    if [[ ${FORCE} -eq 0 && -s ${done_flag} ]]; then
        echo "[跳过] ${tag} MGE 注释结果已存在"
        return 0
    fi

    echo "[MGE 注释开始] ${tag}（输入: ${src_fa}）"
    mkdir -p "${work}"
    local chunkdir="${work}/tmp_chunks"
    rm -rf "${chunkdir}"; mkdir -p "${chunkdir}"

    # ---- 1. 按记录边界轮询分块（prodigal 逐条序列独立预测，分块不改变结果） ----
    "${PYTHON}" - "${src_fa}" "${chunkdir}" "${JOBS}" <<'PYEOF'
import sys
inpath, outdir, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
handles = [open(f"{outdir}/chunk_{i:02d}.fa", "w") for i in range(n)]
rec = 0
with open(inpath) as f:
    for line in f:
        if line.startswith(">"):
            rec += 1
            cur = handles[(rec - 1) % n]
        cur.write(line)
for h in handles:
    h.close()
print(f"分块完成: 共 {rec} 条序列, 每块约 {rec // n} 条", file=sys.stderr)
PYEOF

    # 删除空分块（序列数少于分块数时产生）
    find "${chunkdir}" -name "chunk_*.fa" -size 0 -delete

    # ---- 2. 并行 prodigal 基因预测 ----
    mapfile -t chunk_list < <(find "${chunkdir}" -name "chunk_*.fa" | sort)
    if [[ ${#chunk_list[@]} -eq 0 ]]; then
        # 输入无有效序列: 生成空蛋白/比对文件，走 0 命中分支
        echo "警告: 输入无有效序列，生成空结果文件"
        : > "${base_fa}.faa"
        : > "${base_fa}.tsv"
    else
        if command -v parallel >/dev/null 2>&1; then
            # 内联命令的退出码直接传导给 parallel; --halt 使任一失败即停止调度
            printf '%s\n' "${chunk_list[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 \
                "prodigal -i {} -p meta -a {}.faa -o /dev/null 2>/dev/null"
        else
            echo "提示: 未检测到 GNU parallel，按串行方式处理"
            for cf in "${chunk_list[@]}"; do
                prodigal -i "${cf}" -p meta -a "${cf}.faa" -o /dev/null 2>/dev/null
            done
        fi

        # ---- 3. 合并 ORF 蛋白序列 ----
        cat "${chunkdir}"/chunk_*.fa.faa > "${base_fa}.faa"
        echo "蛋白合并完成: $(grep -c '^>' "${base_fa}.faa") 条 ORF"

        # ---- 4. diamond blastp 比对 mobileOG 库 ----
        diamond blastp \
            -q "${base_fa}.faa" \
            --db "${DB}" \
            --outfmt 6 stitle qtitle pident bitscore slen evalue qlen sstart send qstart qend \
            -k 15 \
            -o "${base_fa}.tsv" \
            -e 1e-20 \
            --query-cover 90 \
            --id 90 \
            --threads "${DIAMOND_THREADS}"
        echo "diamond 比对完成: 命中 $(wc -l < "${base_fa}.tsv") 行"
    fi

    # ---- 5. mobileOG 解析脚本合并 MGE 分类（须在脚本所在目录运行） ----
    if [[ -s "${base_fa}.tsv" ]]; then
        (
            cd "${PARSER_DIR}"
            "${PYTHON}" mobileOGs-pl-kyanite.py --o "${base_fa}" --i "${base_fa}.tsv" -m "${META}"
        )
    else
        echo "diamond 0 命中，生成空注释文件（仅表头）"
        printf '%s\n' "${ALIGN_HEADER}" > "${base_fa}.mobileOG.Alignment.Out.csv"
        printf '%s\n' "${SUM_HEADER}" > "${base_fa}.summary.csv"
    fi

    # ---- 6. 运行记录 ----
    {
        echo "run_date: $(date '+%Y-%m-%d %H:%M:%S')"
        echo "input: ${src_fa}"
        echo "database: ${DB}"
        echo "metadata: ${META}"
        echo "parameters: prodigal -p meta; diamond -k 15 -e 1e-20 --id 90 --query-cover 90"
        echo "tools: $(prodigal -v 2>&1 | head -1); $(diamond --version 2>&1 | head -1)"
    } > "${work}/run_info.txt"

    rm -rf "${chunkdir}"
    echo "[MGE 注释完成] ${tag} -> ${work}"
}

# ---------- 批量执行（ACC/VCC 任务数少，直接按序执行） ----------
for tag in ACC VCC; do
    [[ -n "${TAG_FASTA[$tag]:-}" ]] && run_mobileog "${tag}"
done

echo ""
echo "mobileOG MGE 注释完成。输出目录: ${OUTPUT_DIR}"
for tag in ACC VCC; do
    [[ -n "${TAG_FASTA[$tag]:-}" ]] || continue
    echo "  ${tag}/${tag}.fasta.mobileOG.Alignment.Out.csv   MGE 注释明细"
    echo "  ${tag}/${tag}.fasta.summary.csv                  MGE 分类汇总"
done
