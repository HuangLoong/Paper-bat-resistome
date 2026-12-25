#!/bin/bash
# ============================================================
# Contig_ARG_VFG_annotation.sh — contigs ARG/VFG 注释通用脚本
# （blastn 比对 + subject 覆盖度过滤 + structure 结构注释合并，方案 A）
#
# 目的    : 对组装 contigs（每样本 *_final.contigs.fa 或已合并 fasta）进行
#           ARG（SARG 数据库）与 VFG（VFDB setB）注释
# 流程    :
#   1. 合并: 每样本 contig 头加样本后缀 -> merged.fasta
#           （组装时已按 --min-contig-len 1000 过滤，合并后无需再按长度过滤）
#   2. blastn: 比对 SARG/VFDB（evalue 1e-7, pident 80, best-hit 过滤, outfmt 6+ qlen/slen）
#   3. 过滤: subject 覆盖度 = 比对长度(第4列)/基因全长(第14列) >= 0.7
#      （不用 -qcov_hsp_perc，避免长 contig 上的基因被系统性漏掉）
#   4. 合并结构注释（可选）: blast 结果按基因 ID 关联 structure 文件
#
# 输入    : 每样本 {sample}_final.contigs.fa 目录（-i），或已合并 fasta（--merged_fasta）
# 输出    : merged.fasta、SARGblast_raw.txt/SARGblast.txt、
#           VFGblast_raw.txt/VFGblast.txt、SARGblast_merged.txt/VFGblast_merged.txt
# 依赖    : blastn 2.15+（conda 环境: args_oap）；合并结构注释需 python3
#
# 数据库（默认值来自本服务器 /mnt/LONG/Database）:
#   SARG: /mnt/LONG/Database/SARGv3-L/Long_subdatabase/SARGblast
#         结构: /mnt/LONG/Database/SARGv3-L/Long_subdatabase/Nucleotide_SARG_v3.0_Long_structure.txt
#   VFDB: /mnt/LONG/Database/VFDB/Forblast/VFGblast
#         结构: /mnt/LONG/Database/VFDB/Forblast/structure.txt
#
# 用法示例:
#   # 从每样本 contigs 开始，ARG+VFG 都注释（默认模式）
#   bash Contig_ARG_VFG_annotation.sh -i /path/to/06_megahit -o /path/to/contig_annotation -t 32
#
#   # 仅 ARG，且已有合并 fasta
#   bash Contig_ARG_VFG_annotation.sh --merged_fasta /path/to/merged.fasta \
#       -o /path/to/contig_annotation --mode sarg -t 32
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                              # 每样本 contigs 目录（与 --merged_fasta 二选一）
MERGED_FASTA=""                           # 已合并 fasta（提供则跳过合并步骤）
OUTPUT_DIR="./contig_annotation"
THREADS=32                                # blastn 线程数
MODE="both"                               # 注释类型: both|sarg|vfg
SUFFIX="_final.contigs.fa"                # 每样本 contigs 文件后缀
SARG_DB="/mnt/LONG/Database/SARGv3-L/Long_subdatabase/SARGblast"
VFDB_DB="/mnt/LONG/Database/VFDB/Forblast/VFGblast"
SARG_STRUCTURE="/mnt/LONG/Database/SARGv3-L/Long_subdatabase/Nucleotide_SARG_v3.0_Long_structure.txt"
VFDB_STRUCTURE="/mnt/LONG/Database/VFDB/Forblast/structure.txt"
FORCE=0                                   # 1 = 强制重跑；0 = 跳过已完成步骤（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Contig_ARG_VFG_annotation.sh (-i <contigs目录> | --merged_fasta <fasta>) [选项]

输入（二选一）:
  -i, --input         <dir>   每样本 {sample}_final.contigs.fa 所在目录
      --merged_fasta  <file>  已合并的 contigs fasta（跳过合并步骤）

可选参数:
  -o, --output        <dir>   输出目录（默认: ./contig_annotation）
  -m, --mode          <str>   注释类型: both（默认）| sarg | vfg
  -t, --threads       <int>   blastn 线程数（默认: 32）
      --suffix        <str>   每样本 contigs 文件后缀（默认: _final.contigs.fa）
      --sarg_db       <path>  SARG blastn 数据库（默认指向 /mnt/LONG/Database）
      --vfdb_db       <path>  VFDB blastn 数据库（默认指向 /mnt/LONG/Database）
      --sarg_structure <file> SARG structure 文件（提供则生成 SARGblast_merged.txt）
      --vfdb_structure <file> VFDB structure 文件（提供则生成 VFGblast_merged.txt）
  -f, --force                强制重跑（默认跳过已完成步骤）
  -h, --help                 显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)         INPUT_DIR="$2";      shift 2 ;;
        --merged_fasta)     MERGED_FASTA="$2";   shift 2 ;;
        -o|--output)        OUTPUT_DIR="$2";     shift 2 ;;
        -m|--mode)          MODE="$2";           shift 2 ;;
        -t|--threads)       THREADS="$2";        shift 2 ;;
        --suffix)           SUFFIX="$2";         shift 2 ;;
        --sarg_db)          SARG_DB="$2";        shift 2 ;;
        --vfdb_db)          VFDB_DB="$2";        shift 2 ;;
        --sarg_structure)   SARG_STRUCTURE="$2"; shift 2 ;;
        --vfdb_structure)   VFDB_STRUCTURE="$2"; shift 2 ;;
        -f|--force)         FORCE=1;             shift 1 ;;
        -h|--help)          usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ "${MODE}" == "both" || "${MODE}" == "sarg" || "${MODE}" == "vfg" ]] || {
    echo "错误: -m 仅支持 both/sarg/vfg"; usage; exit 1; }
command -v blastn >/dev/null 2>&1 || { echo "错误: 未找到 blastn（本服务器: conda activate args_oap）"; exit 1; }

run_sarg=0; run_vfg=0
[[ "${MODE}" == "both" || "${MODE}" == "sarg" ]] && run_sarg=1
[[ "${MODE}" == "both" || "${MODE}" == "vfg" ]] && run_vfg=1

if [[ ${run_sarg} -eq 1 ]]; then
    [[ -f "${SARG_DB}.nhr" || -f "${SARG_DB}.ndb" ]] || { echo "错误: SARG blastn 数据库不完整: ${SARG_DB}"; exit 1; }
fi
if [[ ${run_vfg} -eq 1 ]]; then
    [[ -f "${VFDB_DB}.nhr" || -f "${VFDB_DB}.ndb" ]] || { echo "错误: VFDB blastn 数据库不完整: ${VFDB_DB}"; exit 1; }
fi

# 输入: -i 与 --merged_fasta 二选一
if [[ -n "${MERGED_FASTA}" ]]; then
    [[ -f "${MERGED_FASTA}" ]] || { echo "错误: 合并 fasta 不存在: ${MERGED_FASTA}"; exit 1; }
    MERGED_FASTA=$(cd "$(dirname "${MERGED_FASTA}")" && pwd)/$(basename "${MERGED_FASTA}")
elif [[ -n "${INPUT_DIR}" ]]; then
    [[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
    INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)
else
    echo "错误: 必须指定 -i 或 --merged_fasta 之一"; usage; exit 1
fi

mkdir -p "${OUTPUT_DIR}"

# ---------- 第 1 步: 合并 contigs（每样本加样本后缀 -> merged.fasta -> 长度过滤） ----------
if [[ -n "${MERGED_FASTA}" ]]; then
    # 直接使用提供的合并 fasta（长度过滤可选，默认原样使用）
    query_fasta="${MERGED_FASTA}"
    echo "使用已有合并 fasta: ${query_fasta}"
else
    query_fasta="${OUTPUT_DIR}/merged.fasta"
    if [[ ${FORCE} -eq 1 || ! -s ${query_fasta} ]]; then
        echo "[合并] 重命名 contig 头（加样本后缀）并合并 ..."
        mkdir -p "${OUTPUT_DIR}/renamed"
        shopt -s nullglob
        fa_files=("${INPUT_DIR}"/*"${SUFFIX}")
        [[ ${#fa_files[@]} -gt 0 ]] || { echo "错误: ${INPUT_DIR} 中未找到匹配 *${SUFFIX} 的文件"; exit 1; }

        for fa in "${fa_files[@]}"; do
            sample=$(basename "${fa}" "${SUFFIX}")
            # 在 contig ID 后追加样本后缀（与项目 rename.sh 一致）
            awk -v suffix="_${sample}" '{
                if ($0 ~ /^>/) {
                    split($0, arr, " ");
                    printf ">%s%s", substr(arr[1], 2), suffix;
                    for (i = 2; i <= NF; i++) printf " %s", $i;
                    printf "\n";
                } else { print $0; }
            }' "${fa}" > "${OUTPUT_DIR}/renamed/${sample}.contigs.fa"
        done

        # 合并所有样本 contigs（组装时已按 --min-contig-len 1000 过滤，无需再按长度过滤）
        cat "${OUTPUT_DIR}"/renamed/*.contigs.fa > "${query_fasta}"
        echo "已生成: ${query_fasta}（$(grep -c '^>' "${query_fasta}") 条 contigs）"
    else
        echo "[合并 跳过] ${query_fasta} 已存在"
    fi
fi

# ---------- blastn 通用函数: 比对 + subject 覆盖度过滤 ----------
# 用法: run_blastn <标签: SARG|VFG> <数据库路径>
run_blastn() {
    local tag="$1"; local db="$2"
    local raw="${OUTPUT_DIR}/${tag}blast_raw.txt"
    local out="${OUTPUT_DIR}/${tag}blast.txt"

    if [[ ${FORCE} -eq 0 && -s ${out} ]]; then
        echo "[${tag} 跳过] ${out} 已存在"
        return 0
    fi

    echo "[${tag} blastn 开始] $(date '+%H:%M:%S')"
    # outfmt 6 + qlen(13)/slen(14)，供 subject 覆盖度过滤使用
    blastn \
        -query "${query_fasta}" \
        -db "${db}" \
        -evalue 1e-7 \
        -out "${raw}" \
        -num_threads "${THREADS}" \
        -perc_identity 80 \
        -best_hit_score_edge 0.05 \
        -best_hit_overhang 0.1 \
        -max_target_seqs 1 \
        -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"

    # subject 覆盖度过滤: 比对长度(4) / 基因全长(14) >= 0.7（方案 A）
    awk -F'\t' 'BEGIN{OFS="\t"} $14 > 0 && ($4 / $14) >= 0.7' "${raw}" > "${out}"

    echo "[${tag} blastn 完成] 原始命中 $(wc -l < "${raw}") 行；过滤后 $(wc -l < "${out}") 行；" \
         "唯一 contig $(cut -f1 "${out}" | sort -u | wc -l) 条"
}
# 注: run_blastn 在主 shell 直接调用（非 GNU parallel），无需 export

# ---------- 第 2 步: ARG / VFG blastn 比对与过滤 ----------
if [[ ${run_sarg} -eq 1 ]]; then run_blastn "SARG" "${SARG_DB}"; fi
if [[ ${run_vfg} -eq 1 ]]; then run_blastn "VFG" "${VFDB_DB}"; fi

# ---------- 第 3 步（可选）: 合并 structure 结构注释 ----------
merge_structure() {
    # $1 = blast 结果文件；$2 = structure 文件；$3 = 输出文件；$4 = 类型: sarg|vfg
    local blast_file="$1"; local structure_file="$2"; local out_file="$3"; local dtype="$4"
    [[ -f "${blast_file}" && -s ${blast_file} ]] || { echo "警告: ${blast_file} 不存在或为空，跳过结构合并"; return 0; }
    [[ -f "${structure_file}" ]] || { echo "警告: 结构文件不存在: ${structure_file}，跳过结构合并"; return 0; }
    echo "[结构合并 ${dtype}] ${blast_file} + ${structure_file} -> ${out_file}"

    python3 - "${blast_file}" "${structure_file}" "${out_file}" "${dtype}" <<'PYEOF'
import re, sys

blast_file, structure_file, out_file, dtype = sys.argv[1:5]

# 读取 structure 文件: 表头 + 以 ID 列为键的字典
structure_header, struct_dict, key_col = [], {}, None
with open(structure_file, encoding="utf-8") as f:
    for i, line in enumerate(f):
        cols = line.rstrip("\n").split("\t")
        if i == 0:
            structure_header = cols
            # SARG: 匹配第二列 NucleotideID; VFG: 匹配第一列 VFGid
            key_col = 1 if dtype == "sarg" else 0
            continue
        if len(cols) > key_col:
            struct_dict[cols[key_col].strip()] = cols

blast_header = ["qseqid","sseqid","pident","length","mismatch","gapopen",
                "qstart","qend","sstart","send","evalue","bitscore","qlen","slen"]

matched = 0
with open(blast_file, encoding="utf-8") as bf, open(out_file, "w", encoding="utf-8") as of:
    of.write("\t".join(blast_header + structure_header) + "\n")
    for line in bf:
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 14:
            continue
        sseqid = cols[1]
        # VFG: 从 "VFG020006(gb|...)" 中提取纯 VFGid
        key = re.search(r"VFG\d+", sseqid).group() if dtype == "vfg" else sseqid.strip()
        if key in struct_dict:
            of.write("\t".join(cols + struct_dict[key]) + "\n")
            matched += 1

print(f"  匹配行数: {matched}")
PYEOF
}

if [[ ${run_sarg} -eq 1 && -n "${SARG_STRUCTURE}" ]]; then
    merge_structure "${OUTPUT_DIR}/SARGblast.txt" "${SARG_STRUCTURE}" \
        "${OUTPUT_DIR}/SARGblast_merged.txt" "sarg"
fi
if [[ ${run_vfg} -eq 1 && -n "${VFDB_STRUCTURE}" ]]; then
    merge_structure "${OUTPUT_DIR}/VFGblast.txt" "${VFDB_STRUCTURE}" \
        "${OUTPUT_DIR}/VFGblast_merged.txt" "vfg"
fi

echo ""
echo "contig ARG/VFG 注释完成。输出目录: ${OUTPUT_DIR}"
echo "  merged.fasta                                 合并 contigs（含样本后缀，均已 ≥1000 bp）"
echo "  SARGblast_raw.txt / SARGblast.txt             ARG 比对原始/过滤结果"
echo "  VFGblast_raw.txt / VFGblast.txt               VFG 比对原始/过滤结果"
echo "  SARGblast_merged.txt / VFGblast_merged.txt    结构注释合并表（需提供 structure 文件）"
