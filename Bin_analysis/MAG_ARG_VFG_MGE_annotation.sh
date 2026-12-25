#!/bin/bash
# ============================================================
# MAG_ARG_VFG_MGE_annotation.sh — MAGs 水平 ARG/VFG/MGE 注释通用脚本
# （与 contig 层同库同参数直接注释 + MGE contig 映射 + 逐 MAG 汇总）
#
# 目的    : 对去冗余后的代表性 MAGs 进行 ARG（SARG-L）/ VFG（VFDB setB）注释，
#           MGE 采用 contig 映射法（MAG 与 contig 层来自同一组装，contig ID 仅差样本后缀），
#           最后汇总为逐 MAG 注释表
# 流程    :
#   1. 合并: 全部 MAG contigs 合并为单一 fasta，contig ID 改写为 "MAG名|原始ID"
#            （保证全局唯一且可追溯），同时生成 MAG_info.tsv
#   2. ARG blastn: 参数与 contig 层完全一致（evalue 1e-7, pident 80, best-hit,
#            subject 覆盖度 = 比对长度/基因全长 ≥ 0.7），合并 SARG structure
#   3. VFG blastn: 同上，VFDB setB + VFGid 正则匹配 structure
#   4. MGE 映射（可选）: contig 层 mobileOG summary.csv 按 contig ID 映射到各 MAG
#   5. 汇总: 逐 MAG 的 ARG/VFG/MGE 携带统计
#
# 输入    : MAG 基因组目录（如 Drep_dereplicate.sh 的 dereplicated_genomes）
# 输出    : MAG_contigs.fasta、MAG_info.tsv、MAG_ARGblast_{raw,merged}.txt、
#           MAG_VFGblast_{raw,merged}.txt、MAG_ARG_annotation.tsv、
#           MAG_VFG_annotation.tsv、MAG_MGE_annotation.tsv、MAG_contig_hits.tsv
# 依赖    : blastn 2.15+（conda 环境: args_oap）+ python3
#
# 数据库（默认值来自本服务器 /mnt/LONG/Database，与 contig 层一致）:
#   SARG: SARGv3-L/Long_subdatabase/SARGblast + Nucleotide_SARG_v3.0_Long_structure.txt
#   VFDB: VFDB/Forblast/VFGblast + VFDB/Forblast/structure.txt
#
# 用法示例:
#   bash MAG_ARG_VFG_MGE_annotation.sh -i /path/to/10_drep/result/dereplicated_genomes \
#       -o /path/to/12_MAG_annotation -t 32
#
#   # 带元数据（栖息地分组 + GTDB 分类）与 MGE 映射
#   bash MAG_ARG_VFG_MGE_annotation.sh -i /path/to/dereplicated_genomes \
#       -o /path/to/12_MAG_annotation \
#       --grouping /path/to/customized_grouping.txt \
#       --taxonomy /path/to/annotation.txt \
#       --mge_summary /path/to/mobileOG_annotation -t 32
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                  # MAG 基因组目录（必需）
OUTPUT_DIR="./12_MAG_annotation"
EXT="fa"                      # MAG 文件扩展名
GROUPING=""                   # 可选: 栖息地分组文件（CSV: 栖息地,MAG名）
TAXONOMY=""                   # 可选: GTDB 分类文件（TSV: MAG⇥分类）
MGE_SUMMARY_DIR=""            # 可选: contig 层 mobileOG 输出目录（含各栖息地子目录的 *.summary.csv）
THREADS=32                    # blastn 线程数
SARG_DB="/mnt/LONG/Database/SARGv3-L/Long_subdatabase/SARGblast"
VFDB_DB="/mnt/LONG/Database/VFDB/Forblast/VFGblast"
SARG_STRUCTURE="/mnt/LONG/Database/SARGv3-L/Long_subdatabase/Nucleotide_SARG_v3.0_Long_structure.txt"
VFDB_STRUCTURE="/mnt/LONG/Database/VFDB/Forblast/structure.txt"
FORCE=0                       # 1 = 强制重跑；0 = 跳过已完成步骤（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash MAG_ARG_VFG_MGE_annotation.sh -i <MAG目录> [选项]

必需参数:
  -i, --input     <dir>   MAG 基因组目录（如 dRep 的 dereplicated_genomes）

可选参数:
  -o, --output    <dir>   输出目录（默认: ./12_MAG_annotation）
      --ext       <str>   MAG 文件扩展名（默认: fa）
      --grouping  <file>  栖息地分组文件（CSV: 栖息地,MAG名）
      --taxonomy  <file>  GTDB 分类文件（TSV: MAG<Tab>分类）
      --mge_summary <dir> contig 层 mobileOG 输出目录（含 */**/*.summary.csv），
                          提供则做 MGE contig 映射
  -t, --threads   <int>   blastn 线程数（默认: 32）
      --sarg_db   <path>  SARG blastn 数据库（默认: /mnt/LONG/Database/SARGv3-L）
      --vfdb_db   <path>  VFDB blastn 数据库（默认: /mnt/LONG/Database/VFDB/Forblast）
      --sarg_structure <file>  SARG structure 文件
      --vfdb_structure <file>  VFDB structure 文件
  -f, --force             强制重跑（默认跳过已完成步骤）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)         INPUT_DIR="$2";      shift 2 ;;
        -o|--output)        OUTPUT_DIR="$2";     shift 2 ;;
        --ext)              EXT="$2";            shift 2 ;;
        --grouping)         GROUPING="$2";       shift 2 ;;
        --taxonomy)         TAXONOMY="$2";       shift 2 ;;
        --mge_summary)      MGE_SUMMARY_DIR="$2"; shift 2 ;;
        -t|--threads)       THREADS="$2";        shift 2 ;;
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
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
command -v blastn >/dev/null 2>&1 || { echo "错误: 未找到 blastn（本服务器: conda activate args_oap）"; exit 1; }
command -v python3 >/dev/null 2>&1 || { echo "错误: 未找到 python3"; exit 1; }
[[ -f "${SARG_DB}.nhr" || -f "${SARG_DB}.ndb" ]] || { echo "错误: SARG blastn 数据库不完整: ${SARG_DB}"; exit 1; }
[[ -f "${VFDB_DB}.nhr" || -f "${VFDB_DB}.ndb" ]] || { echo "错误: VFDB blastn 数据库不完整: ${VFDB_DB}"; exit 1; }

# 转为绝对路径
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)

mkdir -p "${OUTPUT_DIR}"
OUTPUT_DIR=$(cd "${OUTPUT_DIR}" && pwd)

# ---------- 第 1 步: 合并 MAG contigs（ID 改写为 "MAG名|原始ID"）+ MAG_info.tsv ----------
BUILT_FASTA="${OUTPUT_DIR}/MAG_contigs.fasta"
if [[ ${FORCE} -eq 1 || ! -s ${BUILT_FASTA} ]]; then
    echo "[Step1] 合并 MAG contigs（contig ID 加 MAG 前缀）"
    python3 - "${INPUT_DIR}" "${OUTPUT_DIR}" "${EXT}" "${GROUPING:-}" "${TAXONOMY:-}" <<'PYEOF'
import glob, os, sys

gen_dir, out_dir, ext = sys.argv[1], sys.argv[2], sys.argv[3]
grouping_file = sys.argv[4] or None
taxonomy_file = sys.argv[5] or None

# MAG -> 栖息地（CSV: 栖息地,MAG名）
group_of = {}
if grouping_file and os.path.isfile(grouping_file):
    with open(grouping_file) as f:
        for line in f:
            p = line.strip().split(",")
            if len(p) == 2:
                group_of[p[1]] = p[0]

# MAG -> GTDB 分类（TSV: MAG⇥分类）
tax_of = {}
if taxonomy_file and os.path.isfile(taxonomy_file):
    with open(taxonomy_file) as f:
        for line in f:
            p = line.strip().split("\t")
            if len(p) == 2:
                tax_of[p[0]] = p[1]

mags = sorted(glob.glob(os.path.join(gen_dir, f"*.{ext}")))
info_rows, n_total = [], 0
with open(os.path.join(out_dir, "MAG_contigs.fasta"), "w") as out:
    for mag in mags:
        name = os.path.basename(mag)[:-(len(ext) + 1)]     # MAG 名
        hab = group_of.get(name, "?")
        tax = tax_of.get(name, "")
        cnt = 0
        with open(mag) as f:
            for line in f:
                if line.startswith(">"):
                    cid = line[1:].split()[0]
                    out.write(f">{name}|{cid}\n")           # MAG名|原始ID
                    cnt += 1
                else:
                    out.write(line)
        info_rows.append((name, hab, tax, cnt))
        n_total += cnt

with open(os.path.join(out_dir, "MAG_info.tsv"), "w") as f:
    f.write("MAG\thabitat\tGTDB\tn_contigs\n")
    for r in info_rows:
        f.write("\t".join(map(str, r)) + "\n")

print(f"合并完成: {len(mags)} 个 MAG, {n_total} 条 contigs -> MAG_contigs.fasta", file=sys.stderr)
PYEOF
else
    echo "[Step1 跳过] ${BUILT_FASTA} 已存在"
fi

# ---------- 第 2-3 步: ARG / VFG blastn（与 contig 层参数一致）+ structure 合并 ----------
run_mag_blast() {
    # $1 = 标签 SARG|VFG；$2 = 数据库；$3 = structure 文件；$4 = 合并方式 sarg|vfg
    local tag="$1"; local db="$2"; local struct="$3"; local dtype="$4"
    local raw="${OUTPUT_DIR}/MAG_${tag}blast_raw.txt"
    local out="${OUTPUT_DIR}/MAG_${tag}blast.txt"
    local merged="${OUTPUT_DIR}/MAG_${tag}blast_merged.txt"

    if [[ ${FORCE} -eq 1 || ! -s ${merged} ]]; then
        echo "[${tag} blastn] $(date '+%H:%M:%S')"
        blastn -query "${BUILT_FASTA}" -db "${db}" \
            -evalue 1e-7 -num_threads "${THREADS}" -perc_identity 80 \
            -best_hit_score_edge 0.05 -best_hit_overhang 0.1 -max_target_seqs 1 \
            -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen" \
            -out "${raw}"
        # subject 覆盖度过滤: 比对长度(4)/基因全长(14) ≥ 0.7
        awk -F'\t' 'BEGIN{OFS="\t"} $14 > 0 && ($4 / $14) >= 0.7' "${raw}" > "${out}"
        echo "[${tag}] raw $(wc -l < "${raw}") -> filtered $(wc -l < "${out}")"

        # 合并 structure 结构注释（未匹配行保留 blast 列 + 空结构列）
        python3 - "${out}" "${struct}" "${merged}" "${dtype}" <<'PYEOF'
import re, sys

blast_file, struct_file, out_file, dtype = sys.argv[1:5]
BLAST_HEADER = ["qseqid","sseqid","pident","length","mismatch","gapopen",
                "qstart","qend","sstart","send","evalue","bitscore","qlen","slen"]

struct_header, sdict, key_col = [], {}, (1 if dtype == "sarg" else 0)
with open(struct_file) as f:
    for i, line in enumerate(f):
        line = line.rstrip("\n"); cols = line.split("\t")
        if i == 0:
            struct_header = cols; continue
        if len(cols) > key_col:
            k = cols[key_col].strip()
            if k:
                sdict[k] = cols

n_match = n_all = 0
with open(blast_file) as bf, open(out_file, "w") as of:
    of.write("\t".join(BLAST_HEADER + struct_header) + "\n")
    for line in bf:
        line = line.rstrip("\n")
        if not line:
            continue
        cols = line.split("\t")
        n_all += 1
        key = cols[1].strip()
        if dtype == "vfg":                    # VFG: sseqid 含 VFGxxxxxx(...)
            m = re.search(r'VFG\d+', key)
            key = m.group() if m else ""
        if key in sdict:
            of.write("\t".join(cols + sdict[key]) + "\n")
            n_match += 1
        else:
            of.write("\t".join(cols + [""] * len(struct_header)) + "\n")
print(f"[{dtype}] 结构合并: {n_match}/{n_all} 行匹配", file=sys.stderr)
PYEOF
    else
        echo "[${tag} 跳过] ${merged} 已存在"
    fi
}

run_mag_blast "ARG" "${SARG_DB}" "${SARG_STRUCTURE}" "sarg"
run_mag_blast "VFG" "${VFDB_DB}" "${VFDB_STRUCTURE}" "vfg"

# ---------- 第 4 步（可选）: MGE contig 映射 ----------
MGE_OUT="${OUTPUT_DIR}/MAG_MGE_annotation.tsv"
if [[ -n "${MGE_SUMMARY_DIR}" ]]; then
    [[ -d "${MGE_SUMMARY_DIR}" ]] || { echo "错误: --mge_summary 目录不存在: ${MGE_SUMMARY_DIR}"; exit 1; }
    if [[ ${FORCE} -eq 1 || ! -s ${MGE_OUT} ]]; then
        echo "[Step4] MGE contig 映射"
        python3 - "${OUTPUT_DIR}" "${MGE_SUMMARY_DIR}" "${MGE_OUT}" <<'PYEOF'
import glob, os, sys

out_dir, mge_dir, out_file = sys.argv[1:4]

# MAG名 -> {contig原始ID}（MAG_contigs.fasta 头部 "MAG名|原始ID"）
mag_contigs, contig2mag = {}, {}
with open(os.path.join(out_dir, "MAG_contigs.fasta")) as f:
    for line in f:
        if line.startswith(">"):
            mag, _, cid = line[1:].split()[0].partition("|")
            mag_contigs.setdefault(mag, set()).add(cid)
            contig2mag[cid] = mag

# MAG 名前缀 = 样本名（dRep 命名: {样本}_Refined_{N}）
def sample_of(mag):
    return mag.split("_Refined_")[0] if "_Refined_" in mag else None

# 遍历 contig 层 mobileOG summary.csv（列: ,Specific Contig,Bacteriophages,Insertion
# sequences,Integrative elements,Multiple,Plasmids,...）
mge_types = {}   # MAG -> set(MGE类型)
n_mapped = 0
for csv in sorted(glob.glob(os.path.join(mge_dir, "**", "*.summary.csv"), recursive=True)):
    with open(csv) as f:
        hdr = f.readline().rstrip("\n").split(",")
        for line in f:
            c = line.rstrip("\n").split(",")
            if len(c) < 8 or not c[1]:
                continue
            cid = c[1]                                    # contig 层 ID（含样本后缀）
            for mag, contigs in mag_contigs.items():
                sample = sample_of(mag)
                if not sample:
                    continue
                suffix = "_" + sample
                if not cid.endswith(suffix):
                    continue
                orig = cid[: -len(suffix)]
                if orig in contigs:                       # 原始 contig ID 属于该 MAG
                    types = {t for t, v in zip(hdr[2:8], c[2:8])
                             if v.replace(".", "").replace("-", "").isdigit() and float(v) > 0}
                    if types:
                        mge_types.setdefault(mag, set()).update(types)
                    n_mapped += 1

with open(out_file, "w") as f:
    f.write("MAG\tn_MGE_types\tMGE_types\n")
    for mag in sorted(mag_contigs):
        ts = sorted(mge_types.get(mag, set()))
        f.write(f"{mag}\t{len(ts)}\t{'|'.join(ts)}\n")
print(f"MGE 映射: {n_mapped} 条命中, {len(mge_types)} 个 MAG 携带 MGE", file=sys.stderr)
PYEOF
    else
        echo "[Step4 跳过] ${MGE_OUT} 已存在"
    fi
else
    echo "[Step4 跳过] 未指定 --mge_summary，不做 MGE 映射"
fi

# ---------- 第 5 步: 逐 MAG 汇总 ----------
echo "[Step5] 逐 MAG 汇总"
python3 - "${OUTPUT_DIR}" <<'PYEOF'
import os, sys

out_dir = sys.argv[1]

# MAG 信息
info = {}
with open(os.path.join(out_dir, "MAG_info.tsv")) as f:
    f.readline()
    for line in f:
        c = line.rstrip("\n").split("\t")
        if len(c) >= 4:
            info[c[0]] = (c[1], c[2], int(c[3]))

def agg_blast(merged_file, type_idx, name):
    """type_idx: 类型列 0-indexed；返回 MAG -> set(类型) 与 (MAG,contig)->类型"""
    hits, per_mag = {}, {}
    if not os.path.isfile(merged_file):
        return hits, per_mag
    with open(merged_file) as f:
        f.readline()
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= type_idx or not c[0]:
                continue
            mag, _, contig = c[0].partition("|")
            typ = c[type_idx].strip()
            hits[(mag, contig, name)] = typ
            per_mag.setdefault(mag, set()).add(typ)
    return hits, per_mag

arg_hits, arg_mag = agg_blast(os.path.join(out_dir, "MAG_ARGblast_merged.txt"), 33, "ARG")
vfg_hits, vfg_mag = agg_blast(os.path.join(out_dir, "MAG_VFGblast_merged.txt"), 16, "VFG")

# 汇总表: MAG/habitat/GTDB/n_contigs/n_ARG/n_VFG/ARG_types/VFG_categories
with open(os.path.join(out_dir, "MAG_ARG_annotation.tsv"), "w") as f:
    f.write("MAG\thabitat\tGTDB\tn_contigs\tn_ARG\tn_VFG\tARG_types\tVFG_categories\n")
    for mag in sorted(info):
        hab, tax, nc = info[mag]
        at = arg_mag.get(mag, set())
        vt = vfg_mag.get(mag, set())
        f.write(f"{mag}\t{hab}\t{tax}\t{nc}\t{len(at)}\t{len(vt)}\t"
                f"{'|'.join(sorted(at))}\t{'|'.join(sorted(vt))}\n")

# 逐 contig 命中明细
with open(os.path.join(out_dir, "MAG_contig_hits.tsv"), "w") as f:
    f.write("MAG\tcontig\tanno_type\tcategory\n")
    for (mag, contig, name), typ in sorted(arg_hits.items()):
        f.write(f"{mag}\t{contig}\t{name}\t{typ}\n")
    for (mag, contig, name), typ in sorted(vfg_hits.items()):
        f.write(f"{mag}\t{contig}\t{name}\t{typ}\n")

n_arg = sum(1 for v in arg_mag.values() if v)
n_vfg = sum(1 for v in vfg_mag.values() if v)
print(f"汇总完成: {len(info)} 个 MAG, 含 ARG {n_arg} 个, 含 VFG {n_vfg} 个", file=sys.stderr)
PYEOF

echo ""
echo "MAG ARG/VFG/MGE 注释完成。输出目录: ${OUTPUT_DIR}"
echo "  MAG_contigs.fasta / MAG_info.tsv            合并 contigs 与 MAG 信息"
echo "  MAG_ARGblast_{raw,merged}.txt                ARG 注释（含 structure 合并）"
echo "  MAG_VFGblast_{raw,merged}.txt                VFG 注释（含 structure 合并）"
echo "  MAG_MGE_annotation.tsv                       MGE 携带统计（--mge_summary 时）"
echo "  MAG_ARG_annotation.tsv / MAG_contig_hits.tsv 逐 MAG / 逐 contig 汇总"
