#!/bin/bash
# ============================================================
# Plasflow_plasmid_prediction.sh — ARG/VFG-carrying contigs 质粒预测通用脚本
# （PlasFlow：从 contig 注释结果中提取携带 ARG/VFG 的 contigs 并预测质粒/染色体来源）
#
# 目的    : 对携带 ARG（ACC）/ VFG（VCC）的 contigs 运行 PlasFlow，判断其位于
#           质粒还是染色体，输出分类表与分类后的 fasta
# 流程    :
#   1. 提取: 从 blast 注释结果（SARGblast.txt / VFGblast.txt 第一列 qseqid）
#            在合并 contigs fasta 中提取 ARG/VFG-carrying contigs（ACC.fasta / VCC.fasta）
#            （也可用 --acc_fasta/--vcc_fasta 直接提供已提取的 fasta）
#   2. 分块: 按记录边界均分 fasta（PlasFlow 无多线程参数，分块并行加速；
#            PlasFlow 逐 contig 独立预测，分块不改变结果）
#   3. 并行预测: 每块一个实例（taskset 锁核避免超订），--threshold 0.7
#   4. 合并: 各块 tsv 按表头合并；chromosomes/plasmids/unclassified fasta 拼接
#
# 输入    : 合并 contigs fasta（-i）+ 注释结果（--sarg_ann/--vfg_ann），
#           或直接提供已提取的 --acc_fasta/--vcc_fasta（至少提供其一）
# 输出    : ACC_plasflow.tsv / VCC_plasflow.tsv 及
#           *_chromosomes.fasta / *_plasmids.fasta / *_unclassified.fasta
# 依赖    : PlasFlow 1.1.0 + R（conda 环境: plasflow）
#           GNU parallel（可选，缺失时串行）
#
# 用法示例:
#   # 从注释结果提取并预测（ARG + VFG 都跑）
#   bash Plasflow_plasmid_prediction.sh -i /path/to/contig_annotation/merged.fasta \
#       --sarg_ann /path/to/contig_annotation/SARGblast.txt \
#       --vfg_ann /path/to/contig_annotation/VFGblast.txt \
#       -o /path/to/plasflow_prediction -j 32
#
#   # 只预测 ARG-carrying contigs
#   bash Plasflow_plasmid_prediction.sh --acc_fasta /path/to/ACC.fasta -o /path/to/out
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
CONTIGS_FASTA=""            # 合并 contigs fasta（提取模式必需）
SARG_ANN=""                 # ARG 注释结果（第一列为 qseqid）
VFG_ANN=""                  # VFG 注释结果（第一列为 qseqid）
ACC_FASTA=""                # 已提取的 ARG-carrying contigs fasta（提供则跳过提取）
VCC_FASTA=""                # 已提取的 VFG-carrying contigs fasta
OUTPUT_DIR="./plasflow_prediction"
THRESHOLD=0.7               # PlasFlow 分类阈值
JOBS=32                     # 总并行实例数（每实例 cores_per_job 个核）
CORES_PER_JOB=2             # 每实例 taskset 锁核数（JOBS × CORES_PER_JOB ≤ 总核数）
PLASFLOW=""                 # PlasFlow.py 路径（留空=自动查找 PATH）
FORCE=0                     # 1 = 强制重跑；0 = 跳过已完成步骤（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Plasflow_plasmid_prediction.sh [输入选项] [其他选项]

输入（至少提供其一）:
  -i, --contigs    <file>  合并 contigs fasta（配合 --sarg_ann/--vfg_ann 提取用）
      --sarg_ann   <file>  ARG 注释结果（第一列为 contig ID，提取 ACC）
      --vfg_ann    <file>  VFG 注释结果（第一列为 contig ID，提取 VCC）
      --acc_fasta  <file>  已提取的 ARG-carrying contigs fasta（跳过提取步骤）
      --vcc_fasta  <file>  已提取的 VFG-carrying contigs fasta（跳过提取步骤）

可选参数:
  -o, --output    <dir>    输出目录（默认: ./plasflow_prediction）
      --threshold <num>    PlasFlow 分类阈值（默认: 0.7）
  -j, --jobs      <int>    总并行实例数（默认: 32）
      --cores_per_job <int> 每实例锁核数（默认: 2；乘积不宜超过服务器总核数）
      --plasflow  <path>   PlasFlow.py 路径（留空=自动查找）
  -f, --force              强制重跑（默认跳过已完成步骤）
  -h, --help               显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--contigs)      CONTIGS_FASTA="$2"; shift 2 ;;
        --sarg_ann)        SARG_ANN="$2";      shift 2 ;;
        --vfg_ann)         VFG_ANN="$2";       shift 2 ;;
        --acc_fasta)       ACC_FASTA="$2";     shift 2 ;;
        --vcc_fasta)       VCC_FASTA="$2";     shift 2 ;;
        -o|--output)       OUTPUT_DIR="$2";    shift 2 ;;
        --threshold)       THRESHOLD="$2";     shift 2 ;;
        -j|--jobs)         JOBS="$2";          shift 2 ;;
        --cores_per_job)   CORES_PER_JOB="$2"; shift 2 ;;
        --plasflow)        PLASFLOW="$2";      shift 2 ;;
        -f|--force)        FORCE=1;            shift 1 ;;
        -h|--help)         usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
# PlasFlow.py 路径（显式指定 > PATH 查找）
[[ -n "${PLASFLOW}" ]] || PLASFLOW=$(command -v PlasFlow.py 2>/dev/null || true)
[[ -n "${PLASFLOW}" && -f "${PLASFLOW}" ]] || {
    echo "错误: 未找到 PlasFlow.py（本服务器: conda activate plasflow，或用 --plasflow 指定）"; exit 1; }

# R_HOME（PlasFlow 依赖 R）: 优先环境变量，其次从当前 conda 环境推断
if [[ -z "${R_HOME:-}" ]]; then
    if [[ -n "${CONDA_PREFIX:-}" && -d "${CONDA_PREFIX}/lib/R" ]]; then
        export R_HOME="${CONDA_PREFIX}/lib/R"
    else
        echo "错误: 未设置 R_HOME。请先 conda activate plasflow，或手动 export R_HOME=.../lib/R"
        exit 1
    fi
fi

# 确定要处理的任务: ACC（ARG-carrying）与/或 VCC（VFG-carrying）
[[ -n "${SARG_ANN}" || -n "${ACC_FASTA}" || -n "${VFG_ANN}" || -n "${VCC_FASTA}" ]] || {
    echo "错误: 必须提供 --sarg_ann/--vfg_ann 或 --acc_fasta/--vcc_fasta 之一"; usage; exit 1; }

mkdir -p "${OUTPUT_DIR}"

# ---------- 内嵌 python: 按注释文件第一列从 fasta 提取 contigs ----------
extract_contigs() {
    # $1 = 注释文件；$2 = contigs fasta；$3 = 输出 fasta
    python3 - "$1" "$2" "$3" <<'PYEOF'
import sys

ann_file, fa_file, out_file = sys.argv[1], sys.argv[2], sys.argv[3]

# 读取注释文件第一列（qseqid），去重存为集合
wanted = set()
with open(ann_file) as f:
    f.readline()  # 跳过表头
    for line in f:
        cols = line.rstrip("\n").split("\t")
        if cols and cols[0]:
            wanted.add(cols[0].strip())
print(f"目标 contig ID 数: {len(wanted)}", file=sys.stderr)

# 流式扫描 fasta，命中 ID 则写出
written = 0
with open(fa_file) as fin, open(out_file, "w") as fout:
    keep = False
    for line in fin:
        if line.startswith(">"):
            keep = line[1:].split()[0] in wanted
            if keep:
                written += 1
        if keep:
            fout.write(line)
print(f"提取序列数: {written} -> {out_file}", file=sys.stderr)
PYEOF
}

# ---------- 内嵌 python: 按记录边界均分 fasta 为 N 块 ----------
split_fasta() {
    # $1 = 输入 fasta；$2 = 输出前缀；$3 = 块数
    python3 - "$1" "$2" "$3" <<'PYEOF'
import sys

fa_in, prefix, n_chunks = sys.argv[1], sys.argv[2], int(sys.argv[3])

n_rec = sum(1 for l in open(fa_in) if l.startswith('>'))
per = -(-n_rec // n_chunks)  # 每块记录数（向上取整）

chunk, rec, out = -1, 0, None
with open(fa_in) as f:
    for line in f:
        if line.startswith('>'):
            if rec % per == 0:
                if out:
                    out.close()
                chunk += 1
                out = open(f"{prefix}_{chunk:02d}.fa", "w")
            rec += 1
        out.write(line)
if out:
    out.close()
print(f"输入 {n_rec} 条记录 -> {chunk + 1} 块（每块约 {per} 条）", file=sys.stderr)
PYEOF
}

# ---------- 准备每个任务的输入 fasta ----------
declare -A TAG_FASTA   # ACC/VCC -> fasta 路径
if [[ -n "${ACC_FASTA}" ]]; then
    [[ -f "${ACC_FASTA}" ]] || { echo "错误: --acc_fasta 文件不存在: ${ACC_FASTA}"; exit 1; }
    TAG_FASTA["ACC"]="${ACC_FASTA}"
elif [[ -n "${SARG_ANN}" ]]; then
    [[ -f "${SARG_ANN}" ]] || { echo "错误: --sarg_ann 文件不存在: ${SARG_ANN}"; exit 1; }
    [[ -n "${CONTIGS_FASTA}" && -f "${CONTIGS_FASTA}" ]] || {
        echo "错误: 提取模式需要 -i 指定 contigs fasta"; usage; exit 1; }
    extract_contigs "${SARG_ANN}" "${CONTIGS_FASTA}" "${OUTPUT_DIR}/ACC.fasta"
    TAG_FASTA["ACC"]="${OUTPUT_DIR}/ACC.fasta"
fi
if [[ -n "${VCC_FASTA}" ]]; then
    [[ -f "${VCC_FASTA}" ]] || { echo "错误: --vcc_fasta 文件不存在: ${VCC_FASTA}"; exit 1; }
    TAG_FASTA["VCC"]="${VCC_FASTA}"
elif [[ -n "${VFG_ANN}" ]]; then
    [[ -f "${VFG_ANN}" ]] || { echo "错误: --vfg_ann 文件不存在: ${VFG_ANN}"; exit 1; }
    [[ -n "${CONTIGS_FASTA}" && -f "${CONTIGS_FASTA}" ]] || {
        echo "错误: 提取模式需要 -i 指定 contigs fasta"; usage; exit 1; }
    extract_contigs "${VFG_ANN}" "${CONTIGS_FASTA}" "${OUTPUT_DIR}/VCC.fasta"
    TAG_FASTA["VCC"]="${OUTPUT_DIR}/VCC.fasta"
fi

# 每任务分块数 = 总实例数平均分配
n_tags=0
for t in ACC VCC; do [[ -n "${TAG_FASTA[$t]:-}" ]] && n_tags=$((n_tags + 1)); done
[[ ${n_tags} -gt 0 ]] || { echo "错误: 没有可处理的任务"; exit 1; }
CHUNKS_PER_TAG=$(( JOBS / n_tags ))
[[ ${CHUNKS_PER_TAG} -ge 1 ]] || CHUNKS_PER_TAG=1

# ---------- 单块 PlasFlow 预测函数（供 GNU parallel 调用） ----------
# 用法: run_chunk <块fasta> <任务序号>（序号用于 taskset 锁核分配）
run_chunk() {
    set -euo pipefail   # parallel 子 shell 不继承脚本选项，须在函数内重设
    local fa="$1"
    local idx="$2"
    local b="${fa%.fa}"
    local log="${b}.log"
    local fail_mark="${b}.fail"

    # taskset 锁核（可用时）: 按任务序号轮转分配核区间，避免超订
    local ts=()
    if command -v taskset >/dev/null 2>&1; then
        local slots=$(( $(nproc) / CORES_PER_JOB ))
        [[ ${slots} -lt 1 ]] && slots=1
        local c0=$(( ((idx - 1) % slots) * CORES_PER_JOB ))
        ts=(taskset -c "${c0}-$((c0 + CORES_PER_JOB - 1))")
    fi

    "${ts[@]}" "${PLASFLOW}" --input "${fa}" --output "${b}.tsv" \
        --threshold "${THRESHOLD}" > "${log}" 2>&1

    # 校验: 输出行数应为 记录数 + 1（表头）
    local nrec nrow
    nrec=$(grep -c '^>' "${fa}")
    nrow=$(wc -l < "${b}.tsv" 2>/dev/null || echo 0)
    if [[ "${nrow}" -eq $((nrec + 1)) ]]; then
        echo "[完成] $(basename "${b}") : ${nrec} 条记录"
    else
        echo "[异常] $(basename "${b}") : 输出 ${nrow} 行 ≠ 预期 $((nrec + 1)) 行"
        touch "${fail_mark}"
        return 1          # 非零退出码触发 --halt 停止调度
    fi
}
export -f run_chunk
export PLASFLOW THRESHOLD CORES_PER_JOB

# ---------- 每个任务: 分块 -> 并行预测 -> 合并 ----------
total_plasmid=0; total_chr=0; total_uncls=0
for tag in ACC VCC; do
    fa="${TAG_FASTA[$tag]:-}"
    [[ -n "${fa}" ]] || continue

    out_tsv="${OUTPUT_DIR}/${tag}_plasflow.tsv"
    if [[ ${FORCE} -eq 0 && -s ${out_tsv} ]]; then
        echo "[跳过] ${tag} PlasFlow 结果已存在: ${out_tsv}"
        continue
    fi

    echo "[${tag}] 输入: ${fa}"
    chunk_dir="${OUTPUT_DIR}/chunks_${tag}"
    mkdir -p "${chunk_dir}"
    split_fasta "${fa}" "${chunk_dir}/${tag}" "${CHUNKS_PER_TAG}"

    # 并行预测（taskset 锁核；parallel 缺失时串行）
    mapfile -t chunk_files < <(find "${chunk_dir}" -name "${tag}_*.fa" | sort)
    if command -v parallel >/dev/null 2>&1; then
        # {#} 为 parallel 任务序号（1 起），作为参数传入函数用于锁核分配
        printf '%s\n' "${chunk_files[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 run_chunk {} {#}
    else
        echo "提示: 未检测到 GNU parallel，按串行方式处理"
        ci=1
        for cf in "${chunk_files[@]}"; do run_chunk "${cf}" "${ci}"; ci=$((ci + 1)); done
    fi

    # 校验: 存在失败标记则中止该任务合并
    if compgen -G "${chunk_dir}/${tag}_*.fail" >/dev/null 2>&1; then
        echo "错误: ${tag} 存在失败的块，请检查 ${chunk_dir}/*.log 后重跑"
        exit 1
    fi

    # 合并 tsv（保留首个表头）与三类 fasta
    head -1 "${chunk_dir}/${tag}_00.tsv" > "${out_tsv}"
    for f in "${chunk_dir}"/${tag}_*.tsv; do tail -n +2 "${f}" >> "${out_tsv}"; done
    for suf in chromosomes plasmids unclassified; do
        : > "${out_tsv}_${suf}.fasta"
        for f in "${chunk_dir}"/${tag}_*.tsv_${suf}.fasta; do
            [[ -f "${f}" ]] && cat "${f}" >> "${out_tsv}_${suf}.fasta"
        done
    done

    n_plas=$(grep -c '^>' "${out_tsv}_plasmids.fasta" || true)
    n_chr=$(grep -c '^>' "${out_tsv}_chromosomes.fasta" || true)
    n_uncls=$(grep -c '^>' "${out_tsv}_unclassified.fasta" || true)
    total_plasmid=$((total_plasmid + n_plas))
    total_chr=$((total_chr + n_chr))
    total_uncls=$((total_uncls + n_uncls))
    echo "${tag}: tsv $(wc -l < "${out_tsv}") 行 | 质粒 ${n_plas} 条, 染色体 ${n_chr} 条, 未分类 ${n_uncls} 条"
done

echo ""
echo "PlasFlow 质粒预测完成。输出目录: ${OUTPUT_DIR}"
echo "  ACC_plasflow.tsv / VCC_plasflow.tsv        PlasFlow 分类表"
echo "  *_plasmids.fasta                            预测为质粒的 contigs"
echo "  *_chromosomes.fasta                         预测为染色体的 contigs"
echo "  *_unclassified.fasta                        未分类 contigs"
echo "总计: 质粒 ${total_plasmid} 条, 染色体 ${total_chr} 条, 未分类 ${total_uncls} 条"
