#!/bin/bash
# ============================================================
# Gtdbtk_classify.sh — MAGs 物种分类注释通用脚本（GTDB-Tk）
# （classify_wf 分类 + 可选 gtdbtk infer 构建 de novo 系统发育树）
#
# 目的    : 对去冗余后的代表性 MAGs 进行 GTDB 分类注释（域到种水平），
#           可选基于用户 MSA 构建 de novo 进化树
# 输入    : 基因组/MAGs 目录（如 Drep_dereplicate.sh 的 dereplicated_genomes）
# 输出    : classify/{prefix}.bac120.summary.tsv + ar53.summary.tsv   分类汇总表
#           classify/{prefix}.{domain}.classify.tree.*                 分类树
#           align/、identify/                                          比对与标记基因
#           GTDB_infer/（--infer 时）                                   de novo 树
# 依赖    : gtdbtk 2.4.0（conda 环境: gtdbtk，内置 pplacer/prodigal/fastANI）
# 数据库  : GTDB r220（本服务器: /disk/long1996/miniconda3/envs/gtdbtk/share/gtdbtk-2.4.0/db/release220，
#           可用 --db 指定，留空则使用工具默认/GTDBTK_DATA_PATH）
#
# 用法示例:
#   # 仅分类（输入已 dRep 去冗余，跳过 ANI 初筛）
#   bash Gtdbtk_classify.sh -i /path/to/10_drep/result/dereplicated_genomes \
#       -o /path/to/11_gtdbtk -t 32
#
#   # 分类 + de novo 建树
#   bash Gtdbtk_classify.sh -i /path/to/dereplicated_genomes -o /path/to/11_gtdbtk \
#       -t 32 --infer
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                # 基因组/MAGs 目录（必需）
OUTPUT_DIR="./11_gtdbtk"
DB_DIR=""                   # GTDB-Tk 数据库目录（留空=工具默认/GTDBTK_DATA_PATH）
EXT="fa"                    # 基因组文件扩展名
PREFIX="tax"                # 输出前缀
CPUS=32                     # --cpus
PPLACER_CPUS=32             # --pplacer_cpus
SKIP_ANI_SCREEN=1           # 1 = 跳过 ANI 初筛（输入已去冗余，项目实际做法）
RUN_INFER=0                 # 1 = classify 后运行 gtdbtk infer 构建 de novo 树
FORCE=0                     # 1 = 强制重跑；0 = 结果已存在则跳过（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Gtdbtk_classify.sh -i <基因组目录> [选项]

必需参数:
  -i, --input     <dir>   基因组/MAGs 目录（如 dRep 的 dereplicated_genomes）

可选参数:
  -o, --output    <dir>   输出根目录（默认: ./11_gtdbtk）
      --db        <dir>   GTDB-Tk 数据库目录（留空=工具默认/GTDBTK_DATA_PATH）
      --ext       <str>   基因组文件扩展名（默认: fa）
      --prefix    <str>   输出前缀（默认: tax）
  -t, --cpus      <int>   --cpus（默认: 32）
      --pplacer_cpus <int>  --pplacer_cpus（默认: 32）
      --run_ani_screen    运行 ANI 初筛（默认跳过，适用于未去冗余的输入）
      --infer             classify 后运行 gtdbtk infer 构建 de novo 树
  -f, --force             强制重跑（默认结果已存在则跳过）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)       INPUT_DIR="$2";     shift 2 ;;
        -o|--output)      OUTPUT_DIR="$2";    shift 2 ;;
        --db)             DB_DIR="$2";        shift 2 ;;
        --ext)            EXT="$2";           shift 2 ;;
        --prefix)         PREFIX="$2";        shift 2 ;;
        -t|--cpus)        CPUS="$2";          shift 2 ;;
        --pplacer_cpus)   PPLACER_CPUS="$2";  shift 2 ;;
        --run_ani_screen) SKIP_ANI_SCREEN=0;  shift 1 ;;
        --infer)          RUN_INFER=1;        shift 1 ;;
        -f|--force)       FORCE=1;            shift 1 ;;
        -h|--help)        usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
command -v gtdbtk >/dev/null 2>&1 || { echo "错误: 未找到 gtdbtk（本服务器: conda activate gtdbtk）"; exit 1; }
[[ -z "${DB_DIR}" || -d "${DB_DIR}" ]] || { echo "错误: GTDB 数据库目录不存在: ${DB_DIR}"; exit 1; }

# 转为绝对路径
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)

mkdir -p "${OUTPUT_DIR}"
OUTPUT_DIR=$(cd "${OUTPUT_DIR}" && pwd)

# ---------- 第 1 步: classify_wf 分类 ----------
CLASSIFY_FLAG="${OUTPUT_DIR}/classify/${PREFIX}.bac120.summary.tsv"
if [[ ${FORCE} -eq 0 && -s ${CLASSIFY_FLAG} ]]; then
    echo "检测到分类结果已存在（${CLASSIFY_FLAG}），跳过 classify_wf（-f 可强制重跑）"
else
    n_genomes=$(ls "${INPUT_DIR}"/*."${EXT}" 2>/dev/null | wc -l || true)
    [[ ${n_genomes} -gt 0 ]] || { echo "错误: ${INPUT_DIR} 中未找到 *.${EXT} 基因组文件"; exit 1; }
    echo "[classify_wf] 输入 ${n_genomes} 个基因组"

    # gtdbtk 要求输出目录不存在，重跑前清理
    rm -rf "${OUTPUT_DIR}"/{classify,align,identify}
    rm -f "${OUTPUT_DIR}"/gtdbtk.{json,log,warnings.log}

    gtdbtk_args=( classify_wf
        --genome_dir "${INPUT_DIR}"
        --out_dir "${OUTPUT_DIR}"
        --extension "${EXT}"
        --prefix "${PREFIX}"
        --cpus "${CPUS}"
        --pplacer_cpus "${PPLACER_CPUS}"
    )
    [[ -n "${DB_DIR}" ]] && gtdbtk_args+=( --gtdbtk_data "${DB_DIR}" )
    [[ ${SKIP_ANI_SCREEN} -eq 1 ]] && gtdbtk_args+=( --skip_ani_screen )

    gtdbtk "${gtdbtk_args[@]}" > "${OUTPUT_DIR}/gtdbtk_classify.log" 2>&1
    echo "[classify_wf 完成] -> ${CLASSIFY_FLAG}"
fi

# ---------- 第 2 步（可选）: gtdbtk infer 构建 de novo 树 ----------
if [[ ${RUN_INFER} -eq 1 ]]; then
    INFER_FLAG="${OUTPUT_DIR}/GTDB_infer/infer/intermediate_results/${PREFIX}.unrooted.tree"
    if [[ ${FORCE} -eq 0 && -s ${INFER_FLAG} ]]; then
        echo "检测到 infer 结果已存在（${INFER_FLAG}），跳过（-f 可强制重跑）"
    else
        MSA="${OUTPUT_DIR}/align/${PREFIX}.bac120.user_msa.fasta.gz"
        [[ -f ${MSA} ]] || { echo "错误: 未找到 MSA 文件: ${MSA}（需先成功运行 classify_wf）"; exit 1; }

        echo "[gtdbtk infer] 基于用户 MSA 构建 de novo 树"
        rm -rf "${OUTPUT_DIR}/GTDB_infer"
        gtdbtk infer \
            --msa_file "${MSA}" \
            --out_dir "${OUTPUT_DIR}/GTDB_infer" \
            --prefix "${PREFIX}" \
            --cpus "${CPUS}" \
            > "${OUTPUT_DIR}/gtdbtk_infer.log" 2>&1
        echo "[gtdbtk infer 完成] -> ${INFER_FLAG}"
    fi
fi

# ---------- 结果展示 ----------
echo ""
echo "GTDB-Tk 分类完成。输出目录: ${OUTPUT_DIR}"
echo "  分类汇总: classify/${PREFIX}.bac120.summary.tsv / ${PREFIX}.ar53.summary.tsv"
echo "  分类树:   classify/${PREFIX}.*.classify.tree.*"
if [[ ${RUN_INFER} -eq 1 ]]; then
    echo "  de novo 树: GTDB_infer/infer/intermediate_results/${PREFIX}.unrooted.tree"
fi
