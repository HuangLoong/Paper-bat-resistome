#!/bin/bash
# ============================================================
# Drep_dereplicate.sh — MAGs 去冗余通用脚本（dRep dereplicate）
#
# 目的    : 汇集所有样本的提纯 MAGs，按 ANI/覆盖度聚类去冗余，
#           得到非冗余代表性基因组集（species-level dereplication）
# 流程    :
#   1. 收集: 各样本 bin_refinement_{样本}/{mags_dir}/*.fa 复制并重命名为
#            {样本}_{bin}.fa（与项目 drep 输入命名一致，如 FarAir1_Refined_14.fa）
#   2. dRep dereplicate: 内置 CheckM 质量过滤（-comp/-con）+ Mash 初筛 +
#            fastANI 聚类（-sa/-nc）→ 选出每个物种簇的代表基因组
# 输入    : bin_refinement 输出目录（含各样本的 50_10_MAGs）
# 输出    : result/dereplicated_genomes/*.fa        非冗余代表性 MAGs
#           result/data_tables/Wdb.csv               每个 MAG 的聚类信息
#           result/data_tables/genomeInfo.csv        完整度/污染度信息
#           result/figures/                          聚类图
# 依赖    : dRep 3.4.5（conda 环境: drep）+ checkm（dRep 内部调用，
#           须在 PATH 上，本服务器: conda env checkm）
#
# 用法示例:
#   bash Drep_dereplicate.sh -i /path/to/08_bin_refinement -o /path/to/10_drep \
#       -sa 0.95 -nc 0.30 -comp 50 -con 10 -p 56
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                # bin_refinement 输出目录（必需）
OUTPUT_DIR="./10_drep"
MAGS_DIR="50_10_MAGs"       # 每样本提纯 MAGs 子目录名
EXT="fa"                    # MAGs 文件扩展名
S_ANI=0.95                  # -sa: 次级聚类 ANI 阈值（物种水平去冗余）
COV_THRESH=0.30             # -nc: 覆盖度阈值
COMPLETENESS=50             # -comp: 质量过滤完整度阈值 %
CONTAMINATION=10            # -con: 质量过滤污染度阈值 %
THREADS=56                  # -p: 线程数
FORCE=0                     # 1 = 强制重跑；0 = 结果已存在则跳过（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Drep_dereplicate.sh -i <bin_refinement输出目录> [选项]

必需参数:
  -i, --input     <dir>   bin_refinement 输出目录（含 bin_refinement_{样本}/{mags_dir}/）

可选参数:
  -o, --output    <dir>   输出根目录（默认: ./10_drep）
      --mags_dir  <str>   每样本提纯 MAGs 子目录名（默认: 50_10_MAGs）
      --ext       <str>   MAGs 文件扩展名（默认: fa）
  -sa             <num>   次级聚类 ANI 阈值（默认: 0.95，物种水平）
  -nc             <num>   覆盖度阈值（默认: 0.30）
  -comp           <int>   完整度阈值 %（默认: 50）
  -con            <int>   污染度阈值 %（默认: 10）
  -p, --threads   <int>   线程数（默认: 56）
  -f, --force             强制重跑（默认结果已存在则跳过）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)      INPUT_DIR="$2";      shift 2 ;;
        -o|--output)     OUTPUT_DIR="$2";     shift 2 ;;
        --mags_dir)      MAGS_DIR="$2";       shift 2 ;;
        --ext)           EXT="$2";            shift 2 ;;
        -sa)             S_ANI="$2";          shift 2 ;;
        -nc)             COV_THRESH="$2";     shift 2 ;;
        -comp)           COMPLETENESS="$2";   shift 2 ;;
        -con)            CONTAMINATION="$2";  shift 2 ;;
        -p|--threads)    THREADS="$2";        shift 2 ;;
        -f|--force)      FORCE=1;             shift 1 ;;
        -h|--help)       usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
command -v dRep >/dev/null 2>&1 || { echo "错误: 未找到 dRep（本服务器: conda activate drep）"; exit 1; }
command -v checkm >/dev/null 2>&1 || {
    echo "错误: 未找到 checkm。dRep 内部调用 checkm lineage_wf，须在 PATH 上"
    echo "      （本服务器: conda activate checkm，或将 checkm 环境 bin 加入 PATH）"
    exit 1
}

# 转为绝对路径
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)

mkdir -p "${OUTPUT_DIR}"
OUTPUT_DIR=$(cd "${OUTPUT_DIR}" && pwd)

RESULT_DIR="${OUTPUT_DIR}/result"
MAG_INPUT_DIR="${OUTPUT_DIR}/input_mags"

# ---------- 断点续跑: dRep 结果已存在则跳过 ----------
if [[ ${FORCE} -eq 0 && -d "${RESULT_DIR}/dereplicated_genomes" \
      && -n "$(ls -A "${RESULT_DIR}/dereplicated_genomes" 2>/dev/null)" ]]; then
    n=$(ls "${RESULT_DIR}/dereplicated_genomes"/*."${EXT}" 2>/dev/null | wc -l || true)
    echo "检测到 dRep 结果已存在（${n} 个代表性 MAGs），跳过（-f 可强制重跑）"
    exit 0
fi

# ---------- 第 1 步: 收集各样本 MAGs 并重命名为 {样本}_{bin}.fa ----------
echo "[收集] 汇集各样本 MAGs -> ${MAG_INPUT_DIR}"
rm -rf "${MAG_INPUT_DIR}"
mkdir -p "${MAG_INPUT_DIR}"

shopt -s nullglob
sample_dirs=("${INPUT_DIR}"/bin_refinement_*/)
[[ ${#sample_dirs[@]} -gt 0 ]] || { echo "错误: ${INPUT_DIR} 中未找到 bin_refinement_* 目录"; exit 1; }

n_mags=0
for d in "${sample_dirs[@]}"; do
    sid=$(basename "${d}")
    sid="${sid#bin_refinement_}"
    if [[ ! -d "${d}${MAGS_DIR}" ]]; then
        echo "警告: 样本 ${sid} 缺少 ${MAGS_DIR} 目录，已跳过"
        continue
    fi
    for fa in "${d}${MAGS_DIR}"/*."${EXT}"; do
        cp "${fa}" "${MAG_INPUT_DIR}/${sid}_$(basename "${fa}")"
        n_mags=$((n_mags + 1))
    done
done
[[ ${n_mags} -gt 0 ]] || { echo "错误: 未收集到任何 MAGs"; exit 1; }
echo "共汇集 ${n_mags} 个 MAGs（命名: {样本}_{bin}.fa）"

# ---------- 第 2 步: dRep dereplicate ----------
echo "[dRep] 去冗余参数: -sa ${S_ANI} -nc ${COV_THRESH} -comp ${COMPLETENESS} -con ${CONTAMINATION} -p ${THREADS}"
rm -rf "${RESULT_DIR}"

# dRep 要求 work_directory 可写且不存在；-g 传入绝对路径的 MAGs 列表
mapfile -t mag_files < <(find "${MAG_INPUT_DIR}" -name "*."${EXT} -type f | sort)
dRep dereplicate "${RESULT_DIR}" \
    -g "${mag_files[@]}" \
    -sa "${S_ANI}" \
    -nc "${COV_THRESH}" \
    -comp "${COMPLETENESS}" \
    -con "${CONTAMINATION}" \
    -p "${THREADS}" \
    > "${OUTPUT_DIR}/drep.log" 2>&1

# ---------- 结果展示 ----------
echo ""
echo "dRep 去冗余完成。"
echo "  输入 MAGs: ${n_mags} 个"
echo "  代表性 MAGs: $(ls "${RESULT_DIR}"/dereplicated_genomes/*."${EXT}" 2>/dev/null | wc -l) 个 -> ${RESULT_DIR}/dereplicated_genomes/"
echo "  聚类信息: ${RESULT_DIR}/data_tables/Wdb.csv"
echo "  质量信息: ${RESULT_DIR}/data_tables/genomeInfo.csv"
echo "  聚类图: ${RESULT_DIR}/figures/"
