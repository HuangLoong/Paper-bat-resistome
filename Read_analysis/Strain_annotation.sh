#!/bin/bash
# ============================================================
# Strain_annotation.sh — clean reads 菌株注释通用脚本
# （MetaPhlAn 4 物种/SGB 丰度谱 + StrainPhlAn 4 菌株水平系统发育分析）
#
# 流程:
#   1. metaphlan          双端 reads -> 物种/菌株(SGB)相对丰度谱 + bowtie2 SAM
#   2. merge_metaphlan_tables  合并所有样本丰度谱为一张表
#   3. sample2markers     SAM -> 每样本共识标记序列 (consensus_markers/*.json.bz2)
#   4. strainphlan        (可选) --print_clades 列出候选分支;
#                         --clades 对指定分支构建菌株系统发育树
#
# 目的    : 对去宿主后的双端 clean reads 进行物种/菌株注释与菌株系统发育分析
# 输入    : 去宿主后双端 reads（默认 *_R1.host_removed.fastq.gz / _R2，后缀可自定义）
# 输出    : MetaPhlAn 丰度谱、合并丰度表、SAM/Mapout、共识标记、StrainPhlAn 菌株树
# 依赖    : metaphlan 4.2.4 + strainphlan 4.2.4 + sample2markers.py + bowtie2
#           （conda 环境: metaphlan4）
#           GNU parallel（可选，缺失时自动串行）
#
# 数据库说明:
#   本服务器数据库: /mnt/LONG/Database/Metaphlan4/ChocoPhlAn_vJan25
#   （含 mpa_latest 指针文件、mpa_*_SGB_*.bt2l bowtie2 索引、*.pkl 标记库）
#   --db 为必需参数；脚本自动读取 mpa_latest 确定数据库前缀
#
# 用法示例:
#   # 第一步: MetaPhlAn 物种/菌株丰度谱（默认行为）
#   bash Strain_annotation.sh -i /path/to/02_dehost \
#       --db /mnt/LONG/Database/Metaphlan4/ChocoPhlAn_vJan25 \
#       -o /path/to/05_strain_annotation -t 32 -j 2
#
#   # 第二步: 列出 StrainPhlAn 候选分支（需先完成第一步）
#   bash Strain_annotation.sh -i /path/to/02_dehost --db ... -o ... \
#       -g /path/to/group_metadata.txt --print_clades
#
#   # 第三步: 对指定分支构建菌株树
#   bash Strain_annotation.sh -i /path/to/02_dehost --db ... -o ... \
#       -g /path/to/group_metadata.txt --clades "t__SGB10005 t__SGB10118"
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                              # 输入目录（必需）
DB_DIR=""                                 # MetaPhlAn 数据库目录（必需）
OUTPUT_DIR="./05_strain_annotation"
THREADS=32                                # metaphlan/strainphlan 线程数（--nproc 上限 32）
JOBS=2                                    # 并行样本数（单进程约 16GB 内存，按内存估算）
SUFFIX1="_R1.host_removed.fastq.gz"       # 输入 R1 后缀（去宿主输出默认命名）
SUFFIX2="_R2.host_removed.fastq.gz"       # 输入 R2 后缀
GROUPS_FILE=""                            # 分组文件（TSV: Sample\tGroup，StrainPhlAn 用；缺省全部归 All）
PRINT_CLADES=0                            # 1 = 仅列出 StrainPhlAn 候选分支
CLADES=""                                 # 要构建菌株树的分支（空格分隔，如 "t__SGB10005 t__SGB10118"）
REFERENCE=""                              # 可选: 参考基因组 fasta（传给 strainphlan --references）
PHYLOPHLAN_MODE=""                        # 可选: accurate|fast（留空=工具默认）
FORCE=0                                   # 1 = 强制重跑；0 = 跳过已完成步骤（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Strain_annotation.sh -i <输入目录> --db <MetaPhlAn数据库> [选项]

必需参数:
  -i, --input     <dir>   去宿主后双端 clean reads 目录
      --db        <dir>   MetaPhlAn 数据库目录（含 mpa_latest、mpa_*.bt2l、*.pkl）

可选参数:
  -o, --output    <dir>   输出根目录（默认: ./05_strain_annotation）
  -t, --threads   <int>   线程数（默认: 32，metaphlan --nproc 上限）
  -j, --jobs      <int>   并行样本数（默认: 2，单进程约 16GB 内存）
  -1, --suffix1   <str>   输入 R1 后缀（默认: _R1.host_removed.fastq.gz）
  -2, --suffix2   <str>   输入 R2 后缀（默认: _R2.host_removed.fastq.gz）
  -g, --groups    <file>  分组文件（TSV: Sample<Tab>Group），StrainPhlAn 按组分析
      --print_clades      仅列出 StrainPhlAn 候选分支（菌株树构建前先跑此步）
      --clades     <str>  要构建菌株树的分支，空格分隔（如 "t__SGB10005 t__SGB10118"）
      --reference  <file> 参考基因组 fasta（可选，供 StrainPhlAn 建树参照）
      --phylophlan_mode <str>
                          StrainPhlAn 建树模式: accurate|fast（留空=工具默认）
  -f, --force             强制重跑（默认跳过已完成步骤）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)         INPUT_DIR="$2";     shift 2 ;;
        --db)               DB_DIR="$2";        shift 2 ;;
        -o|--output)        OUTPUT_DIR="$2";    shift 2 ;;
        -t|--threads)       THREADS="$2";       shift 2 ;;
        -j|--jobs)          JOBS="$2";          shift 2 ;;
        -1|--suffix1)       SUFFIX1="$2";       shift 2 ;;
        -2|--suffix2)       SUFFIX2="$2";       shift 2 ;;
        -g|--groups)        GROUPS_FILE="$2";   shift 2 ;;
        --print_clades)     PRINT_CLADES=1;     shift 1 ;;
        --clades)           CLADES="$2";        shift 2 ;;
        --reference)        REFERENCE="$2";     shift 2 ;;
        --phylophlan_mode)  PHYLOPHLAN_MODE="$2"; shift 2 ;;
        -f|--force)         FORCE=1;            shift 1 ;;
        -h|--help)          usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
[[ -n "${DB_DIR}" ]] || { echo "错误: 必须指定 MetaPhlAn 数据库 --db"; usage; exit 1; }
[[ -d "${DB_DIR}" ]] || { echo "错误: 数据库目录不存在: ${DB_DIR}"; exit 1; }
[[ "${SUFFIX1}" != "${SUFFIX2}" ]] || { echo "错误: R1/R2 后缀不能相同"; exit 1; }
command -v metaphlan >/dev/null 2>&1 || { echo "错误: 未找到 metaphlan（本服务器: conda activate metaphlan4）"; exit 1; }
command -v strainphlan >/dev/null 2>&1 || { echo "错误: 未找到 strainphlan（本服务器: conda activate metaphlan4）"; exit 1; }
command -v sample2markers.py >/dev/null 2>&1 || { echo "错误: 未找到 sample2markers.py（本服务器: conda activate metaphlan4）"; exit 1; }
command -v merge_metaphlan_tables.py >/dev/null 2>&1 || { echo "错误: 未找到 merge_metaphlan_tables.py（本服务器: conda activate metaphlan4）"; exit 1; }

# 从数据库目录的 mpa_latest 指针文件推断数据库前缀（含 .pkl 标记库与 .bt2l 索引）
[[ -f "${DB_DIR}/mpa_latest" ]] || { echo "错误: ${DB_DIR} 中未找到 mpa_latest 指针文件"; exit 1; }
DB_PREFIX=$(cat "${DB_DIR}/mpa_latest")
DB_PKL="${DB_DIR}/${DB_PREFIX}.pkl"
[[ -f "${DB_PKL}" ]] || { echo "错误: 未找到标记库文件: ${DB_PKL}"; exit 1; }
[[ -f "${DB_DIR}/${DB_PREFIX}.1.bt2l" ]] || { echo "错误: 未找到 bowtie2 索引: ${DB_DIR}/${DB_PREFIX}.1.bt2l"; exit 1; }

# 转为绝对路径
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)
DB_DIR=$(cd "${DB_DIR}" && pwd)
DB_PKL="${DB_DIR}/${DB_PREFIX}.pkl"

# ---------- 输出目录结构 ----------
PROF_DIR="${OUTPUT_DIR}/profiles"          # MetaPhlAn 丰度谱
SAM_DIR="${OUTPUT_DIR}/Sam"                # bowtie2 SAM（StrainPhlAn 输入）
MAP_DIR="${OUTPUT_DIR}/Mapout"             # bowtie2 比对输出
MARKER_DIR="${OUTPUT_DIR}/consensus_markers"  # 每样本共识标记
SP_DIR="${OUTPUT_DIR}/strainphlan"         # StrainPhlAn 结果（按组/分支组织）
LOG_DIR="${OUTPUT_DIR}/logs"
mkdir -p "${PROF_DIR}" "${SAM_DIR}" "${MAP_DIR}" "${MARKER_DIR}" "${SP_DIR}" "${LOG_DIR}"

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

echo "共发现 ${#samples[@]} 个双端样本。数据库: ${DB_PREFIX}"

# ---------- 第 1 步: MetaPhlAn 4 丰度谱（批量并行） ----------
run_metaphlan() {
    set -euo pipefail   # parallel 子 shell 不继承脚本选项，须在函数内重设
    local sid="$1"
    local prof="${PROF_DIR}/${sid}.txt"
    local sam="${SAM_DIR}/${sid}.sam.bz2"
    local map="${MAP_DIR}/${sid}.bowtie2.bz2"
    local log="${LOG_DIR}/${sid}.metaphlan.log"

    if [[ ${FORCE} -eq 1 || ! -s ${prof} ]]; then
        echo "[metaphlan 开始] ${sid}"
        # 双端输入以逗号连接; -t rel_ab_w_read_stats 输出含覆盖度与 reads 数统计
        metaphlan "${INPUT_DIR}/${sid}${SUFFIX1},${INPUT_DIR}/${sid}${SUFFIX2}" \
            --input_type fastq \
            --output_file "${prof}" \
            --nproc "${THREADS}" \
            --db_dir "${DB_DIR}" \
            --mapout "${map}" \
            -s "${sam}" \
            -t rel_ab_w_read_stats \
            > "${log}" 2>&1
        echo "[metaphlan 完成] ${sid}"
    else
        echo "[metaphlan 跳过] ${sid} 丰度谱已存在"
    fi
}
export -f run_metaphlan
# 导出子进程所需变量（GNU parallel 子进程只能看到已 export 的变量）
export INPUT_DIR PROF_DIR SAM_DIR MAP_DIR LOG_DIR THREADS DB_DIR SUFFIX1 SUFFIX2 FORCE

if command -v parallel >/dev/null 2>&1; then
    # --halt soon,fail=1: 任一任务失败即停止调度并返回非零退出码
    printf '%s\n' "${samples[@]}" | parallel -j "${JOBS}" --line-buffer --halt soon,fail=1 run_metaphlan
else
    echo "提示: 未检测到 GNU parallel，按串行方式处理"
    for sid in "${samples[@]}"; do run_metaphlan "${sid}"; done
fi

# ---------- 第 2 步: 合并所有样本丰度谱 ----------
echo "[合并] 生成合并丰度表 ..."
merge_metaphlan_tables.py "${PROF_DIR}"/*.txt > "${OUTPUT_DIR}/merged_abundance_table.txt"
echo "已生成: ${OUTPUT_DIR}/merged_abundance_table.txt"

# ---------- 第 3 步: SAM -> 共识标记（StrainPhlAn 输入） ----------
need_markers=()
for sid in "${samples[@]}"; do
    m="${MARKER_DIR}/${sid}.json.bz2"
    if [[ ${FORCE} -eq 1 || ! -s ${m} ]]; then
        s="${SAM_DIR}/${sid}.sam.bz2"
        [[ -s ${s} ]] && need_markers+=("${s}")
    fi
done
if [[ ${#need_markers[@]} -gt 0 ]]; then
    echo "[sample2markers] 为 ${#need_markers[@]} 个样本提取共识标记 ..."
    sample2markers.py -i "${need_markers[@]}" \
        -o "${MARKER_DIR}" -d "${DB_PKL}" -n "${THREADS}" \
        > "${LOG_DIR}/sample2markers.log" 2>&1
else
    echo "[sample2markers 跳过] 所有样本共识标记已存在"
fi

# ---------- 第 4 步: StrainPhlAn 菌株分析（可选，需 --print_clades 或 --clades 触发） ----------
if [[ ${PRINT_CLADES} -eq 0 && -z "${CLADES}" ]]; then
    echo "未指定 --print_clades 或 --clades，跳过 StrainPhlAn 菌株分析"
    echo "菌株注释完成。输出目录: ${OUTPUT_DIR}"
    echo "  profiles/、merged_abundance_table.txt、Sam/、Mapout/、consensus_markers/"
    exit 0
fi

# ---------- 解析分组（默认全部样本归为 All 组） ----------
declare -A GROUP_SAMPLES
if [[ -n "${GROUPS_FILE}" ]]; then
    [[ -f "${GROUPS_FILE}" ]] || { echo "错误: 分组文件不存在: ${GROUPS_FILE}"; exit 1; }
    while IFS=$'\t' read -r s g; do
        [[ -z "${s}" || "${s:0:1}" == "#" ]] && continue
        GROUP_SAMPLES["${g}"]="${GROUP_SAMPLES[$g]:-} ${s}"
    done < "${GROUPS_FILE}"
else
    GROUP_SAMPLES["All"]="${samples[*]}"
fi

# 按组名排序遍历（关联数组遍历顺序随机，排序保证输出确定性）
while IFS= read -r grp; do
    read -ra grp_samples <<< "${GROUP_SAMPLES[$grp]}"
    # 过滤出本组内有共识标记的样本
    grp_markers=()
    for sid in "${grp_samples[@]}"; do
        m="${MARKER_DIR}/${sid}.json.bz2"
        [[ -s ${m} ]] && grp_markers+=("${m}")
    done
    [[ ${#grp_markers[@]} -gt 0 ]] || { echo "警告: 组 ${grp} 无可用共识标记，跳过"; continue; }

    grp_out="${SP_DIR}/${grp}"
    mkdir -p "${grp_out}"

    # ---- 4a: 列出候选分支 ----
    if [[ ${PRINT_CLADES} -eq 1 ]]; then
        echo "[strainphlan 分支列表] 组: ${grp}（${#grp_markers[@]} 个样本）"
        strainphlan -d "${DB_PKL}" -s "${grp_markers[@]}" \
            -o "${grp_out}" -n "${THREADS}" --print_clades_only \
            2>&1 | tee "${grp_out}/print_clades_only.log"
    fi

    # ---- 4b: 对指定分支构建菌株树 ----
    if [[ -n "${CLADES}" ]]; then
        read -ra clade_arr <<< "${CLADES}"
        for clade in "${clade_arr[@]}"; do
            tree="${grp_out}/${clade}/RAxML_bestTree.${clade}.StrainPhlAn4.tre"
            if [[ ${FORCE} -eq 0 && -s ${tree} ]]; then
                echo "[strainphlan 跳过] ${grp}/${clade} 菌株树已存在"
                continue
            fi
            echo "[strainphlan 建树] 组: ${grp} 分支: ${clade}"
            sp_args=()
            [[ -n "${REFERENCE}" ]] && sp_args+=(--references "${REFERENCE}")
            [[ -n "${PHYLOPHLAN_MODE}" ]] && sp_args+=(--phylophlan_mode "${PHYLOPHLAN_MODE}")
            strainphlan -d "${DB_PKL}" -s "${grp_markers[@]}" \
                -c "${clade}" -o "${grp_out}" -n "${THREADS}" \
                "${sp_args[@]}" \
                2>&1 | tee "${grp_out}/${clade}.strainphlan.log"
        done
    fi
done < <(printf '%s\n' "${!GROUP_SAMPLES[@]}" | sort)

echo ""
echo "菌株注释完成。输出目录: ${OUTPUT_DIR}"
echo "  profiles/、merged_abundance_table.txt    MetaPhlAn 丰度结果"
echo "  consensus_markers/                       每样本共识标记"
echo "  strainphlan/{组}/print_clades_only.log   候选分支列表"
echo "  strainphlan/{组}/{分支}/RAxML_bestTree.*.tre   菌株系统发育树"
