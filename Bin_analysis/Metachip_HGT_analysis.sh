#!/bin/bash
# ============================================================
# Metachip_HGT_analysis.sh — 高质量 MAGs HGT 检测通用脚本（MetaCHIP）
# （HQ MAG 筛选 → 门/纲/目/科/属/种水平 + 自定义组间 HGT 检测 PI → BP）
#
# 目的    : 对高质量细菌 MAGs 进行水平基因转移（HGT）检测：
#           各分类层级组间 + 可选自定义分组（如栖息地）组间
# 流程    :
#   1. HQ 筛选（可选）: 按 Domain/完整度/污染度过滤质量表得到 HQ MAG 列表
#      （项目标准: d__Bacteria, 完整度 ≥90%, 污染度 ≤5%, 159 个 HQ MAGs），
#      或直接用 --hq_list 提供列表；将 HQ MAG fasta 拷贝至 HQ_MAGs/
#   2. 元数据过滤（可选）: annotation.txt（genome⇥GTDB）与 customized_grouping.txt
#      （habitat,genome）按 HQ 列表过滤，供 PI/BP 使用
#   3. PI → BP: 各分类层级（Prefix:rank，如 Phylum:p）+ 可选 Habitat 自定义组
#      BP 默认阈值: 一致性 ≥90%、覆盖度 ≥75%、比对长度 ≥200 bp、末端一致性 80%
# 输入    : 基因组目录（去冗余 MAGs，如 dRep 的 dereplicated_genomes）
# 输出    : tax_HGT_result/{P}_HGT_*/     各层级 HGT 明细与组间矩阵
#           Habitat_HGT_result/Habitat_HGT_*/   栖息地组间结果
#           HQ_MAGs/、annotation.txt、customized_grouping.txt
# 依赖    : MetaCHIP v1.10.13（conda 环境: MetaCHIP）
#           外部依赖须在 PATH: blast、prodigal、HMMER(hmmsearch)、FastTree
#           （本服务器: export PATH=/disk/tools/ncbi-blast-2.10.1+/bin:/disk/tools:$PATH）
#
# 用法示例:
#   bash Metachip_HGT_analysis.sh -i /path/to/dereplicated_genomes \
#       -o /path/to/13_MetaCHIP \
#       --quality /path/to/genome_quality.tsv \
#       --taxonomy /path/to/annotation.txt \
#       --grouping /path/to/customized_grouping.txt -t 36
# ============================================================
set -euo pipefail

# ---------- 默认运行参数 ----------
INPUT_DIR=""                  # 基因组目录（必需）
OUTPUT_DIR="./13_MetaCHIP"
HQ_LIST=""                    # 可选: HQ MAG ID 列表（一行一个；提供则跳过质量筛选）
QUALITY=""                    # 可选: 质量表（TSV: ID<Tab>Domain<Tab>completeness<Tab>contamination）
MIN_COMPLETENESS=90           # HQ 筛选: 完整度阈值 %
MAX_CONTAMINATION=5           # HQ 筛选: 污染度阈值 %
DOMAIN="d__Bacteria"          # HQ 筛选: 域
TAXONOMY=""                   # 可选: genome⇥GTDB 分类文件（TSV）
GROUPING=""                   # 可选: habitat,genome 分组文件（CSV；提供则额外跑 Habitat 组间）
LEVELS="Phylum:p Class:c Order:o Family:f Genus:g Species:s"   # 分类层级 前缀:rank
EXT="fa"                      # 基因组文件扩展名
THREADS=36                    # MetaCHIP 线程数
IP=90                         # BP: 一致性阈值 %
COV=75                        # BP: 覆盖度阈值 %
AL=200                        # BP: 比对长度阈值 bp
EI=80                         # BP: 末端一致性阈值 %
FORCE=0                       # 1 = 强制重跑；0 = 跳过已完成层级（断点续跑）
# --------------------------------

usage() {
    cat <<EOF
用法: bash Metachip_HGT_analysis.sh -i <基因组目录> [选项]

必需参数:
  -i, --input     <dir>   基因组目录（如 dRep 的 dereplicated_genomes）

HQ 筛选（--hq_list 与 --quality 二选一，均不提供则使用全部基因组）:
      --hq_list   <file>  HQ MAG ID 列表（一行一个）
      --quality   <file>  质量表（TSV: ID<Tab>Domain<Tab>completeness<Tab>contamination）
      --min_completeness <int>  完整度阈值 %（默认: 90）
      --max_contamination <int> 污染度阈值 %（默认: 5）
      --domain    <str>   域（默认: d__Bacteria）

可选参数:
  -o, --output    <dir>   输出根目录（默认: ./13_MetaCHIP）
      --taxonomy  <file>  genome⇥GTDB 分类（TSV，将按 HQ 列表过滤为 annotation.txt）
      --grouping  <file>  habitat,genome 分组（CSV，将过滤并额外跑 Habitat 组间）
      --levels    <str>   分类层级 "前缀:rank" 空格分隔
                          （默认: "Phylum:p Class:c Order:o Family:f Genus:g Species:s"）
      --ext       <str>   基因组文件扩展名（默认: fa）
  -t, --threads   <int>   线程数（默认: 36）
      --ip <int> --cov <int> --al <int> --ei <int>   BP 阈值（默认: 90/75/200/80）
  -f, --force             强制重跑（默认跳过已完成层级）
  -h, --help              显示本帮助信息
EOF
}

# ---------- 解析命令行参数 ----------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)          INPUT_DIR="$2";          shift 2 ;;
        -o|--output)         OUTPUT_DIR="$2";         shift 2 ;;
        --hq_list)           HQ_LIST="$2";            shift 2 ;;
        --quality)           QUALITY="$2";            shift 2 ;;
        --min_completeness)  MIN_COMPLETENESS="$2";   shift 2 ;;
        --max_contamination) MAX_CONTAMINATION="$2";  shift 2 ;;
        --domain)            DOMAIN="$2";             shift 2 ;;
        --taxonomy)          TAXONOMY="$2";           shift 2 ;;
        --grouping)          GROUPING="$2";           shift 2 ;;
        --levels)            LEVELS="$2";             shift 2 ;;
        --ext)               EXT="$2";                shift 2 ;;
        -t|--threads)        THREADS="$2";            shift 2 ;;
        --ip)                IP="$2";                 shift 2 ;;
        --cov)               COV="$2";                shift 2 ;;
        --al)                AL="$2";                 shift 2 ;;
        --ei)                EI="$2";                 shift 2 ;;
        -f|--force)          FORCE=1;                 shift 1 ;;
        -h|--help)           usage; exit 0 ;;
        *) echo "错误: 未知参数 $1"; usage; exit 1 ;;
    esac
done

# ---------- 运行前检查 ----------
[[ -n "${INPUT_DIR}" ]] || { echo "错误: 必须指定输入目录 -i"; usage; exit 1; }
[[ -d "${INPUT_DIR}" ]] || { echo "错误: 输入目录不存在: ${INPUT_DIR}"; exit 1; }
command -v MetaCHIP >/dev/null 2>&1 || { echo "错误: 未找到 MetaCHIP（本服务器: conda activate MetaCHIP）"; exit 1; }
for dep in blastp prodigal hmmsearch FastTree; do
    command -v "${dep}" >/dev/null 2>&1 || {
        echo "错误: 未找到 ${dep}。MetaCHIP 外部依赖须在 PATH 上"
        echo "      （本服务器: export PATH=/disk/tools/ncbi-blast-2.10.1+/bin:/disk/tools:\$PATH）"
        exit 1
    }
done

# 转为绝对路径
INPUT_DIR=$(cd "${INPUT_DIR}" && pwd)

mkdir -p "${OUTPUT_DIR}"
OUTPUT_DIR=$(cd "${OUTPUT_DIR}" && pwd)

# ---------- 第 1 步: HQ MAG 筛选与拷贝 ----------
HQ_MAG_DIR="${OUTPUT_DIR}/HQ_MAGs"
mkdir -p "${HQ_MAG_DIR}"

if [[ -n "${HQ_LIST}" ]]; then
    [[ -f "${HQ_LIST}" ]] || { echo "错误: --hq_list 文件不存在: ${HQ_LIST}"; exit 1; }
    cp "${HQ_LIST}" "${OUTPUT_DIR}/HQ_MAGs.list"
elif [[ -n "${QUALITY}" ]]; then
    [[ -f "${QUALITY}" ]] || { echo "错误: --quality 文件不存在: ${QUALITY}"; exit 1; }
    # 质量表筛选: ID/域/完整度/污染度（表头含 ID、Domain、completeness、contamination）
    awk -F'\t' -v dom="${DOMAIN}" -v mc="${MIN_COMPLETENESS}" -v mx="${MAX_CONTAMINATION}" '
        NR==1 { for (i=1; i<=NF; i++) col[$i]=i; next }
        { id=$col["ID"]; dm=$col["Domain"]; cp=$col["completeness"]; ct=$col["contamination"] }
        dm==dom && cp+0>=mc && ct+0<=mx { print id }
    ' "${QUALITY}" > "${OUTPUT_DIR}/HQ_MAGs.list"
else
    echo "警告: 未提供 --hq_list/--quality，使用输入目录全部基因组"
    ls "${INPUT_DIR}"/*."${EXT}" | xargs -n1 basename | sed "s/\.${EXT}$//" > "${OUTPUT_DIR}/HQ_MAGs.list"
fi

n_hq=0
while IFS= read -r id; do
    [[ -z "${id}" || "${id:0:1}" == "#" ]] && continue
    [[ -f "${INPUT_DIR}/${id}.${EXT}" ]] || { echo "警告: 基因组不存在: ${INPUT_DIR}/${id}.${EXT}"; continue; }
    cp "${INPUT_DIR}/${id}.${EXT}" "${HQ_MAG_DIR}/"
    n_hq=$((n_hq + 1))
done < "${OUTPUT_DIR}/HQ_MAGs.list"
[[ ${n_hq} -gt 0 ]] || { echo "错误: 无 HQ MAGs"; exit 1; }
echo "HQ MAGs: ${n_hq} 个 -> ${HQ_MAG_DIR}/"

# ---------- 第 2 步: 元数据过滤（按 HQ 列表） ----------
if [[ -n "${TAXONOMY}" ]]; then
    [[ -f "${TAXONOMY}" ]] || { echo "错误: --taxonomy 文件不存在: ${TAXONOMY}"; exit 1; }
    awk -F'\t' 'NR==FNR{ids[$1]=1;next} FNR==1||($1 in ids)' \
        "${OUTPUT_DIR}/HQ_MAGs.list" "${TAXONOMY}" > "${OUTPUT_DIR}/annotation.txt"
fi
if [[ -n "${GROUPING}" ]]; then
    [[ -f "${GROUPING}" ]] || { echo "错误: --grouping 文件不存在: ${GROUPING}"; exit 1; }
    awk -F',' 'NR==FNR{ids[$1]=1;next} ($2 in ids)' \
        "${OUTPUT_DIR}/HQ_MAGs.list" "${GROUPING}" > "${OUTPUT_DIR}/customized_grouping.txt"
fi

# ---------- 第 3 步: PI -> BP（在输出目录内运行，MetaCHIP 工作目录就地生成） ----------
run_hgt() {
    # $1 = 前缀；$2 = 结果 glob 模式；$3+ = MetaCHIP PI/BP 附加参数
    local prefix="$1"; local glob_pat="$2"; shift 2
    local extra=("$@")

    local res_dir
    res_dir=$(compgen -G "${glob_pat}" | head -1 || true)
    if [[ ${FORCE} -eq 0 && -n "${res_dir}" ]] \
       && ls "${res_dir}"/*_detected_HGTs.txt >/dev/null 2>&1; then
        echo "[跳过] ${prefix} HGT 结果已存在: ${res_dir}"
        return 0
    fi

    echo "[PI] ${prefix}"
    MetaCHIP PI -p "${prefix}" -t "${THREADS}" -i "${HQ_MAG_DIR}" -x "${EXT}" \
        "${extra[@]}" > "${OUTPUT_DIR}/${prefix}_PI.log" 2>&1

    echo "[BP] ${prefix}"
    MetaCHIP BP -p "${prefix}" -t "${THREADS}" "${extra[@]}" \
        -ip "${IP}" -cov "${COV}" -al "${AL}" -ei "${EI}" \
        > "${OUTPUT_DIR}/${prefix}_BP.log" 2>&1

    # 注意: MetaCHIP 报错时常以退出码 0 结束，须以结果目录实际生成为成功判据
    res_dir=$(compgen -G "${glob_pat}" | head -1 || true)
    if [[ -n "${res_dir}" ]] && ls "${res_dir}"/*_detected_HGTs.txt >/dev/null 2>&1; then
        echo "[完成] ${prefix} -> ${res_dir}"
    else
        echo "[失败] ${prefix}: 结果目录未生成（详见 ${prefix}_BP.log）"
        return 1
    fi
}
export -f run_hgt
export OUTPUT_DIR HQ_MAG_DIR EXT THREADS IP COV AL EI FORCE

(
    cd "${OUTPUT_DIR}"

    # 分类层级（如 Phylum:p）
    read -ra level_arr <<< "${LEVELS}"
    for lv in "${level_arr[@]}"; do
        P="${lv%%:*}"; r="${lv#*:}"
        tax_args=()
        [[ -f "${OUTPUT_DIR}/annotation.txt" ]] && tax_args=(-taxon "${OUTPUT_DIR}/annotation.txt")
        run_hgt "${P}" "${OUTPUT_DIR}/tax_HGT_result/${P}_HGT_*/*" -r "${r}" "${tax_args[@]}" || true
    done

    # 自定义组间（如 Habitat）
    if [[ -n "${GROUPING}" ]]; then
        run_hgt "Habitat" "${OUTPUT_DIR}/Habitat_HGT_result/Habitat_HGT_*/*" \
            -g "${OUTPUT_DIR}/customized_grouping.txt" || true
    fi
)

echo ""
echo "MetaCHIP HGT 检测完成。输出目录: ${OUTPUT_DIR}"
echo "  HQ_MAGs/                                     高质量 MAGs"
echo "  tax_HGT_result/{P}_HGT_ip${IP}_al${AL}bp_c${COV}_ei${EI}_f10kbp_*/   各层级 HGT 明细与组间矩阵"
[[ -n "${GROUPING}" ]] && echo "  Habitat_HGT_result/Habitat_HGT_*/             栖息地组间结果"
