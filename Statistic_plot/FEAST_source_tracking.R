#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =============================================================================
# FEAST_source_tracking.R — ARG/VFG/Bacteria 溯源分析（通用）
#
# 目的: 用 FEAST（Fast Expectation-maximization microbial source tracking）
#       估计每个 sink 样本中各类源（source）的贡献比例；
#       对 ARG 亚型 / VFG 基因 / 细菌物种三个面板分别运行本脚本
# 流程: 计数矩阵（特征×样本, 整数）转置为 样本×特征
#       -> FEAST(C, metadata, different_sources_flag=0, EM 1000 次)
#       -> 修复 FEAST 输出表头错位 -> 按 Env 聚合源归因
#       -> 逐 sink 归因表 + 按 sink Env 的分组均值±SD 汇总
# 输入:
#   counts 表（TSV）: 行 = 特征（ARG 亚型/VFG 基因/物种），列 = 样本，整数计数
#   metadata（TSV）: SampleID<Tab>Env<Tab>SourceSink<Tab>id
#                    （Env = 分组标签；SourceSink = Source/Sink；id = 样本唯一编号）
# 输出（在 output_dir 下）:
#   {outfile}_source_contributions_matrix.txt   原始贡献矩阵（表头已修复）
#   {outfile}_attribution_per_sink.txt          逐 sink: 各源 Env 归因 + Unknown
#   {outfile}_group_summary.txt                 sink Env × 源 Env 均值±SD（%）
# 依赖: R + FEAST（devtools::install_github("cozygene/FEAST")）
#       dplyr/tidyr/tibble/stringr
#       本服务器 R 库: /disk/long1996/R/x86_64-pc-linux-gnu-library
#
# 用法示例:
#   Rscript FEAST_source_tracking.R --counts subtype_counts.txt --metadata metadata.txt \
#       --output_dir ./FEAST_out --outfile FEAST
# =============================================================================

# ---------- 命令行参数解析 ----------
argv <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL, required = FALSE) {
  i <- which(argv == name)
  if (length(i) == 0) {
    if (required) stop(sprintf("缺少必需参数 %s", name), call. = FALSE)
    return(default)
  }
  return(argv[i[1] + 1])
}
counts_file  <- get_arg("--counts", required = TRUE)
metadata_file <- get_arg("--metadata", required = TRUE)
output_dir   <- get_arg("--output_dir", required = TRUE)
outfile      <- get_arg("--outfile", "FEAST")
em_iter      <- as.integer(get_arg("--em_iterations", "1000"))
for (f in c(counts_file, metadata_file))
  if (!file.exists(f)) stop(sprintf("输入文件不存在: %s", f))
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

suppressPackageStartupMessages({
  library(FEAST)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
})

# ---- 1. 读入数据 ----
metadata <- Load_metadata(metadata_path = metadata_file)
# 注意: 特征名可能含撇号等特殊字符, 读表须 quote=""
raw <- read.table(counts_file, header = TRUE, check.names = FALSE,
                  sep = "\t", row.names = 1, quote = "", comment.char = "")
otus <- t(as.matrix(raw))   # 行 = 样本, 列 = 特征
cat("输入:", nrow(otus), "样本 ×", ncol(otus), "特征; 抽平深度:",
    min(rowSums(otus)), "reads\n")

# ---- 2. FEAST 溯源 ----
FEAST(C = otus, metadata = metadata, different_sources_flag = 0,
      dir_path = output_dir, outfile = outfile, EM_iterations = em_iter)

# ---- 3. 修复输出表头错位（FEAST 输出首行左移，补行名列空字段） ----
raw_out <- file.path(output_dir, paste0(outfile, "_source_contributions_matrix.txt"))
lines <- readLines(raw_out)
lines[1] <- paste0("\t", lines[1])
writeLines(lines, raw_out)

# ---- 4. 按 Env 聚合源归因 ----
res <- read.table(raw_out, header = TRUE, row.names = 1,
                  check.names = FALSE, sep = "\t")
src_cols <- setdiff(colnames(res), "Unknown")
# 源列名格式: {样本}_{Env}
env_of <- str_remove(str_extract(src_cols, "_(.+)$"), "^_")
agg <- as.data.frame(sapply(split(src_cols, env_of),
                            function(cc) rowSums(res[, cc, drop = FALSE])))
agg$Unknown <- res$Unknown

# 逐 sink 归因表（附 sink 的 Env 标签）
# 样本 ID 兼容多种来源: 名为 SampleID 的列 > 非默认行名 > 第一列
if ("SampleID" %in% names(metadata)) {
  meta_ids <- as.character(metadata$SampleID)
} else if (!all(rownames(metadata) == as.character(seq_len(nrow(metadata))))) {
  meta_ids <- rownames(metadata)
} else {
  meta_ids <- as.character(metadata[[1]])
}
sink_env <- metadata$Env[match(rownames(agg), meta_ids)]
agg <- rownames_to_column(agg, "Sink") %>%
  mutate(SinkEnv = sink_env) %>%
  relocate(SinkEnv, .after = Sink)
write.table(agg %>% mutate(across(where(is.numeric), ~ signif(.x, 5))),
            file.path(output_dir, paste0(outfile, "_attribution_per_sink.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 5. 分组汇总: sink Env × 源 Env 均值 ± SD（%） ----
src_envs <- setdiff(names(agg), c("Sink", "SinkEnv"))
summ <- agg %>%
  group_by(SinkEnv) %>%
  summarise(n = n(),
            across(all_of(src_envs),
                   list(mean = ~ mean(.x) * 100, sd = ~ sd(.x) * 100),
                   .names = "{.col}_{.fn}"),
            .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))
write.table(summ, file.path(output_dir, paste0(outfile, "_group_summary.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n===== 分组均值归因 (%) =====\n")
print(as.data.frame(summ))
cat("\n完成! 输出在", output_dir, "\n")
