#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =============================================================================
# Antibiotic_BC_betweenGroups.R — 抗生素组间 Bray-Curtis 距离计算与柱状图绘制（通用）
#
# 目的: 基于抗生素亚型相对丰度表计算样本间 Bray-Curtis（BC）距离，
#       总体（ANOSIM + PERMANOVA）与两两（pairwise PERMANOVA + FDR）差异检验，
#       并绘制组间平均 BC 距离柱状图（误差线 + 显著性标记）
# 流程: 抗生素×样本表 -> 转置/样本匹配 -> decostand("total") 行标准化
#       -> vegdist(bray) -> 总体检验 -> 两两检验 -> 组间均值±SE 柱状图
# 输入:
#   abundance 表（TSV）: 行 = 抗生素亚型，列 = 样本（首列为亚型名）
#   metadata（TSV）: 样本列 + 分组列
# 输出:
#   {prefix}_distance_matrix.tsv             BC 距离矩阵
#   {prefix}_pairwise_distances.tsv          样本对距离长表（含分组信息）
#   {prefix}_overall_test.csv                ANOSIM + PERMANOVA 总体检验
#   {prefix}_pairwise_test_FDR.csv           两两 PERMANOVA + BH-FDR 校正
#   {prefix}_betweenGroups.pdf / .png        组间平均 BC 距离柱状图
# 环境: R（conda Rsoftware），vegan（dplyr/ggplot2 可选）
#
# 用法:
#   Rscript Antibiotic_BC_betweenGroups.R \
#       --abundance subtype.txt --metadata metadata.txt \
#       --group_col group --output_prefix BC \
#       --category_file comparison_categories.csv
#
# 可选 --category_file（CSV: Group1,Group2,Category，用于柱状图按对比类型着色；
# 不提供则全部同色，按平均距离降序排列）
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
abundance_file <- get_arg("--abundance", required = TRUE)
metadata_file  <- get_arg("--metadata", required = TRUE)
group_col      <- get_arg("--group_col", "group")
sample_col     <- get_arg("--sample_col", "Sample")
output_prefix  <- get_arg("--output_prefix", "BC")
category_file  <- get_arg("--category_file", "")
permutations_n <- as.integer(get_arg("--permutations", "999"))
seed_n         <- as.integer(get_arg("--seed", "123"))
bar_color      <- get_arg("--bar_color", "#4DAF4A")   # 无分类文件时的柱色
img_width      <- as.numeric(get_arg("--width", "11"))
img_height     <- as.numeric(get_arg("--height", "7"))
img_dpi        <- as.integer(get_arg("--dpi", "300"))
no_pdf         <- "--no_pdf" %in% argv
for (f in c(abundance_file, metadata_file))
  if (!file.exists(f)) stop(sprintf("输入文件不存在: %s", f))

suppressMessages({ library(vegan); library(dplyr); library(ggplot2) })

# ---- 1. 数据读取与预处理（行=抗生素 → 转置为 样本×抗生素） ----
ab_raw <- read.delim(abundance_file, check.names = FALSE, stringsAsFactors = FALSE)
ab_t <- as.data.frame(t(ab_raw[, -1, drop = FALSE]))
colnames(ab_t) <- ab_raw[, 1]
rownames(ab_t) <- colnames(ab_raw)[-1]

meta <- read.delim(metadata_file, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(sample_col %in% names(meta), group_col %in% names(meta))

common <- intersect(rownames(ab_t), meta[[sample_col]])
if (!length(common)) stop("abundance 与 metadata 无共同样本")
ab_clean <- ab_t[common, , drop = FALSE]
meta_clean <- meta[match(common, meta[[sample_col]]), , drop = FALSE]
meta_clean$Group <- factor(meta_clean[[group_col]])

# 行标准化：样本内各亚型占比和为 1
ab_std <- decostand(ab_clean, method = "total")

cat("=== 数据预处理完成 ===\n")
cat("样本数:", nrow(ab_std), "| 抗生素亚型数:", ncol(ab_std), "\n")
print(table(meta_clean$Group))

# ---- 2. Bray-Curtis 距离矩阵 ----
set.seed(seed_n)
bray_dist <- vegdist(ab_std, method = "bray")

# 距离矩阵输出
dist_mat <- as.matrix(bray_dist)
write.table(data.frame(Sample = rownames(dist_mat), dist_mat, check.names = FALSE),
            paste0(output_prefix, "_distance_matrix.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# 样本对距离长表（含分组信息，供下游复用）
pairs_idx <- t(combn(rownames(dist_mat), 2))
pair_long <- data.frame(
  Sample1 = pairs_idx[, 1], Sample2 = pairs_idx[, 2],
  Distance = dist_mat[pairs_idx],
  stringsAsFactors = FALSE)
pair_long$Group1 <- meta_clean$Group[match(pair_long$Sample1, common)]
pair_long$Group2 <- meta_clean$Group[match(pair_long$Sample2, common)]
pair_long <- pair_long[!is.na(pair_long$Group1) & !is.na(pair_long$Group2), ]
write.table(pair_long, paste0(output_prefix, "_pairwise_distances.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ---- 3. 总体差异检验（ANOSIM + PERMANOVA） ----
anosim_res <- anosim(bray_dist, meta_clean$Group, permutations = permutations_n)
# dist 对象直接作公式左项，分组列取自 data 参数
perm_res <- adonis2(bray_dist ~ Group,
                    data = data.frame(Group = meta_clean$Group),
                    permutations = permutations_n)

overall_tab <- data.frame(
  Test = c("ANOSIM", "PERMANOVA"),
  Statistic = c(anosim_res$statistic, perm_res$F[1]),
  R2 = c(NA_real_, perm_res$R2[1]),
  p_value = c(anosim_res$signif, perm_res$`Pr(>F)`[1]),
  stringsAsFactors = FALSE)
write.csv(overall_tab, paste0(output_prefix, "_overall_test.csv"), row.names = FALSE)
cat("\n=== 总体检验 ===\n"); print(overall_tab)

# ---- 4. 两两 PERMANOVA + BH-FDR 校正 ----
grp_levels <- levels(meta_clean$Group)
pw_combos <- combn(grp_levels, 2, simplify = FALSE)
pw_rows <- list()
for (pair in pw_combos) {
  idx <- meta_clean$Group %in% pair
  sub_meta <- meta_clean[idx, , drop = FALSE]
  sub_dist <- as.dist(as.matrix(bray_dist)[idx, idx])
  res <- adonis2(sub_dist ~ Group, data = sub_meta, permutations = permutations_n)
  pw_rows[[length(pw_rows) + 1L]] <- data.frame(
    Comparison = paste(pair[1], "vs", pair[2]),
    R2 = res$R2[1], p_value = res$`Pr(>F)`[1],
    stringsAsFactors = FALSE)
}
pw_tab <- do.call(rbind, pw_rows)
pw_tab$p_adj_FDR <- p.adjust(pw_tab$p_value, method = "BH")
pw_tab$Significance <- ifelse(pw_tab$p_adj_FDR < 0.001, "***",
                       ifelse(pw_tab$p_adj_FDR < 0.01, "**",
                       ifelse(pw_tab$p_adj_FDR < 0.05, "*", "ns")))
pw_tab$R2 <- round(pw_tab$R2, 4)
pw_tab$p_value <- round(pw_tab$p_value, 4)
pw_tab$p_adj_FDR <- round(pw_tab$p_adj_FDR, 4)
write.csv(pw_tab, paste0(output_prefix, "_pairwise_test_FDR.csv"), row.names = FALSE)
cat("\n=== 两两检验（FDR 校正后） ===\n"); print(pw_tab)

# ---- 5. 组间平均 BC 距离 + 标准误 ----
grp_stats <- pair_long %>%
  dplyr::group_by(Group1, Group2) %>%
  dplyr::summarise(Mean = mean(Distance), SE = sd(Distance) / sqrt(dplyr::n()),
                   .groups = "drop") %>%
  dplyr::mutate(Comparison = paste(Group1, "vs", Group2)) %>%
  dplyr::left_join(pw_tab[, c("Comparison", "Significance", "p_adj_FDR")],
                   by = "Comparison")

# 可选: 对比类型分类着色（CSV: Group1,Group2,Category）
cat_of <- function(a, b) {
  for (i in seq_len(nrow(cat_tab))) {
    if ((cat_tab[i, 1] == a && cat_tab[i, 2] == b) ||
        (cat_tab[i, 1] == b && cat_tab[i, 2] == a))
      return(cat_tab[i, 3])
  }
  return(NA_character_)
}
if (nzchar(category_file)) {
  if (!file.exists(category_file)) stop(sprintf("分类文件不存在: %s", category_file))
  cat_tab <- read.csv(category_file, stringsAsFactors = FALSE)
  grp_stats$Category <- mapply(cat_of, as.character(grp_stats$Group1),
                               as.character(grp_stats$Group2))
  grp_stats <- grp_stats %>%
    dplyr::arrange(Category, dplyr::desc(Mean))
} else {
  grp_stats$Category <- ""
  grp_stats <- grp_stats %>% dplyr::arrange(dplyr::desc(Mean))
}
grp_stats$Comparison <- factor(grp_stats$Comparison,
                               levels = unique(grp_stats$Comparison))
grp_stats$Sig_Pos <- grp_stats$Mean + grp_stats$SE + 0.02   # 显著性标记位置

# ---- 6. 柱状图 ----
if (nzchar(category_file)) {
  cats <- unique(grp_stats$Category)
  pal <- suppressWarnings(RColorBrewer::brewer.pal(max(3, length(cats)), "Set1"))[seq_along(cats)]
  names(pal) <- cats
  fill_aes <- aes(fill = Category)
  fill_scale <- scale_fill_manual(values = pal, name = "Comparison Category")
} else {
  fill_aes <- aes(fill = Category)
  # 注意: c("" = x) 会触发 R 解析错误 "zero-length variable name"，须用 setNames
  fill_scale <- scale_fill_manual(values = setNames(bar_color, ""), guide = "none")
}

p <- ggplot(grp_stats, aes(x = Comparison, y = Mean)) +
  geom_bar(stat = "identity", width = 0.6, color = "black", alpha = 0.8,
           mapping = fill_aes) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE),
                width = 0.1, size = 0.8, color = "black") +
  geom_text(aes(y = Sig_Pos, label = Significance),
            size = 5, color = "black", fontface = "bold") +
  fill_scale +
  labs(x = "Pairwise Group Comparison",
       y = "Mean Bray-Curtis Distance (\u00b1 SE)",
       title = "Pairwise Beta Diversity (Bray-Curtis) Between Sample Groups",
       subtitle = "Distance Range: 0 (Identical) ~ 1 (Completely Different)") +
  ylim(0, max(grp_stats$Sig_Pos, na.rm = TRUE) * 1.1) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold", margin = margin(b = 15)),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    legend.position = "top",
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    panel.grid = element_blank(),
    plot.margin = margin(t = 5, r = 10, b = 20, l = 5, unit = "mm")
  )

ggsave(paste0(output_prefix, "_betweenGroups.png"), p,
       width = img_width, height = img_height, dpi = img_dpi, bg = "white")
if (!no_pdf)
  ggsave(paste0(output_prefix, "_betweenGroups.pdf"), p,
         width = img_width, height = img_height)

cat("\n[输出] ", output_prefix, "_betweenGroups.png",
    if (!no_pdf) " / .pdf", "\n", sep = "")
