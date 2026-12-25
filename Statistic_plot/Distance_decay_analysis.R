#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =============================================================================
# Distance_decay_analysis.R — ARG/VFG/Bacteria 距离衰减模式分析（通用）
#
# 目的: 分析源（如蝙蝠粪便）影响下，下游样本（按距离分组）中
#       ARG / VFG / Bacteria 群落随距离的衰减模式：
#       总丰度衰减、与源群落相似性衰减、Mantel/PERMANOVA 群落差异、
#       PCoA 排序、alpha 多样性、特征水平距离相关筛选
# 输入:
#   abundance 表（TSV）: 行 = 特征（ARG 亚型/VFG 基因/物种），列 = 样本
#   metadata（TSV）: Sample<Tab>Group
#   距离映射: --distance_map "源组=0,0米组=0,10米组=10,30米组=30"
#            （逗号分隔 组名=距离；源组距离设为 0）
# 输出（output_dir/results/）:
#   Fig1-4_{panel}_*.pdf                        四组图（丰度/相似性衰减/PCoA/alpha）
#   {panel}_distance_decay_stats.txt            全部统计结果汇总
#   {panel}_feature_distance_correlation.txt    特征水平距离相关表
# 关键方法: 相似性 = 1 - Bray-Curtis(相对丰度); Mantel/置换检验 9999 次; FDR=BH
# 环境: R（conda Rsoftware），vegan + ggplot2 + dplyr
#
# 用法示例:
#   Rscript Distance_decay_analysis.R \
#       --abundance subtype.txt --metadata metadata.txt \
#       --output_dir ./DD --panel ARG \
#       --source_group Bat \
#       --distance_map "Bat=0,UnderAir=0,NearAir=10,FarAir=30" \
#       --abundance_label "Total ARG abundance (copies/cell)"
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
output_dir     <- get_arg("--output_dir", required = TRUE)
panel          <- get_arg("--panel", "ARG")            # 面板名: ARG/VFG/Bacteria
source_group   <- get_arg("--source_group", "Bat")     # 源组名
distmap_arg    <- get_arg("--distance_map", required = TRUE)  # "组名=距离,..."
abund_label    <- get_arg("--abundance_label", paste0("Total ", panel, " abundance"))
group_order    <- get_arg("--group_order", "")         # 可选: 展示顺序（空格分隔）
perm_n         <- as.integer(get_arg("--permutations", "9999"))
seed_n         <- as.integer(get_arg("--seed", "20261108"))
for (f in c(abundance_file, metadata_file))
  if (!file.exists(f)) stop(sprintf("输入文件不存在: %s", f))
res_dir <- file.path(output_dir, "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

suppressMessages({
  library(vegan)
  library(ggplot2)
  library(dplyr)
})

# ---------- 0. 读取数据与准备 ----------
abund <- read.table(abundance_file, header = TRUE, row.names = 1,
                    sep = "\t", check.names = FALSE)
meta  <- read.table(metadata_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
stopifnot(all(meta$Sample %in% colnames(abund)))
abund <- abund[, meta$Sample]

# 距离映射解析: "组名=距离" -> 命名向量
dm <- strsplit(distmap_arg, ",")[[1]]
dist_map <- setNames(as.numeric(sub("^.*=", "", dm)), sub("=.*$", "", dm))
missing_grp <- setdiff(unique(meta$Group), names(dist_map))
if (length(missing_grp) > 0)
  stop(sprintf("--distance_map 缺少分组: %s", paste(missing_grp, collapse = ", ")))
meta$dist_m <- dist_map[meta$Group]

# 展示顺序: --group_order 指定，否则 源组 + 距离升序
if (nzchar(group_order)) {
  grp_levels <- strsplit(group_order, "[[:space:]]+")[[1]]
} else {
  grp_levels <- c(source_group, names(sort(dist_map[names(dist_map) != source_group])))
}
meta$Group <- factor(meta$Group, levels = grp_levels)

is_source <- meta$Group == source_group
rel <- sweep(abund, 2, colSums(abund), "/")   # 相对丰度，用于群落相似性计算

# 总丰度 = 各特征之和（单位随输入而定，如 copies/cell）
meta$total <- colSums(abund)
meta$richness <- specnumber(t(rel))
meta$shannon  <- diversity(t(rel), index = "shannon")

grad_meta <- meta[!is_source, ]               # 梯度样本（非源）

# 配色: 源灰色; 梯度样本按距离 viridis 渐变（base R hcl.colors，近->远）
dist_levels <- sort(unique(grad_meta$dist_m))
n_dist <- length(dist_levels)
grad_cols <- hcl.colors(max(n_dist, 3), "Viridis")
if (n_dist == 1) grad_cols <- grad_cols[2]    # 单距离组取中间色
names(grad_cols) <- as.character(dist_levels)
grad_groups <- grp_levels[grp_levels != source_group]
# 按组名命名（fill/colour 映射用组名）: 组名 -> 其距离等级对应的渐变色
col_group <- c(setNames("#8C8C8C", source_group),
               setNames(grad_cols[as.character(dist_map[grad_groups])], grad_groups))
lab_group <- setNames(ifelse(grp_levels == source_group, source_group,
                             paste0(dist_map[grp_levels], " m")), grp_levels)

# 简易字母标记函数: 基于成对检验 p 矩阵, 不显著(p>=0.05)的组共享字母
cld_letters <- function(pmat, alpha = 0.05) {
  g <- rownames(pmat)
  sets <- setNames(lapply(seq_along(g), function(i) i), g)
  for (i in seq_along(g)) for (j in seq_along(g)) {
    if (i < j && !is.na(pmat[g[i], g[j]]) && pmat[g[i], g[j]] >= alpha) {
      merged <- sort(unique(c(sets[[g[i]]], sets[[g[j]]])))
      for (k in seq_along(g)) if (any(sets[[g[k]]] %in% merged)) sets[[g[k]]] <- merged
    }
  }
  sapply(sets, function(s) paste(LETTERS[s], collapse = ""))
}
make_letters <- function(y, grp) {
  grp <- factor(grp)
  lv <- levels(grp)
  pw <- suppressWarnings(pairwise.wilcox.test(y, grp, p.adjust.method = "BH"))
  full <- matrix(NA, length(lv), length(lv), dimnames = list(lv, lv))
  full[rownames(pw$p.value), colnames(pw$p.value)] <- pw$p.value
  full[colnames(pw$p.value), rownames(pw$p.value)] <- t(pw$p.value)
  diag(full) <- 1
  ord <- names(sort(tapply(y, grp, median), decreasing = TRUE))
  lets <- cld_letters(full[ord, ord, drop = FALSE])
  lets[as.character(grp)]
}

theme_pub <- theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = "black"),
        plot.title = element_text(size = 11, face = "bold", hjust = 0.5))

# ==============================================================================
# 1. 总丰度随距离的变化
# ==============================================================================
kw_total <- kruskal.test(total ~ Group, data = meta)
pw_total <- suppressWarnings(pairwise.wilcox.test(meta$total, meta$Group, p.adjust.method = "BH"))

lm_log <- lm(log10(total) ~ dist_m, data = grad_meta)
lm_log_s <- summary(lm_log)
sp_total <- suppressWarnings(cor.test(grad_meta$total, grad_meta$dist_m, method = "spearman"))
decay_pct_per_m <- (1 - 10^coef(lm_log)[2]) * 100   # 每米衰减百分比（指数模型）

lets_total <- make_letters(meta$total, meta$Group)
df_lets_total <- data.frame(Group = names(lets_total), lab = unname(lets_total),
                            y = 10^(log10(max(meta$total)) * 1.1))

p1 <- ggplot(meta, aes(Group, total, fill = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 2, shape = 21, colour = "black", alpha = 0.9) +
  geom_text(data = df_lets_total, aes(x = Group, y = y, label = lab), inherit.aes = FALSE) +
  scale_fill_manual(values = col_group) +
  scale_y_log10() +
  labs(x = NULL, y = abund_label,
       title = paste(panel, "abundance vs. distance from", source_group)) +
  annotate("text", x = 2.5, y = 10^(log10(max(meta$total)) * 1.28),
           label = sprintf("Kruskal-Wallis  p = %.4g", kw_total$p.value), size = 3) +
  theme_pub + theme(legend.position = "none")
ggsave(file.path(res_dir, sprintf("Fig1_%s_abundance_by_distance.pdf", panel)),
       p1, width = 4.8, height = 3.8)

# ==============================================================================
# 2. 梯度群落与源群落的相似性距离衰减
# ==============================================================================
src_centroid <- rowMeans(rel[, is_source, drop = FALSE])   # 源群落质心
sim_src <- sapply(grad_meta$Sample, function(s) {
  1 - as.numeric(vegdist(rbind(src_centroid, rel[, s]), method = "bray")[1])
})
grad_meta$sim_src <- sim_src

lm_sim <- lm(sim_src ~ dist_m, data = grad_meta)
lm_sim_s <- summary(lm_sim)
sp_sim <- suppressWarnings(cor.test(sim_src, grad_meta$dist_m, method = "spearman"))
set.seed(seed_n)
perm_rho <- replicate(perm_n, cor(sim_src, sample(grad_meta$dist_m), method = "spearman"))
perm_p_sim <- (sum(perm_rho <= sp_sim$estimate) + 1) / (perm_n + 1)
nls_fit <- tryCatch(
  nls(sim_src ~ a * exp(-b * dist_m), data = grad_meta,
      start = list(a = mean(sim_src[grad_meta$dist_m == min(grad_meta$dist_m)]), b = 0.01)),
  error = function(e) NULL)

kw_sim <- kruskal.test(sim_src ~ Group, data = grad_meta)
pw_sim <- suppressWarnings(pairwise.wilcox.test(sim_src, grad_meta$Group, p.adjust.method = "BH"))
sim_summary <- grad_meta %>% group_by(Group) %>%
  summarise(n = n(), mean_sim = mean(sim_src), sd_sim = sd(sim_src), .groups = "drop")

p2 <- ggplot(grad_meta, aes(dist_m, sim_src)) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey30", fill = "grey75", linewidth = 0.8) +
  geom_jitter(aes(fill = factor(dist_m)), width = 1.5, size = 3, shape = 21, colour = "black") +
  stat_summary(fun.data = mean_se, geom = "pointrange", colour = "black",
               linewidth = 0.8, size = 0.7) +
  scale_fill_manual(values = grad_cols) +
  scale_x_continuous(breaks = dist_levels) +
  labs(x = paste("Distance from", source_group, "(m)"),
       y = paste("Bray-Curtis similarity to", source_group, panel, "community")) +
  annotate("text", x = mean(range(dist_levels)), y = max(sim_src) * 0.99, size = 3,
           label = sprintf("y = %.3f %s %.4f·x\nR² = %.3f   p = %.4g\nSpearman rho = %.3f\npermutation p = %.4g",
                           coef(lm_sim)[1],
                           ifelse(coef(lm_sim)[2] < 0, "-", "+"),
                           abs(coef(lm_sim)[2]),
                           lm_sim_s$r.squared, lm_sim_s$coefficients[2, 4],
                           sp_sim$estimate, perm_p_sim)) +
  theme_pub + theme(legend.position = "none")
ggsave(file.path(res_dir, sprintf("Fig2_%s_similarity_decay.pdf", panel)),
       p2, width = 4.8, height = 4.2)

# ==============================================================================
# 3. Mantel 检验: 群落相异度矩阵 × 地理距离矩阵
# ==============================================================================
bc_all <- vegdist(t(rel), method = "bray")
geo_all <- as.dist(outer(meta$dist_m, meta$dist_m, function(a, b) abs(a - b)))
set.seed(42)
mantel_all <- mantel(bc_all, geo_all, method = "spearman", permutations = perm_n)

bc_grad <- vegdist(t(rel[, !is_source]), method = "bray")
geo_grad <- as.dist(outer(grad_meta$dist_m, grad_meta$dist_m, function(a, b) abs(a - b)))
set.seed(42)
mantel_grad <- mantel(bc_grad, geo_grad, method = "spearman", permutations = perm_n)

# 梯度样本两两配对的相似性按距离等级汇总（经典衰减表）
geo_grad_m <- as.matrix(geo_grad)
sim_grad_m <- 1 - as.matrix(bc_grad)
pair_classes <- sort(unique(as.vector(geo_grad_m)))
pair_table <- do.call(rbind, lapply(pair_classes, function(d) {
  idx <- which(lower.tri(geo_grad_m) & geo_grad_m == d)
  data.frame(distance_m = d, n_pairs = length(idx),
             mean_sim = mean(sim_grad_m[idx]), sd_sim = sd(sim_grad_m[idx]))
}))

# ==============================================================================
# 4. PERMANOVA
# ==============================================================================
set.seed(42)
ado_all <- adonis2(t(rel) ~ Group, data = meta, permutations = perm_n, method = "bray")
set.seed(42)
ado_grad <- adonis2(t(rel[, !is_source]) ~ Group, data = grad_meta,
                    permutations = perm_n, method = "bray")

# ==============================================================================
# 5. PCoA 排序
# ==============================================================================
pcoa <- cmdscale(bc_all, k = 2, eig = TRUE)
pc <- as.data.frame(pcoa$points); colnames(pc) <- c("PC1", "PC2")
pc$Sample <- rownames(pc)
pc <- left_join(pc, meta, by = "Sample")
eig_pct <- pcoa$eig[1:2] / sum(abs(pcoa$eig)) * 100

p3 <- ggplot(pc, aes(PC1, PC2, colour = Group)) +
  geom_point(size = 2.5) +
  stat_ellipse(level = 0.95, linewidth = 0.8) +
  scale_colour_manual(values = col_group, labels = lab_group) +
  labs(x = sprintf("PCoA1 (%.1f%%)", eig_pct[1]),
       y = sprintf("PCoA2 (%.1f%%)", eig_pct[2]),
       colour = "Group", title = paste("Bray-Curtis PCoA of", panel, "profiles")) +
  theme_pub + theme(legend.position = "right")
ggsave(file.path(res_dir, sprintf("Fig3_%s_PCoA.pdf", panel)), p3, width = 5.2, height = 4)

# ==============================================================================
# 6. alpha 多样性随距离的变化
# ==============================================================================
kw_rich <- kruskal.test(richness ~ Group, data = meta)
kw_shan <- kruskal.test(shannon ~ Group, data = meta)
sp_rich <- suppressWarnings(cor.test(grad_meta$richness, grad_meta$dist_m, method = "spearman"))
sp_shan <- suppressWarnings(cor.test(grad_meta$shannon, grad_meta$dist_m, method = "spearman"))

lets_rich <- make_letters(meta$richness, meta$Group)
lets_shan <- make_letters(meta$shannon, meta$Group)
df_lets_rich <- data.frame(Group = names(lets_rich), lab = unname(lets_rich),
                           y = max(meta$richness) * 1.08)
df_lets_shan <- data.frame(Group = names(lets_shan), lab = unname(lets_shan),
                           y = max(meta$shannon) * 1.08)

x_labs <- setNames(ifelse(grp_levels == source_group, source_group,
                          paste0(dist_map[grp_levels], " m")), grp_levels)

p4a <- ggplot(meta, aes(Group, richness, fill = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 1.8, shape = 21, colour = "black") +
  geom_text(data = df_lets_rich, aes(x = Group, y = y, label = lab), inherit.aes = FALSE) +
  scale_fill_manual(values = col_group) +
  scale_x_discrete(labels = x_labs) +
  labs(x = NULL, y = paste(panel, "feature richness"),
       title = sprintf("Richness  (KW p = %.4g)", kw_rich$p.value)) +
  theme_pub + theme(legend.position = "none")

p4b <- ggplot(meta, aes(Group, shannon, fill = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 1.8, shape = 21, colour = "black") +
  geom_text(data = df_lets_shan, aes(x = Group, y = y, label = lab), inherit.aes = FALSE) +
  scale_fill_manual(values = col_group) +
  scale_x_discrete(labels = x_labs) +
  labs(x = NULL, y = "Shannon diversity",
       title = sprintf("Shannon  (KW p = %.4g)", kw_shan$p.value)) +
  theme_pub + theme(legend.position = "none")

ggsave(file.path(res_dir, sprintf("Fig4a_%s_richness_by_distance.pdf", panel)),
       p4a, width = 4.2, height = 3.6)
ggsave(file.path(res_dir, sprintf("Fig4b_%s_shannon_by_distance.pdf", panel)),
       p4b, width = 4.2, height = 3.6)

# ==============================================================================
# 7. 特征水平距离相关筛选（梯度样本）
# ==============================================================================
grad_rel <- rel[, !is_source]
dd <- grad_meta$dist_m
sub_cor <- t(apply(grad_rel, 1, function(x) {
  if (sd(x) == 0) return(c(rho = 0, p = 1))   # 全零特征跳过
  ct <- suppressWarnings(cor.test(x, dd, method = "spearman"))
  c(rho = as.numeric(ct$estimate), p = ct$p.value)
}))
sub_cor <- as.data.frame(sub_cor)
sub_cor$padj <- p.adjust(sub_cor$p, method = "BH")
for (dl in dist_levels)
  sub_cor[[paste0("mean_", dl, "m")]] <- rowMeans(grad_rel[, grad_meta$dist_m == dl])
sub_cor$direction <- ifelse(sub_cor$rho < 0, "decay", "increase")
sub_cor <- sub_cor[order(sub_cor$padj, -abs(sub_cor$rho)), ]
write.table(data.frame(feature = rownames(sub_cor), sub_cor, check.names = FALSE),
            file.path(res_dir, sprintf("%s_feature_distance_correlation.txt", panel)),
            sep = "\t", row.names = FALSE, quote = FALSE)

n_decay <- sum(sub_cor$padj < 0.05 & sub_cor$rho < 0)
n_incr  <- sum(sub_cor$padj < 0.05 & sub_cor$rho > 0)

# ==============================================================================
# 8. 汇总统计结果输出
# ==============================================================================
sink(file.path(res_dir, sprintf("%s_distance_decay_stats.txt", panel)))
cat("==============================================================================\n")
cat(sprintf("距离衰减模式分析: %s 影响下 %s 的距离衰减 (%s)\n", source_group, panel, panel))
cat(sprintf("分析日期: %s | 设计: %s(源) + 梯度组(距离映射)\n\n",
            Sys.Date(), source_group))
cat("==============================================================================\n\n")

cat(sprintf("【1. %s 总丰度随距离的变化】\n", panel))
grp_tab <- meta %>% group_by(Group) %>%
  summarise(n = n(), mean = mean(total), sd = sd(total), median = median(total), .groups = "drop")
print(as.data.frame(grp_tab))
cat(sprintf("\nKruskal-Wallis: chi2 = %.3f, df = %d, p = %.4g\n",
            kw_total$statistic, kw_total$parameter, kw_total$p.value))
cat("成对 Wilcoxon (BH 校正):\n"); print(pw_total$p.value)
cat(sprintf("\n梯度样本 log10(丰度) ~ 距离 线性回归: 截距 = %.4f, 斜率 = %.5f (每 m), R² = %.4f, p = %.4g\n",
            coef(lm_log)[1], coef(lm_log)[2], lm_log_s$r.squared, lm_log_s$coefficients[2, 4]))
cat(sprintf("即丰度随距离每 m 变化约 %.2f%% (负值=衰减, 正值=增加; 指数模型)\n", decay_pct_per_m))
cat(sprintf("Spearman 相关: rho = %.3f, p = %.4g\n\n", sp_total$estimate, sp_total$p.value))

cat(sprintf("【2. 梯度群落与 %s 源群落的 Bray-Curtis 相似性距离衰减】\n", source_group))
print(as.data.frame(sim_summary))
cat(sprintf("\nKruskal-Wallis: chi2 = %.3f, p = %.4g\n", kw_sim$statistic, kw_sim$p.value))
cat("成对 Wilcoxon (BH 校正):\n"); print(pw_sim$p.value)
cat(sprintf("\n线性回归 S ~ d: S = %.4f + (%.5f)·d, R² = %.4f, p = %.4g\n",
            coef(lm_sim)[1], coef(lm_sim)[2], lm_sim_s$r.squared, lm_sim_s$coefficients[2, 4]))
cat(sprintf("Spearman: rho = %.3f, p = %.4g; 距离置换检验(%d次): p = %.4g\n",
            sp_sim$estimate, sp_sim$p.value, perm_n, perm_p_sim))
if (!is.null(nls_fit)) {
  cat(sprintf("指数衰减拟合 S = a·exp(-b·d): a = %.4f, b(衰减常数) = %.5f /m\n\n",
              coef(nls_fit)[1], coef(nls_fit)[2]))
} else cat("指数衰减拟合(nls)未收敛\n\n")

cat(sprintf("【3. Mantel 检验 (Bray-Curtis 相异度 × 地理距离, Spearman, %d 次置换)】\n", perm_n))
cat(sprintf("全部样本: r = %.4f, p = %.4g\n", mantel_all$statistic, mantel_all$signif))
cat(sprintf("仅梯度样本: r = %.4f, p = %.4g\n\n", mantel_grad$statistic, mantel_grad$signif))
cat("梯度样本两两配对相似性按距离等级:\n")
print(pair_table); cat("\n")

cat(sprintf("【4. PERMANOVA (Bray-Curtis, %d 次置换)】\n", perm_n))
cat("全部样本 ~ 分组:\n"); print(ado_all); cat("\n")
cat("梯度样本 ~ 距离组:\n"); print(ado_grad); cat("\n")

cat("【5. alpha 多样性随距离的变化】\n")
cat(sprintf("丰富度: KW p = %.4g; 梯度样本 Spearman rho = %.3f, p = %.4g\n",
            kw_rich$p.value, sp_rich$estimate, sp_rich$p.value))
cat(sprintf("Shannon: KW p = %.4g; 梯度样本 Spearman rho = %.3f, p = %.4g\n\n",
            kw_shan$p.value, sp_shan$estimate, sp_shan$p.value))

cat("【6. 特征水平距离相关 (梯度样本, Spearman, BH 校正)】\n")
cat(sprintf("显著负相关(随距离衰减)特征数: %d / %d\n", n_decay, nrow(sub_cor)))
cat(sprintf("显著正相关(随距离增加)特征数: %d / %d\n", n_incr, nrow(sub_cor)))
cat(sprintf("完整结果见 %s_feature_distance_correlation.txt\n\n", panel))

cat("【分析环境】\n"); print(sessionInfo())
sink()

# 控制台简要输出
cat("=== 距离衰减分析完成 ===\n")
cat(sprintf("总丰度 KW p = %.4g | 梯度 log10 回归 p = %.4g (每 m 变化 %.2f%%)\n",
            kw_total$p.value, lm_log_s$coefficients[2, 4], decay_pct_per_m))
cat(sprintf("相似性衰减: 斜率 = %.5f/m, R² = %.4f, 置换 p = %.4g\n",
            coef(lm_sim)[2], lm_sim_s$r.squared, perm_p_sim))
cat(sprintf("Mantel (梯度): r = %.4f, p = %.4g | PERMANOVA (梯度): R² = %.4f, p = %.4g\n",
            mantel_grad$statistic, mantel_grad$signif, ado_grad$R2[1], ado_grad$`Pr(>F)`[1]))
cat(sprintf("显著衰减特征: %d 个\n", n_decay))
