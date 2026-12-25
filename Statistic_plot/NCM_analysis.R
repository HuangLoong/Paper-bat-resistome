#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =============================================================================
# NCM_analysis.R — 细菌物种群落组装中性模型（NCM）分析与绘图（通用）
#
# 目的: 对每个分组分别拟合中性群落模型（Sloan et al. 2006; Burns et al. 2016
#       原始代码 fit_sncm），评估群落组装中随机（中性）过程的贡献，
#       并绘制拟合散点图（含预测区间与分类比例饼图）
# 模型: freq ~ pbeta(d, N*m*p, N*m*(1-p), lower.tail=FALSE)
#       d = 1/N（检出限），p = 物种平均相对丰度，N = 组内平均计数深度，m = 迁入率
#       nlsLM 拟合（minpack.lm），Wilson 区间（Hmisc::binconf），附 Poisson 模型对比
# 流程: 计数表按组切分 -> 相对丰度 + 实际平均计数深度 N
#       -> 各组 nlsLM 拟合 -> 拟合优度/分类 -> 每组拟合图 + 全部汇总表
# 输入:
#   counts 表（TSV）: 行 = 物种，列 = 样本，原始计数
#   metadata（TSV）: Sample<Tab>Group
# 输出（output_dir/{组}/ 与 output_dir/）:
#   abundance.txt / N.txt                      组内相对丰度表与计数深度
#   NCM_fit_summary.txt / NCM_taxa_classification.csv   拟合统计与物种分类
#   NCM_fit_plot.pdf / .png                   拟合图 + 分类比例饼图
#   NCM_summary.csv                            全部分组 fitstats 汇总
# 环境: R（conda Rsoftware），minpack.lm + Hmisc + ggplot2 + patchwork
#
# 用法示例:
#   Rscript NCM_analysis.R --counts species.txt --metadata metadata.txt \
#       --groups "UnderAir NearAir FarAir UnderSoil NearSoil FarSoil Bat Water Soil Insect" \
#       --output_dir ./NCM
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
counts_file   <- get_arg("--counts", required = TRUE)
metadata_file <- get_arg("--metadata", required = TRUE)
output_dir    <- get_arg("--output_dir", "./NCM")
groups_arg    <- get_arg("--groups", "")          # 空格分隔；空 = metadata 全部组
do_plot       <- !("--no_plot" %in% argv)
img_width     <- as.numeric(get_arg("--width", "9"))
img_height    <- as.numeric(get_arg("--height", "6"))
img_dpi       <- as.integer(get_arg("--dpi", "300"))
for (f in c(counts_file, metadata_file))
  if (!file.exists(f)) stop(sprintf("输入文件不存在: %s", f))
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(minpack.lm)
  library(Hmisc)
  library(stats4)
  library(ggplot2)
  library(patchwork)
})
options(warn = -1)
set.seed(123)

# ---- 1. 读入与分组切分 ----
spp_counts <- read.delim(counts_file, header = TRUE, row.names = 1,
                         sep = "\t", check.names = FALSE)
meta <- read.delim(metadata_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
stopifnot(all(meta$Sample %in% colnames(spp_counts)))
if (nzchar(groups_arg)) {
  groups <- strsplit(groups_arg, "[[:space:]]+")[[1]]
} else {
  groups <- unique(meta$Group)
}
missing <- setdiff(groups, unique(meta$Group))
if (length(missing) > 0)
  stop(sprintf("metadata 中不存在分组: %s", paste(missing, collapse = ", ")))

# ---- 2. 单组 NCM 拟合 ----
fit_one_group <- function(group) {
  gdir <- file.path(output_dir, group)
  dir.create(gdir, showWarnings = FALSE, recursive = TRUE)

  samp <- meta$Sample[meta$Group == group]
  raw <- spp_counts[, samp, drop = FALSE]            # 原始计数
  N <- mean(colSums(raw))                            # 组内实际平均计数深度
  rel <- sweep(raw, 2, colSums(raw), "/")            # 相对丰度
  rel <- rel[rowSums(rel) > 0, , drop = FALSE]       # 删除组内全零物种
  write.table(data.frame(Species = rownames(rel), rel, check.names = FALSE),
              file.path(gdir, "abundance.txt"), sep = "\t", row.names = FALSE,
              quote = FALSE)
  writeLines(sprintf("%.0f", N), file.path(gdir, "N.txt"))

  spp <- t(rel)                                      # 样本 × 物种
  # p = 平均相对丰度（非零物种）; freq = 出现频率
  p.m <- apply(spp, 2, mean)
  p.m <- p.m[p.m != 0]
  p <- p.m
  spp.bi <- 1 * (spp > 0)
  freq <- apply(spp.bi, 2, mean)
  freq <- freq[freq != 0]
  C <- merge(p, freq, by = 0)
  C <- C[order(C[, 2]), ]
  C.0 <- C[!(apply(C, 1, function(y) any(y == 0))), ]
  p <- C.0[, 2]; freq <- C.0[, 3]
  names(p) <- C.0[, 1]; names(freq) <- C.0[, 1]
  d <- 1 / N                                         # 检出限

  # nlsLM 拟合（start m = 0.001）+ 95% CI
  m.fit <- nlsLM(freq ~ pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE),
                 start = list(m = 0.001))
  m.ci <- confint(m.fit, "m", level = 0.95)

  # 拟合优度
  freq.pred <- pbeta(d, N * coef(m.fit) * p, N * coef(m.fit) * (1 - p),
                     lower.tail = FALSE)
  Rsqr <- 1 - (sum((freq - freq.pred)^2)) / (sum((freq - mean(freq))^2))
  RMSE <- sqrt(sum((freq - freq.pred)^2) / (length(freq) - 1))
  pred.ci <- binconf(freq.pred * nrow(spp), nrow(spp), alpha = 0.05,
                     method = "wilson", return.df = TRUE)

  # Poisson 模型对比
  pois.LL <- function(mu, sigma) {
    R <- freq - ppois(d, N * p, lower.tail = FALSE)
    R <- dnorm(R, mu, sigma)
    -sum(log(R))
  }
  pois.mle <- mle(pois.LL, start = list(mu = 0, sigma = 0.1), nobs = length(p))
  aic.pois <- AIC(pois.mle, k = 2)
  bic.pois <- BIC(pois.mle)
  pois.pred <- ppois(d, N * p, lower.tail = FALSE)
  Rsqr.pois <- 1 - (sum((freq - pois.pred)^2)) / (sum((freq - mean(freq))^2))
  RMSE.pois <- sqrt(sum((freq - pois.pred)^2) / (length(freq) - 1))

  fitstats <- data.frame(
    m = as.numeric(coef(m.fit)), m.ci = as.numeric(coef(m.fit) - m.ci[1]),
    poisLL = as.numeric(pois.mle@details$value),
    Rsqr = as.numeric(Rsqr), Rsqr.pois = as.numeric(Rsqr.pois),
    RMSE = as.numeric(RMSE), RMSE.pois = as.numeric(RMSE.pois),
    AIC.pois = as.numeric(aic.pois), BIC.pois = as.numeric(bic.pois),
    N = as.numeric(N), Samples = as.numeric(nrow(spp)),
    Richness = as.numeric(length(p)), Detect = as.numeric(d))

  # 预测与分类
  A <- as.data.frame(cbind(p, freq, freq.pred, pred.ci[, 2:3]))
  colnames(A) <- c("p", "freq", "freq.pred", "pred.lwr", "pred.upr")
  B <- A[order(A[, 1]), ]
  B <- B[!is.na(B$freq), ]
  B$fit_class <- "As predicted"
  B[which(B$freq < B$pred.lwr), "fit_class"] <- "Below prediction"
  B[which(B$freq > B$pred.upr), "fit_class"] <- "Above prediction"

  sink(file.path(gdir, "NCM_fit_summary.txt"))
  cat("Neutral community model (Sloan et al. 2006; Burns et al. 2016 original code)\n")
  cat("Group:", group, "\n")
  print(fitstats)
  cat("Classification counts:\n")
  print(table(B$fit_class))
  sink()
  write.csv(B, file.path(gdir, "NCM_taxa_classification.csv"), row.names = TRUE)

  # ---- 绘图: 拟合散点 + 分类比例饼图 ----
  if (do_plot) {
    tab <- table(B$fit_class)
    pct <- function(cls) round(100 * sum(tab[names(tab) == cls]) / fitstats$Richness, 1)
    r2_val <- paste("r^2 ==", round(fitstats$Rsqr, 4))
    Nm_val <- paste("Nm ==", sprintf("%.0f", fitstats$m * N))
    cls_levels <- c("Above prediction", "As predicted", "Below prediction")
    cls_colors <- c("Above prediction" = "#E64B35", "As predicted" = "#8491B4",
                    "Below prediction" = "#4DBBD5")
    line_color <- "#3C5488"
    cls_labels <- c(paste0("Above prediction (", pct("Above prediction"), "%)"),
                    paste0("As predicted (", pct("As predicted"), "%)"),
                    paste0("Below prediction (", pct("Below prediction"), "%)"))

    gg <- ggplot(data = B, aes(x = log(p), y = freq)) +
      geom_point(aes(color = fit_class), shape = 16, size = 2, alpha = 0.75) +
      scale_color_manual(name = "Prediction", values = cls_colors,
                         breaks = cls_levels, labels = cls_labels) +
      geom_line(aes(y = freq.pred), color = line_color) +
      geom_line(aes(y = pred.lwr), color = line_color, linetype = "dashed") +
      geom_line(aes(y = pred.upr), color = line_color, linetype = "dashed") +
      xlab("log(Mean Relative Abundance)") +
      ylab("Occurrence frequency") +
      ggtitle(group) +
      annotate("text", x = mean(log(B$p)), y = 0.95, size = 5,
               label = r2_val, parse = TRUE, color = "black") +
      annotate("text", x = mean(log(B$p)), y = 0.90, size = 5,
               label = Nm_val, parse = TRUE, color = "black") +
      theme_classic() +
      theme(plot.title = element_text(hjust = 0.5, size = 13, color = "black"),
            legend.position = "bottom",
            legend.title = element_text(size = 12, color = "black"),
            legend.text = element_text(size = 11, color = "black"),
            legend.key.size = unit(0.6, "cm"),
            axis.text = element_text(size = 10, color = "black"),
            axis.title = element_text(size = 12, color = "black"),
            panel.border = element_rect(color = "black", fill = NA, linewidth = 1))

    pie_df <- data.frame(fit_class = factor(names(tab), levels = cls_levels),
                         n = as.integer(tab), stringsAsFactors = FALSE)
    pie_df$pct_val <- round(100 * pie_df$n / sum(pie_df$n), 1)
    pie_df <- pie_df[order(match(pie_df$fit_class, cls_levels)), ]
    pie_df$frac <- pie_df$n / sum(pie_df$n)
    pie_df$ymax <- cumsum(pie_df$frac)
    pie_df$ymin <- c(0, head(pie_df$ymax, -1))
    pie_df$lab_pos <- (pie_df$ymin + pie_df$ymax) / 2
    pie_gg <- ggplot(pie_df, aes(x = "", y = frac, fill = fit_class)) +
      geom_col(width = 1, color = "white", linewidth = 0.6) +
      coord_polar(theta = "y") +
      geom_text(aes(y = lab_pos, label = ifelse(pct_val >= 5, paste0(pct_val, "%"), "")),
                size = 4.5, color = "white", fontface = "bold") +
      scale_fill_manual(values = cls_colors, breaks = cls_levels, guide = "none") +
      theme_void()

    combined <- gg + pie_gg + plot_layout(widths = c(3.5, 1.1))
    ggsave(file.path(gdir, "NCM_fit_plot.pdf"), plot = combined,
           width = img_width, height = img_height)
    ggsave(file.path(gdir, "NCM_fit_plot.png"), plot = combined,
           width = img_width, height = img_height, dpi = img_dpi)
  }

  out <- fitstats
  out$group <- group
  out$n_above <- sum(tab[names(tab) == "Above prediction"])
  out$n_neutral <- sum(tab[names(tab) == "As predicted"])
  out$n_below <- sum(tab[names(tab) == "Below prediction"])
  cat(sprintf("[%s] m=%.6f Nm=%.1f Rsqr=%.4f 完成\n",
              group, fitstats$m, fitstats$m * N, fitstats$Rsqr))
  out
}

# ---- 3. 逐组拟合与汇总 ----
results <- do.call(rbind, lapply(groups, fit_one_group))
results$Nm <- results$m * results$N
write.csv(results, file.path(output_dir, "NCM_summary.csv"), row.names = FALSE)

cat("\n========== 分组汇总 ==========\n")
print(results[, c("group", "m", "m.ci", "Nm", "Rsqr", "Rsqr.pois", "RMSE",
                  "AIC.pois", "BIC.pois", "N", "Richness",
                  "n_above", "n_neutral", "n_below")], row.names = FALSE)
cat("\n汇总表已保存:", file.path(output_dir, "NCM_summary.csv"), "\n")
