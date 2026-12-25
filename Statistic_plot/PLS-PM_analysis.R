#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =============================================================================
# PLS-PM_analysis.R — 偏最小二乘路径模型（PLS-PM）分析与绘图（通用）
#
# 目的: 拟合 PLS-PM 模型（plspm），检验潜在变量（如 环境/抗生素/细菌/ARG/VFG）
#       间的路径关系，并绘制发表级路径图与外模型载荷图
# 方法: plspm（bootstrap 1000 次检验路径显著性, 种子固定可重复）
#       路径图: 节点布局与原版 innerplot/diagram::coordinates 一致
#               （圆心(0.5,0.5) 半径 0.4, 从右上 18° 起顺时针, 块顺序反转）;
#               红色=正效应、蓝色=负效应、线宽∝|系数|、标注系数+显著性星号、R²
#       外模型图: bootstrap 载荷 95% CI 按块分面
# 输入:
#   data 表（TSV 或 xlsx）: 行 = 样本, 列 = 观测变量
#   model 配置（TSV）: block<Tab>variables<Tab>scaling
#       variables = 逗号分隔的观测变量列名; scaling = NOMINAL|NUM（该块统一标度）
#   paths 配置（TSV）: 下三角路径矩阵（行/列名 = 块名, 1 表示 列块 -> 行块 有路径）
# 处理: 默认删除含缺失值的样本行（--na_action keep 可保留）
# 输出（output_dir 下）: PLS-PM_model.RData / model_summary.txt /
#       path_diagram.pdf/.png（600dpi） / outer_model.pdf/.png
# 环境: R（conda Rsoftware），plspm + readxl（xlsx 输入时）+ ggplot2 + dplyr
#
# 用法示例:
#   Rscript PLS-PM_analysis.R --data metadata.xlsx \
#       --model plspm_model.tsv --paths plspm_paths.tsv \
#       --output_dir ./PLS-PM --boot 1000 --seed 123
#
# model 配置示例（plspm_model.tsv）:
#   block	variables	scaling
#   Environment	ID,Habitat,Sample_type	NOMINAL
#   Antibiotic	Antibiotic_concentration,Antibiotic_Shannon,Antibiotic_Chao1	NUM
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
data_file   <- get_arg("--data", required = TRUE)
model_file  <- get_arg("--model", required = TRUE)
paths_file  <- get_arg("--paths", required = TRUE)
output_dir  <- get_arg("--output_dir", "./PLS-PM")
na_action   <- get_arg("--na_action", "drop")     # drop|keep
boot_n      <- as.integer(get_arg("--boot", "1000"))
seed_n      <- as.integer(get_arg("--seed", "123"))
no_plot     <- "--no_plot" %in% argv
if (!file.exists(data_file)) stop(sprintf("数据文件不存在: %s", data_file))
if (!file.exists(model_file)) stop(sprintf("模型配置文件不存在: %s", model_file))
if (!file.exists(paths_file)) stop(sprintf("路径矩阵文件不存在: %s", paths_file))
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

suppressMessages(suppressWarnings({
  library(plspm)
  library(ggplot2)
  library(dplyr)
}))
set.seed(seed_n)

# ---- 1. 读入数据与模型配置 ----
if (grepl("\\.xlsx?$", data_file, ignore.case = TRUE)) {
  suppressMessages(suppressWarnings(library(readxl)))
  growth <- data.frame(readxl::read_excel(data_file))
} else {
  growth <- read.delim(data_file, check.names = FALSE, stringsAsFactors = FALSE)
}
cat("原始样本数:", nrow(growth), "\n")

# 缺失值处理
na_rows <- !complete.cases(growth)
if (na_action == "drop") {
  cat("删除含缺失样本数:", sum(na_rows), "\n")
  growth <- growth[!na_rows, , drop = FALSE]
}
cat("建模样本数:", nrow(growth), "\n")

# 模型配置: block/variables/scaling
model_cfg <- read.delim(model_file, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(c("block", "variables", "scaling") %in% names(model_cfg)))
blocks <- model_cfg$block
dat_blocks <- setNames(lapply(model_cfg$variables, function(v) {
  strsplit(gsub(" ", "", v), ",")[[1]]
}), blocks)
scaling <- setNames(model_cfg$scaling, blocks)

# 观测变量检查 + NOMINAL 块转 factor
all_vars <- unique(unlist(dat_blocks))
missing_vars <- setdiff(all_vars, names(growth))
if (length(missing_vars) > 0)
  stop(sprintf("数据表缺少观测变量: %s", paste(missing_vars, collapse = ", ")))
for (b in blocks) {
  if (toupper(scaling[[b]]) == "NOMINAL")
    for (v in dat_blocks[[b]]) growth[[v]] <- factor(growth[[v]])
}

# 路径矩阵（下三角）
dat_path <- as.matrix(read.delim(paths_file, row.names = 1, check.names = FALSE))
if (!identical(sort(rownames(dat_path)), sort(blocks)))
  stop("路径矩阵行名与模型块不一致")
dat_path <- dat_path[blocks, blocks, drop = FALSE]
if (any(dat_path[upper.tri(dat_path)] != 0))
  stop("路径矩阵必须为下三角（对角线上方须为 0）")

semdata <- growth[, all_vars, drop = FALSE]

# ---- 2. 拟合 PLS-PM 模型 ----
dat_pls <- plspm(semdata, dat_path, dat_blocks, scaling = scaling,
                 boot.val = TRUE, br = boot_n)
save(dat_pls, file = file.path(output_dir, "PLS-PM_model.RData"))

sink(file.path(output_dir, "model_summary.txt"))
cat("################ PLS-PM 模型摘要 ################\n\n")
summary(dat_pls)
cat("\n===== 路径系数 =====\n"); print(dat_pls$path_coefs)
cat("\n===== 内模型 =====\n"); print(dat_pls$inner_model)
cat("\n===== 内模型汇总 =====\n"); print(dat_pls$inner_summary)
cat("\n===== 总效应 =====\n"); print(dat_pls$effects)
cat("\n===== 外模型 =====\n"); print(dat_pls$outer_model)
cat("\n===== 拟合优度 GOF =====\n"); print(dat_pls$gof)
cat("\n===== Bootstrap 路径系数 (含95%CI) =====\n"); print(dat_pls$boot$paths)
sink()

# ---- 3. 绘图 ----
if (!no_plot) {
  # 3.1 提取路径系数、p 值与 R²
  coef_mat <- dat_pls$path_coefs
  p_list <- lapply(dat_pls$inner_model, function(m) {
    pr <- m[-1, "Pr(>|t|)"]
    names(pr) <- rownames(m)[-1]
    pr
  })
  r2_vec <- dat_pls$inner_summary$R2
  names(r2_vec) <- rownames(dat_pls$inner_summary)
  star_fun <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
                            ifelse(p < 0.05, "*", "ns")))

  # 节点布局: 与原版 innerplot/diagram::coordinates 一致
  # 圆心(0.5,0.5) 半径 0.4, 从右上 18° 开始顺时针排列, 且块顺序反转
  n_blk <- length(blocks)
  ang <- (18 - seq(0, n_blk - 1) * (360 / n_blk)) * pi / 180
  nodes <- data.frame(
    name = rev(blocks),
    x = 0.5 + 0.4 * cos(ang),
    y = 0.5 + 0.4 * sin(ang))
  box_hx <- 0.115
  box_hy <- 0.065
  nodes$r2lab <- ifelse(nodes$name %in% rownames(r2_vec),
                        paste0("R² = ", sprintf("%.2f", r2_vec[nodes$name])), NA)

  # 边定义: 路径矩阵非零项（下三角: 列 -> 行）
  edge_pairs <- which(dat_path != 0, arr.ind = TRUE)
  edges <- data.frame(
    from = colnames(dat_path)[edge_pairs[, 2]],
    to   = rownames(dat_path)[edge_pairs[, 1]],
    curve = 0, lt = 0.50, lo = 0.05, stringsAsFactors = FALSE)

  # 合并节点坐标, 计算箭头起止点(收缩到盒子边缘)
  edges <- edges %>%
    left_join(nodes, by = c("from" = "name")) %>%
    left_join(nodes, by = c("to" = "name"), suffix = c("", ".end")) %>%
    rename(xend = x.end, yend = y.end) %>%
    mutate(dx = xend - x, dy = yend - y,
           dist = sqrt(dx^2 + dy^2),
           x    = x + dx / dist * box_hx * 0.9,
           y    = y + dy / dist * box_hy * 0.9,
           xend = xend - dx / dist * box_hx,
           yend = yend - dy / dist * box_hy)

  edges$coef <- mapply(function(f, t) coef_mat[t, f], edges$from, edges$to)
  edges$pval <- mapply(function(f, t) p_list[[t]][f], edges$from, edges$to)
  edges$stars <- star_fun(edges$pval)
  edges$lab <- paste0(sprintf("%.2f", edges$coef), edges$stars)
  edges$col <- ifelse(edges$coef >= 0, "#D73027", "#2166AC")   # 红正蓝负
  edges$lwd <- 0.4 + 0.7 * abs(edges$coef)

  # 标签位置: 沿弦的 lt 位置 + 曲线弯曲偏移 + 额外垂直偏移
  edges <- edges %>%
    mutate(ux = dx / dist, uy = dy / dist,
           nx = -uy, ny = ux,
           bow = curve * dist * lt * (1 - lt) * 1.8,
           lx = (1 - lt) * x + lt * xend + nx * (bow + lo),
           ly = (1 - lt) * y + lt * yend + ny * (bow + lo))

  # 3.2 路径图
  p <- ggplot() +
    geom_segment(data = edges,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 arrow = arrow(length = unit(0.16, "cm"), type = "closed"),
                 colour = edges$col, linewidth = edges$lwd, lineend = "round") +
    geom_rect(data = nodes,
              aes(xmin = x - box_hx, xmax = x + box_hx,
                  ymin = y - box_hy, ymax = y + box_hy),
              fill = "white", colour = "black", linewidth = 0.5) +
    geom_text(data = nodes, aes(x = x, y = y + 0.022, label = name),
              size = 4.2, fontface = "bold") +
    geom_text(data = nodes, aes(x = x, y = y - 0.032, label = r2lab),
              size = 3.4, na.rm = TRUE) +
    geom_text(data = edges, aes(x = lx, y = ly, label = lab),
              size = 3.2, colour = edges$col, fontface = "bold") +
    annotate("segment", x = 0.03, xend = 0.13, y = -0.10, yend = -0.10,
             colour = "#D73027", linewidth = 1.1,
             arrow = arrow(length = unit(0.15, "cm"), type = "closed")) +
    annotate("text", x = 0.15, y = -0.10, label = "Positive effect", hjust = 0, size = 3.2) +
    annotate("segment", x = 0.42, xend = 0.52, y = -0.10, yend = -0.10,
             colour = "#2166AC", linewidth = 1.1,
             arrow = arrow(length = unit(0.15, "cm"), type = "closed")) +
    annotate("text", x = 0.54, y = -0.10, label = "Negative effect", hjust = 0, size = 3.2) +
    coord_fixed(xlim = c(-0.05, 1.05), ylim = c(-0.18, 1.08)) +
    theme_void() +
    theme(plot.margin = margin(5, 5, 5, 5, "mm"))

  ggsave(file.path(output_dir, "path_diagram.pdf"), p,
         width = 150, height = 172, units = "mm", device = cairo_pdf)
  ggsave(file.path(output_dir, "path_diagram.png"), p,
         width = 150, height = 172, units = "mm", dpi = 600)

  # 3.3 外模型图: 观测变量载荷（bootstrap 95%CI）
  load_df <- dat_pls$boot$loadings
  load_df$mv <- rownames(load_df)
  load_df$block <- sub("-.*", "", load_df$mv)
  load_df$mv <- sub(".*?-", "", load_df$mv)
  load_df$block <- factor(load_df$block, levels = blocks)

  q <- ggplot(load_df, aes(x = Original, y = mv)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    geom_errorbarh(aes(xmin = perc.025, xmax = perc.975), height = 0.25,
                   colour = "grey40", linewidth = 0.5) +
    geom_point(size = 2.2, colour = "black") +
    facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(x = "Loading (bootstrap 95% CI)", y = NULL) +
    theme_bw(base_size = 9) +
    theme(strip.text.y = element_text(angle = 0, face = "bold"),
          strip.background = element_blank(),
          panel.grid.minor = element_blank())

  ggsave(file.path(output_dir, "outer_model.pdf"), q,
         width = 5.5, height = 6.5, device = cairo_pdf)
  ggsave(file.path(output_dir, "outer_model.png"), q,
         width = 5.5, height = 6.5, dpi = 300)
}

cat("\n===== PLS-PM 分析完成 =====\n")
cat("输出: model_summary.txt, PLS-PM_model.RData")
if (!no_plot) cat(", path_diagram.pdf/.png, outer_model.pdf/.png")
cat("\nGOF:", round(dat_pls$gof, 4), "\n")
