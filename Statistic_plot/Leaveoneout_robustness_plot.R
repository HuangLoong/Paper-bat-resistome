#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =============================================================================
# Leaveoneout_robustness_plot.R — 留一网络性质点图（leave-one-out 稳健性可视化，通用）
#
# 目的: 可视化留一法稳健性检验结果——每个分组每轮（去掉 1 个样本）重建网络的
#       节点数、边数、最大组分（团）规模、模块度，与参考网络基线对比
# 输入: Cooccurrence_network_analysis.R 步骤3 输出的 robustness_leaveoneout_rounds.csv
#       （一至多个分组，经 --rounds "组名=路径" 逗号分隔传入）
# 输出: {output_prefix}.pdf / .png（4 面板点图）
# 图例: 黑点 = 每次留一重建；红三角 = 参考网络（完整样本）
# 环境: R（conda Rsoftware），ggplot2
#
# 用法示例:
#   Rscript Leaveoneout_robustness_plot.R \
#       --rounds "UnderSoil=./UnderSoil/robustness_leaveoneout_rounds.csv,\
# NearSoil=./NearSoil/robustness_leaveoneout_rounds.csv" \
#       --output_prefix leaveoneout_robustness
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
rounds_arg    <- get_arg("--rounds", required = TRUE)   # "组名=路径,..."
output_prefix <- get_arg("--output_prefix", "leaveoneout_robustness")
annotate_arg  <- get_arg("--annotate", "")   # "Group,Property,Value,Label;..."（可选）
img_width     <- as.numeric(get_arg("--width", "13"))
img_height    <- as.numeric(get_arg("--height", "3.8"))
img_dpi       <- as.integer(get_arg("--dpi", "300"))
no_pdf        <- "--no_pdf" %in% argv

suppressMessages(library(ggplot2))

# ---- 1. 读取各组每轮数据并合并 ----
specs <- strsplit(rounds_arg, ",")[[1]]
groups <- sub("=.*$", "", specs)
files  <- sub("^.*=", "", specs)
for (f in files) if (!file.exists(f)) stop(sprintf("输入文件不存在: %s", f))

dat <- do.call(rbind, lapply(seq_along(groups), function(i) {
  d <- read.csv(files[i], check.names = FALSE)
  data.frame(Group = factor(groups[i], levels = groups), d)
}))

# 长格式：四个网络性质
prop <- rbind(
  data.frame(Group = dat$Group, Sample = dat$removed_sample,
             Property = "Nodes",          Value = dat$nodes),
  data.frame(Group = dat$Group, Sample = dat$removed_sample,
             Property = "Edges",          Value = dat$edges),
  data.frame(Group = dat$Group, Sample = dat$removed_sample,
             Property = "Largest clique", Value = dat$max_component),
  data.frame(Group = dat$Group, Sample = dat$removed_sample,
             Property = "Modularity",     Value = dat$modularity)
)
prop$Property <- factor(prop$Property,
                        levels = c("Nodes", "Edges", "Largest clique", "Modularity"))
prop$is_ref <- prop$Sample == "Reference"
prop$Type <- ifelse(prop$is_ref, "Reference", "Leave-one-out")

# 可选离群点标注: "Group,Property,Value,Label;..."
lab <- NULL
if (nzchar(annotate_arg)) {
  rows <- strsplit(annotate_arg, ";")[[1]]
  lab <- do.call(rbind, lapply(rows, function(r) {
    f <- strsplit(r, ",")[[1]]
    if (length(f) != 4) stop(sprintf("--annotate 格式错误: %s（应为 Group,Property,Value,Label）", r))
    data.frame(Group = factor(f[1], levels = groups),
               Property = factor(f[2], levels = levels(prop$Property)),
               Value = as.numeric(f[3]), label = f[4])
  }))
}

# ---- 2. 绘图 ----
set.seed(1)   # 固定抖动随机种子，保证可重复
p <- ggplot(prop, aes(x = Group, y = Value, color = Type, shape = Type)) +
  geom_jitter(data = subset(prop, !is_ref), width = 0.15, size = 1.8, alpha = 0.7) +
  geom_point(data = subset(prop, is_ref), size = 3.5) +
  scale_shape_manual(values = c("Leave-one-out" = 16, "Reference" = 17)) +
  scale_color_manual(values = c("Leave-one-out" = "black", "Reference" = "#C62828")) +
  guides(shape = guide_legend(override.aes = list(size = c(2.2, 3.5), alpha = c(0.7, 1))),
         color = "none") +
  facet_wrap(~ Property, scales = "free_y", ncol = 4) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        strip.text = element_text(face = "bold"),
        legend.position = "bottom",
        legend.title = element_blank()) +
  labs(x = NULL, y = NULL)

if (!is.null(lab))
  p <- p + geom_text(data = lab, aes(x = Group, y = Value, label = label),
                     inherit.aes = FALSE, hjust = 0, nudge_x = 0.35,
                     color = "#C62828", size = 3.2, fontface = "italic")

if (!no_pdf)
  ggsave(paste0(output_prefix, ".pdf"), p, width = img_width, height = img_height)
ggsave(paste0(output_prefix, ".png"), p, width = img_width, height = img_height,
       dpi = img_dpi, bg = "white")

cat("绘图完成:", paste0(output_prefix, ".png"),
    if (!no_pdf) paste0(" / ", output_prefix, ".pdf"), "\n")
