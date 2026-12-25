#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =============================================================================
# Rarefaction_curves_all_samples.R — 全部样本稀释曲线图绘制（通用）
#
# 目的: 物种稀释曲线（Rarefaction），证明测序深度足以捕获物种多样性；
#       绘制全部样本曲线（按组着色），横轴 = 测序深度（线性），纵轴 = 物种丰富度
# 流程: 物种×样本计数表 -> 转置为样本×物种 -> vegan::rarefy 在 300 个
#       对数均匀深度点上计算稀释丰富度（超出各样本实际深度的点置 NA，
#       避免 rarefy 平线外推误导）-> 绘图
# 输入:
#   species 表（TSV）: 行 = 物种，列 = 样本（首列物种名）
#   metadata（TSV）: Sample<Tab>Group
# 输出: {output_prefix}.png（300 dpi）/ .pdf
# 环境: R（conda Rsoftware），vegan + tidyverse
#
# 用法:
#   Rscript Rarefaction_curves_all_samples.R \
#       --species species.txt --metadata metadata.txt \
#       --output_prefix Rarefaction_curves_all_samples \
#       --groups "Water Soil Insect Bat UnderSoil NearSoil FarSoil UnderAir NearAir FarAir Soil_control Air_control"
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
species_file  <- get_arg("--species", required = TRUE)
metadata_file <- get_arg("--metadata", required = TRUE)
output_prefix <- get_arg("--output_prefix", "Rarefaction_curves_all_samples")
groups_arg    <- get_arg("--groups", "")
depth_min     <- as.numeric(get_arg("--depth_min", "1000"))
depth_points  <- as.integer(get_arg("--depth_points", "300"))
x_max         <- get_arg("--x_max", "")          # 空 = 自动取 max 深度向上取整
img_width     <- as.numeric(get_arg("--width", "11"))
img_height    <- as.numeric(get_arg("--height", "6.5"))
img_dpi       <- as.integer(get_arg("--dpi", "300"))
no_pdf        <- "--no_pdf" %in% argv
for (f in c(species_file, metadata_file))
  if (!file.exists(f)) stop(sprintf("输入文件不存在: %s", f))

suppressMessages({
  library(tidyverse)
  library(vegan)
})

# ---- 1. 读入数据: 物种×样本 -> 转置为 样本×物种 ----
dat  <- read.delim(species_file, check.names = FALSE, row.names = 1)
meta <- read.delim(metadata_file)
stopifnot(all(meta$Sample %in% colnames(dat)), all(colnames(dat) %in% meta$Sample))
x <- t(dat)                                   # 样本 × 物种计数矩阵
x <- x[meta$Sample, , drop = FALSE]           # 按 metadata 顺序排列

# 分组顺序: --groups 指定则按空格拆分；未指定则按 metadata 出现顺序
if (nzchar(groups_arg)) {
  grp_levels <- strsplit(groups_arg, "[[:space:]]+")[[1]]
  missing <- setdiff(unique(meta$Group), grp_levels)
  if (length(missing) > 0)
    stop(sprintf("--groups 未包含 metadata 中的分组: %s", paste(missing, collapse = ", ")))
} else {
  grp_levels <- unique(meta$Group)
}
meta <- meta %>% mutate(Group = factor(Group, levels = grp_levels))
stopifnot(all(meta$Group %in% grp_levels))

lib <- rowSums(x)                             # 各样本测序深度
cat("样本数:", nrow(x), "| 物种数:", ncol(x), "\n")
cat("测序深度范围:", min(lib), "-", max(lib), "\n")

# ---- 2. 深度网格(对数均匀) + 稀释丰富度矩阵 ----
depths <- unique(round(exp(seq(log(depth_min), log(max(lib)), length.out = depth_points))))
R <- rarefy(x, sample = depths)               # 样本 × 深度 的稀释物种数矩阵
colnames(R) <- as.character(depths)
rownames(R) <- rownames(x)                    # rarefy 返回矩阵无行名, 补上样本名
# vegan::rarefy 对超过文库深度的点返回观测丰富度(平线外推), 会误导结果;
# 这里将超出各样本自身测序深度的点置 NA, 曲线在该样本实际深度处终止
R[outer(lib, depths, "<")] <- NA

# ---- 3. 绘图数据准备 ----
curve_df <- as_tibble(R, rownames = "Sample") %>%
  left_join(meta, by = "Sample") %>%
  pivot_longer(cols = -c(Sample, Group), names_to = "Depth", values_to = "Richness") %>%
  mutate(Depth = as.numeric(Depth), Group = factor(Group, levels = grp_levels)) %>%
  drop_na()

# ---- 4. 分组配色（colorspace Dark3；不可用则退回 RColorBrewer Paired） ----
n_grp <- length(grp_levels)
if (n_grp > 12)
  stop(sprintf("分组数 %i 超过配色容量 12", n_grp))
if (requireNamespace("colorspace", quietly = TRUE)) {
  pal <- colorspace::qualitative_hcl(12, palette = "Dark 3")[seq_len(n_grp)]
} else {
  pal <- RColorBrewer::brewer.pal(12, "Paired")[seq_len(n_grp)]
}
names(pal) <- grp_levels

# ---- 5. 横轴: 线性坐标，上限默认取最大深度向上取整到 2.5M 的倍数 ----
if (nzchar(x_max)) {
  xmax <- as.numeric(x_max)
} else {
  xmax <- ceiling(max(lib) / 2.5e6) * 2.5e6
}
x_breaks <- seq(0, xmax, by = 2.5e6)
x_labels <- c("0", paste0(seq(2.5, xmax / 1e6, by = 2.5), "M"))

thm <- theme_bw(base_size = 10) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92"))

# ---- 6. 全部样本曲线（按组着色，加粗图例线条便于辨认） ----
p <- ggplot(curve_df, aes(Depth, Richness, group = Sample, color = Group)) +
  geom_line(linewidth = 0.5, alpha = 0.75) +
  scale_color_manual(values = pal) +
  guides(color = guide_legend(
    override.aes = list(linewidth = 1.5, alpha = 1))) +
  scale_x_continuous(limits = c(0, xmax), breaks = x_breaks, labels = x_labels) +
  labs(x = "Sequencing depth (reads)", y = "Species richness",
       title = "Rarefaction curves of all samples") +
  thm + theme(legend.position = "right",
              legend.title = element_text(size = 10, face = "bold"),
              legend.text = element_text(size = 9),
              legend.key.width = unit(1.1, "cm"),
              legend.key.height = unit(0.55, "cm"))

# ---- 7. 输出（白底） ----
ggsave(paste0(output_prefix, ".png"), p, width = img_width, height = img_height,
       dpi = img_dpi, bg = "white")
if (!no_pdf)
  ggsave(paste0(output_prefix, ".pdf"), p, width = img_width, height = img_height)

cat("[输出] ", output_prefix, ".png", if (!no_pdf) " / .pdf", "\n", sep = "")
cat("[参数] 深度网格:", depth_points, "点 (", depth_min, "-", max(lib), ") | 横轴上限:", xmax, "\n", sep = "")
