#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =============================================================================
# Top30_genus_stacked_bar.R — Top30 细菌属相对丰度堆叠柱状图（通用）
#
# 目的: 根据分组平均相对丰度表生成百分比堆叠柱状图
#       横轴 = 分组（顺序可指定），纵轴 = 相对丰度 %，
#       图例在右侧按相对丰度降序排为多列，npj（Nature 期刊）配色
# 输入: 分组平均表（TSV）: 首列 Group，其余列 = 属（如 g__Streptomyces）+
#       Unclassified_genus + Others；数值为相对丰度小数（每组行合计 ≈1）
#       （可由 MetaPhlAn 合并表统计 Top30 属后按组平均得到）
# 输出: {output_prefix}.png（300 dpi）/ .pdf
# 环境: R（conda Rsoftware），ggplot2 + ggsci
#
# 用法:
#   Rscript Top30_genus_stacked_bar.R --input genus_top30_bacteria_group_mean.tsv \
#       --output_prefix genus_top30_bacteria_stacked_bar \
#       --groups "Water Soil Insect Bat UnderSoil NearSoil FarSoil UnderAir NearAir FarAir"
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
input_file    <- get_arg("--input", required = TRUE)
output_prefix <- get_arg("--output_prefix", "top30_genus_stacked_bar")
groups_arg    <- get_arg("--groups", "")
ylabel_arg    <- get_arg("--ylabel", "Relative abundance of bacterial genus (%)")
x_angle       <- as.numeric(get_arg("--x_angle", "45"))
legend_ncol   <- as.integer(get_arg("--legend_ncol", "2"))
others_col    <- get_arg("--others_color", "#E0E0E0")
img_width     <- as.numeric(get_arg("--width", "13"))
img_height    <- as.numeric(get_arg("--height", "8"))
img_dpi       <- as.integer(get_arg("--dpi", "300"))
no_pdf        <- "--no_pdf" %in% argv
if (!file.exists(input_file)) stop(sprintf("输入文件不存在: %s", input_file))

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggsci)
})

# ---------- 1. 读入分组平均表并转为长格式 ----------
dat <- read.delim(input_file, check.names = FALSE)

# 分组顺序: --groups 指定则按空格拆分；未指定则保持文件原有行序
if (nzchar(groups_arg)) {
  group_order <- strsplit(groups_arg, "[[:space:]]+")[[1]]
  missing <- setdiff(unique(dat$Group), group_order)
  if (length(missing) > 0)
    stop(sprintf("--groups 未包含表中的分组: %s", paste(missing, collapse = ", ")))
  dat$Group <- factor(dat$Group, levels = group_order)
} else {
  dat$Group <- factor(dat$Group, levels = dat$Group)
}

genus_cols <- setdiff(colnames(dat), "Group")
long <- reshape(dat, direction = "long", varying = list(genus_cols),
                v.names = "ab", times = genus_cols, timevar = "Genus")
long$Genus <- factor(long$Genus, levels = genus_cols)
long$Percent <- long$ab * 100                     # 转为百分比

# ---------- 2. 按相对丰度(各组均值)降序确定图例/堆叠顺序 ----------
avg <- colMeans(dat[, genus_cols, drop = FALSE])
ord <- names(sort(avg, decreasing = TRUE))
long$Genus <- factor(long$Genus, levels = ord)    # 第一水平(丰度最高)堆在柱底, 图例置顶

# ---------- 3. npj 配色: NPG 10色为主 + 同系期刊色补齐至 32 色 ----------
npj_pal <- c(pal_npg("nrc")(10),        # Nature Reviews Cancer 10 色
             pal_jco("default")(10),    # JCO 10 色
             pal_nejm("default")(8),    # NEJM 8 色
             pal_lancet("lanonc")(4))   # Lancet 4 色
if (length(ord) > length(npj_pal))
  stop(sprintf("属/类别数 %i 超过调色板容量 %i，请合并更多低丰度类为 Others",
      length(ord), length(npj_pal)))
npj_pal <- npj_pal[seq_along(ord)]
names(npj_pal) <- ord
if ("Others" %in% ord)
  npj_pal["Others"] <- others_col        # Others 按名替换为浅灰色

# ---------- 4. 绘图 ----------
p <- ggplot(long, aes(x = Group, y = Percent, fill = Genus)) +
  # colour = NA: 去掉切片间白线; width=0.9 柱更宽、柱间隙更小
  geom_bar(stat = "identity", position = "stack", width = 0.9, colour = NA) +
  scale_fill_manual(
    values = npj_pal,
    labels = function(x) {
      # 属名斜体（去 g__ 前缀），其他正体
      sapply(x, function(g) {
        if (startsWith(g, "g__")) {
          nm <- sub("^g__", "", g)
          parse(text = paste0("italic('", nm, "')"))
        } else g
      })
    },
    guide = guide_legend(ncol = legend_ncol, title = NULL, reverse = FALSE)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)), breaks = seq(0, 100, 25)) +
  labs(x = NULL, y = ylabel_arg) +
  theme_classic(base_size = 15) +
  theme(
    panel.border = element_rect(fill = NA, colour = "black", size = 0.6),
    axis.line = element_blank(),
    axis.ticks = element_line(colour = "black", size = 0.4),
    axis.ticks.length = unit(0.12, "cm"),
    axis.text = element_text(colour = "black", size = 14),
    # 横轴分组名倾斜, 右对齐到刻度
    axis.text.x = element_text(colour = "black", size = 14, angle = x_angle, hjust = 1),
    axis.title.y = element_text(size = 16, margin = margin(r = 6)),
    legend.position = "right",
    legend.text = element_text(size = 13),
    legend.key.size = unit(0.5, "cm"),
    legend.key = element_blank(),
    legend.spacing.y = unit(0.12, "cm")
  )

# ---------- 5. 输出 ----------
ggsave(paste0(output_prefix, ".png"), p, width = img_width, height = img_height,
       dpi = img_dpi, bg = "white")
if (!no_pdf)
  ggsave(paste0(output_prefix, ".pdf"), p, width = img_width, height = img_height)

cat("[输出] ", output_prefix, ".png", if (!no_pdf) " / .pdf", "\n", sep = "")
cat("[校验] 丰度降序:", paste(ord, collapse = " > "), "\n")
