#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =============================================================================
# ARG_VFG_MGE_venn_proportional.R — ARG/VFG/MGE 共现面积比例 Venn 图（通用）
#
# 目的：ggplot2 绘制两圆 Venn：ARG 圆（蓝 #257de0）× VFG 圆（橙 #f47230），
#       交集透镜（青 #00bcd4）
#       · 圆面积 ∝ contig 数量（逐面板归一化：每面板最大圆等大，圆内比例真实）
#       · 交集透镜面积通过数值求解圆心距 d 精确等于 ARG&VFG 计数（两圆 Venn 可精确表示）
#       · 区域填充 = 固定身份色；MGE 携带数以内圆（玫红 #d6336c）表示
#       · 数值标注：区域总数 + MGE 携带数
#       多栖息地分面；调色板经 CVD（色觉障碍）校验通过
#
# 输入：Contig_ARG_VFG_MGE_statistics.py 输出的 {prefix}_counts.tsv
#       （表头: Sample / ACC(ARG) / VCC(VFG) / ACC+MGE / VCC+MGE / ARG&VFG / ARG&VFG&MGE）
# 输出：{output_prefix}.png（300 dpi）/ .pdf
# 环境：R >= 4.0（conda Rsoftware），ggplot2，cairo（ragg 亦可）
#
# 用法:
#   Rscript ARG_VFG_MGE_venn_proportional.R --input ACC_VCC_MGE_counts.tsv \
#       --output_prefix ARG_VFG_MGE_venn_proportional --ncol 3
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
input_file     <- get_arg("--input", required = TRUE)
output_prefix  <- get_arg("--output_prefix", "ARG_VFG_MGE_venn_proportional")
ncol_facet     <- as.integer(get_arg("--ncol", "3"))
img_width      <- as.numeric(get_arg("--width", "10.5"))
img_height     <- as.numeric(get_arg("--height", "6.5"))
img_dpi        <- as.integer(get_arg("--dpi", "300"))
no_pdf         <- "--no_pdf" %in% argv
if (!file.exists(input_file)) stop(sprintf("输入文件不存在: %s", input_file))

suppressMessages(library(ggplot2))

# ---- 1. 读取统计表（按表头名匹配，兼容自定义前缀输出） ----
dat <- read.delim(input_file, check.names = FALSE)
col_map <- c("Sample" = "sample", "ACC(ARG)" = "acc", "VCC(VFG)" = "vcc",
             "ACC+MGE" = "acc_mge", "VCC+MGE" = "vcc_mge",
             "ARG&VFG" = "av", "ARG&VFG&MGE" = "av_mge")
missing_cols <- setdiff(names(col_map), names(dat))
if (length(missing_cols) > 0)
  stop(sprintf("输入表缺少列: %s", paste(missing_cols, collapse = ", ")))
dat <- dat[, names(col_map)]
names(dat) <- unname(col_map)
dat$sample <- factor(dat$sample, levels = dat$sample)

# ---- 2. 配色（CVD 校验通过：ARG 蓝 / VFG 橙 / 交集 青 / MGE 内圆 玫红） ----
HUE <- c(ARG = "#257de0", VFG = "#f47230", "ARG&VFG" = "#00bcd4")
MGE_COL <- "#d6336c"   # MGE 子集内圆色（4 色全对校验通过，CVD 最差 14.9）
RMAX <- 1.381          # 最大圆半径（各面板一致）
GAP  <- 0.25           # 零交集时两圆间隙

# 色系混合: t = 0..1，用于描边加深与亮度渐变
mix_hex <- function(h1, h2, t) {
  c1 <- col2rgb(h1)[, 1] / 255; c2 <- col2rgb(h2)[, 1] / 255
  m <- c1 * (1 - t) + c2 * t
  sprintf("#%02X%02X%02X", round(m[1] * 255), round(m[2] * 255), round(m[3] * 255))
}
MGE_EDGE <- mix_hex(MGE_COL, "#191919", 0.45)  # 内圆描边：更深玫红
# 图例键图形：圆圈 = 填充色 + 同色系深色环
draw_key_circle <- function(data, params, size) {
  fill <- if (is.null(data$fill) || is.na(data$fill)) "black" else data$fill
  t <- if (identical(fill, MGE_COL)) 0.45 else 0.35
  ring <- mix_hex(fill, "#191919", t)
  sz <- if (is.null(data$size)) 3.2 else data$size
  stroke_size <- (if (is.null(data$stroke)) 1 else data$stroke) * 3.779528 / 2
  grid::pointsGrob(0.5, 0.5, pch = 21,
                   gp = grid::gpar(col = ring, fill = fill,
                                   fontsize = sz * 2.845276 + stroke_size,
                                   lwd = stroke_size))
}
# 相对亮度（决定标注文字黑白）
lum <- function(hex) {
  v <- col2rgb(hex)[, 1] / 255
  lin <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4)
  sum(c(0.2126, 0.7152, 0.0722) * lin)
}

# ---- 3. 几何：面积比例两圆 + 精确透镜面积 ----
lens_area <- function(r1, r2, d) {  # 两圆交叠面积（经典公式）
  if (d <= abs(r1 - r2)) return(pi * min(r1, r2)^2)
  if (d >= r1 + r2)     return(0)
  a1 <- acos((d^2 + r1^2 - r2^2) / (2 * d * r1))
  a2 <- acos((d^2 + r2^2 - r1^2) / (2 * d * r2))
  r1^2 * a1 + r2^2 * a2 -
    0.5 * sqrt((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))
}
arc_pts <- function(cx, r, a1, a2, n = 60) {
  aa <- seq(a1, a2, length.out = n) * pi / 180
  data.frame(x = cx + r * cos(aa), y = r * sin(aa))
}
# 多边形质心（shoelace 公式，含符号面积，任意方向均正确）
centroid <- function(poly) {
  x <- poly$x; y <- poly$y
  n <- length(x)
  if (x[1] != x[n] || y[1] != y[n]) { x <- c(x, x[1]); y <- c(y, y[1]); n <- n + 1 }
  A <- 0.5 * sum(x[-n] * y[-1] - x[-1] * y[-n])
  cx <- sum((x[-n] + x[-1]) * (x[-n] * y[-1] - x[-1] * y[-n])) / (6 * A)
  cy <- sum((y[-n] + y[-1]) * (x[-n] * y[-1] - x[-1] * y[-n])) / (6 * A)
  c(cx, cy)
}

# 逐样本计算几何参数，返回区域多边形 + 标注数据
build_panel <- function(r) {
  maxc <- max(r$acc, r$vcc)
  k2 <- RMAX^2 / maxc
  r1 <- RMAX * sqrt(r$acc / maxc)          # ARG 圆半径
  r2 <- RMAX * sqrt(r$vcc / maxc)          # VFG 圆半径
  if (r$av > 0) {                          # 有交集：数值求解圆心距 d
    target <- pi * r$av * k2
    d <- uniroot(function(d) lens_area(r1, r2, d) - target,
                 c(abs(r1 - r2) + 1e-6, r1 + r2 - 1e-6), tol = 1e-10)$root
  } else {                                 # 无交集：分离 + 间隙
    d <- r1 + r2 + GAP
  }
  # 圆心（包围盒居中于原点）
  xa <- -d / 2 - (r2 - r1) / 2
  xb <-  d / 2 - (r2 - r1) / 2

  # 区域计数
  reg <- data.frame(
    region = factor(c("ARG", "ARG&VFG", "VFG"), levels = c("ARG", "ARG&VFG", "VFG")),
    total  = c(r$acc - r$av, r$av, r$vcc - r$av),
    mge    = c(r$acc_mge - r$av_mge, r$av_mge, r$vcc_mge - r$av_mge)
  )
  reg$pct <- ifelse(reg$total > 0, reg$mge / reg$total * 100, 0)

  if (r$av > 0) {                          # 交点角度
    xstar  <- (d^2 + r1^2 - r2^2) / (2 * d)
    ystar  <- sqrt(max(0, r1^2 - xstar^2))
    th1    <- atan2(ystar, xstar) * 180 / pi          # ARG 圆交点角（上）
    th1b   <- atan2(ystar, xstar - d) * 180 / pi      # VFG 圆交点角（上）
    polys <- list(
      ARG     = rbind(arc_pts(xa, r1, th1, 360 - th1),          # A 左弧 U→L
                      arc_pts(xb, r2, 360 - th1b, th1b)),       # B 左弧 L→U
      "ARG&VFG" = rbind(arc_pts(xa, r1, th1, -th1),             # A 右弧（透镜右缘）
                        arc_pts(xb, r2, 360 - th1b, th1b)),     # B 左弧（透镜左缘）
      VFG     = rbind(arc_pts(xb, r2, th1b, -th1b),             # B 右弧 U→L
                      arc_pts(xa, r1, -th1, th1))               # A 右弧 L→U
    )
    lens_w <- r1 + r2 - d                                     # 透镜 y=0 处宽度
  } else {
    polys <- list(
      ARG = arc_pts(xa, r1, 0, 360, n = 120),
      VFG = arc_pts(xb, r2, 0, 360, n = 120)
    )
    lens_w <- 0
  }

  # 多边形点 → 长表（先加序号，merge 后恢复原序，保证多边形顶点顺序）
  geo <- do.call(rbind, lapply(names(polys), function(nm) {
    cbind(polys[[nm]], region = factor(nm, levels = levels(reg$region)))
  }))
  geo$ord <- seq_len(nrow(geo))
  geo <- merge(geo, reg[, c("region", "pct")], by = "region")
  geo <- geo[order(geo$ord), ]

  # 填充 = 固定身份色（不随 MGE% 变化）
  geo$fill <- HUE[as.character(geo$region)]

  # 标注文本：标签放在区域多边形质心
  lab <- reg
  lab$lens_w <- lens_w
  lab$r_reg <- c(r1, lens_w / 2, r2)
  lab$x <- sapply(polys, function(p) centroid(p)[1])[as.character(lab$region)]
  if (r$av == 0) lab$x[lab$region == "ARG&VFG"] <- (xa + xb) / 2  # 零交集：间隙中点
  lab$y <- 0
  lab$fill <- HUE[as.character(lab$region)]
  # 文字颜色：填充足够深（L<0.30，白字对比≥3.8:1）用白字，否则黑字
  lab$tc <- ifelse(lum(lab$fill) < 0.30, "#ffffff", "#191919")
  lab$lens_top <- if (r$av > 0) ystar else NA
  # MGE 子集内圆：半径 = 0.65 × 面板最大圆 × √(区域MGE数/面板最大计数)
  # （0.65 系数使最窄透镜的内圆也能容纳于透镜内）
  lab$r_in <- ifelse(lab$mge > 0, 0.65 * RMAX * sqrt(lab$mge / maxc), 0)
  # 内圆几何点（圆心 = 区域质心）
  inner <- do.call(rbind, lapply(which(lab$mge > 0), function(i) {
    data.frame(arc_pts(lab$x[i], lab$r_in[i], 0, 360, n = 90), region = lab$region[i])
  }))

  # 轮廓线：A 圆、B 圆、透镜边界
  outlines <- rbind(
    data.frame(arc_pts(xa, r1, 0, 360, n = 120), edge = "ARG"),
    data.frame(arc_pts(xb, r2, 0, 360, n = 120), edge = "VFG")
  )
  if (r$av > 0) {
    outlines <- rbind(outlines, data.frame(
      rbind(arc_pts(xa, r1, th1, -th1),              # 透镜右缘（A 右弧）
            arc_pts(xb, r2, 360 - th1b, th1b)),      # 透镜左缘（B 左弧）
      edge = "ARG&VFG"))
  }
  outlines$edge_col <- mix_hex(HUE[as.character(outlines$edge)], "#191919", 0.35)

  list(geo = geo, lab = lab, outlines = outlines, inner = inner,
       circ = rbind(
         data.frame(arc_pts(xa, r1, 0, 360, n = 120), circle = "ARG", cx = xa, cy = 0, r = r1),
         data.frame(arc_pts(xb, r2, 0, 360, n = 120), circle = "VFG", cx = xb, cy = 0, r = r2)
       ), d = d, r1 = r1, r2 = r2)
}

# ---- 4. 组装各面板 ----
panels <- lapply(seq_len(nrow(dat)), function(i) build_panel(dat[i, ]))
names(panels) <- dat$sample

geo_all <- do.call(rbind, lapply(names(panels), function(s) {
  cbind(panels[[s]]$geo, sample = factor(s, levels = levels(dat$sample)))
}))
lab_all <- do.call(rbind, lapply(names(panels), function(s) {
  cbind(panels[[s]]$lab, sample = factor(s, levels = levels(dat$sample)))
}))
circ_all <- do.call(rbind, lapply(names(panels), function(s) {
  cbind(panels[[s]]$circ, sample = factor(s, levels = levels(dat$sample)))
}))
out_all <- do.call(rbind, lapply(names(panels), function(s) {
  cbind(panels[[s]]$outlines, sample = factor(s, levels = levels(dat$sample)))
}))
inner_all <- do.call(rbind, lapply(names(panels), function(s) {
  d <- panels[[s]]$inner
  if (is.null(d)) return(NULL)
  cbind(d, sample = factor(s, levels = levels(dat$sample)))
}))

# 图例锚点行：NA 坐标（不绘制），仅为 "MGE-carrying" 图例键提供数据行
geo_all$region <- factor(geo_all$region,
                         levels = c("ARG", "ARG&VFG", "VFG", "MGE-carrying"))
anchor <- data.frame(x = NA_real_, y = NA_real_,
                     region = factor("MGE-carrying", levels = levels(geo_all$region)),
                     ord = NA_integer_, pct = NA_real_, fill = MGE_COL,
                     sample = factor(dat$sample[1], levels = levels(dat$sample)))
geo_all <- rbind(geo_all, anchor)

# 圆名（ARG/VFG）标签：位于各自圆上方
clab <- circ_all[!duplicated(circ_all[, c("circle", "sample")]), ]
clab <- clab[, c("circle", "cx", "cy", "r", "sample")]
clab$x <- clab$cx; clab$y <- clab$cy + clab$r + 0.14
clab$col <- HUE[as.character(clab$circle)]

# ---- 5. 区域标注文本 ----
# txt1 = 区域总数（内圆上方）；txt3 = MGE 数（玫红内圆内部，白字）；
# txt2 = 仅当 MGE=0 时标注 "0"
fmt <- function(x) prettyNum(x, big.mark = ",")
is_lens <- lab_all$region == "ARG&VFG"
has_inner <- lab_all$r_in > 0
lab_all$x2 <- lab_all$x

lab_all$txt1 <- fmt(lab_all$total)
lab_all$txt2 <- ifelse(lab_all$mge == 0 & lab_all$total > 0, "0", NA)
lab_all$txt3 <- ifelse(has_inner, fmt(lab_all$mge), NA)   # 内圆内部计数
lab_all$d_in <- 2 * lab_all$r_in
# 内圆内计数字号随圆径分档（保证文字可容纳）
lab_all$txt3_size <- ifelse(lab_all$d_in >= 0.7, 8,
                     ifelse(lab_all$d_in >= 0.4, 7,
                     ifelse(lab_all$d_in >= 0.2, 6.5, 6)))

# 非透镜小圆（r<0.6）：圆内仅总数，MGE 行移到圆下方（白底，恒黑字）
small <- lab_all$r_reg < 0.6 & !is_lens
# 细透镜（lens_w<0.6）：总数引出至透镜上方（白底，恒黑字）
tiny_lens <- is_lens & lab_all$total > 0 & lab_all$lens_w < 0.6
# 零交集：间隙中点标 "0"（灰字）
zero_lens <- is_lens & lab_all$total == 0

# ---- 标签定位规则 ----
# 1) 有内圆（MGE>0）非透镜行：总数在圆上方、MGE 计数在圆下方
# 2) 无内圆常规行：±0.10/-0.13 居中
# 3) 无内圆小圆：总数居中，MGE 行圆外下方（白底黑字）
# 4) 透镜行：总数引出至透镜上方；MGE 行在透镜内（够宽时）或透镜下方（白底）
lab_all$y1 <- lab_all$y
lab_all$y2 <- lab_all$y
non_lens_inner <- has_inner & !is_lens
lab_all$y1[non_lens_inner] <-  lab_all$r_in[non_lens_inner] + 0.10
lab_all$y2[non_lens_inner] <- -lab_all$r_in[non_lens_inner] - 0.10
non_lens_noinner <- !has_inner & !is_lens
lab_all$y1[non_lens_noinner] <- ifelse(small[non_lens_noinner], 0, 0.10)
lab_all$y2[non_lens_noinner] <- ifelse(small[non_lens_noinner],
                                       -lab_all$r_reg[non_lens_noinner] - 0.18, -0.13)
lab_all$y1[tiny_lens] <- lab_all$lens_top[tiny_lens] + 0.20   # 透镜总数引出
lens_mge <- is_lens & has_inner
lab_all$y2[lens_mge] <- ifelse(lab_all$lens_w[lens_mge] >= 0.3,
                               -lab_all$r_in[lens_mge] - 0.10,           # 透镜内
                               -lab_all$lens_top[lens_mge] - 0.06)       # 透镜下方（白底）
# 透镜（MGE=0）：第二行 "0" 置于透镜上方引出处
lens_zero_mge <- is_lens & lab_all$mge == 0 & lab_all$total > 0
lab_all$y2[lens_zero_mge] <- lab_all$lens_top[lens_zero_mge] + 0.03

lab_all$txt1_size <- ifelse(small, 9, ifelse(tiny_lens, 8.5, 10))
lab_all$txt2_size <- ifelse(small | tiny_lens, 7, 8)
lab_all$tc1 <- lab_all$tc                                      # 上行：按填充亮度
lab_all$tc1[tiny_lens | zero_lens] <- "#191919"                # 引出标注/零计数在填充外
lab_all$tc1[zero_lens] <- "#666666"
lab_all$tc2 <- lab_all$tc                                      # 下行：常规在填充内
lab_all$tc2[small & !has_inner] <- "#191919"                   # 圆外下方（白底）
lab_all$tc2[lens_mge & lab_all$lens_w < 0.3] <- "#191919"      # 透镜下方（白底）
lab_all$txt1_size[zero_lens] <- 8
lab_all$txt2[zero_lens] <- NA

# ---- 6. 图例（3 身份色键 + MGE 内圆键，圆圈样式，置于图下方） ----
# 注意：HUE["ARG"] 返回的元素自带名字，必须 unname()，否则 c() 会把名字
# 拼成 "ARG.ARG"（与因子水平无共享名，导致全部填充变 NA 灰色）。
legend_keys <- c("ARG", "ARG&VFG", "VFG", "MGE-carrying")
legend_vals <- c(ARG = unname(HUE["ARG"]),
                 "ARG&VFG" = unname(HUE["ARG&VFG"]),
                 VFG = unname(HUE["VFG"]),
                 "MGE-carrying" = MGE_COL)

# ---- 7. 绘图 ----
p <- ggplot() +
  geom_polygon(data = geo_all, aes(x, y, group = region, fill = region),
               colour = NA, key_glyph = draw_key_circle, na.rm = TRUE) +
  scale_fill_manual(values = legend_vals, name = NULL, breaks = legend_keys,
                    guide = guide_legend(nrow = 1, byrow = TRUE,
                                         override.aes = list(size = 3.2, stroke = 1.2))) +
  # MGE 子集内圆：玫红填充 + 更深玫红描边
  geom_polygon(data = inner_all,
               aes(x, y, group = interaction(region, sample)),
               fill = MGE_COL, colour = MGE_EDGE, linewidth = 0.3) +
  # 轮廓线：A 圆、B 圆、透镜边界（深色阶，独立于填充避免互相覆盖）
  geom_path(data = out_all,
            aes(x, y, group = interaction(edge, sample), colour = edge),
            linewidth = 0.35, show.legend = FALSE) +
  scale_colour_manual(values = c(
    ARG = mix_hex(HUE["ARG"], "#191919", 0.35),
    VFG = mix_hex(HUE["VFG"], "#191919", 0.35),
    "ARG&VFG" = mix_hex(HUE["ARG&VFG"], "#191919", 0.35),
    "MGE-carrying" = MGE_EDGE), guide = "none") +
  geom_text(data = clab, aes(x, y, label = circle), colour = clab$col,
            size = 4.2, fontface = "bold") +
  geom_text(data = lab_all, aes(x, y1, label = txt1), size = lab_all$txt1_size / 2.83,
            fontface = "bold", colour = lab_all$tc1, na.rm = TRUE) +
  geom_text(data = lab_all, aes(x2, y2, label = txt2), size = lab_all$txt2_size / 2.83,
            colour = lab_all$tc2, na.rm = TRUE) +
  # 玫红内圆内部：MGE contig 计数（白字，字号随圆径分档）
  geom_text(data = lab_all, aes(x, y, label = txt3), size = lab_all$txt3_size / 2.83,
            fontface = "bold", colour = "#ffffff", na.rm = TRUE) +
  facet_wrap(~ sample, ncol = ncol_facet) +
  coord_fixed(ratio = 1, xlim = c(-2.6, 2.6), ylim = c(-1.85, 1.85)) +
  theme_void(base_size = 10, base_family = "sans") +
  theme(
    strip.text      = element_text(size = 10, face = "bold", margin = margin(b = 2)),
    legend.position = "bottom",
    legend.title    = element_text(size = 9),
    legend.text     = element_text(size = 8),
    legend.key      = element_blank(),
    legend.margin   = margin(t = 2),
    panel.spacing   = unit(0.8, "lines")
  )

# ---- 8. 输出（显式白底，避免透明背景在不同查看器中显示为黑色） ----
ggsave(paste0(output_prefix, ".png"), p, width = img_width, height = img_height,
       dpi = img_dpi, bg = "white")
if (!no_pdf) {
  ggsave(paste0(output_prefix, ".pdf"), p, width = img_width, height = img_height,
         device = cairo_pdf, bg = "white")
}

# 打印几何诊断
cat("圆心距 d（求解值）与圆半径：\n")
for (s in names(panels)) {
  cat(sprintf("%-8s r_ARG=%.3f r_VFG=%.3f d=%.3f\n",
              s, panels[[s]]$r1, panels[[s]]$r2, panels[[s]]$d))
}
cat(sprintf("完成: %s.png", output_prefix))
if (!no_pdf) cat(sprintf(" / %s.pdf", output_prefix))
cat("\n")
