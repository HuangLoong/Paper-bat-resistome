#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =============================================================================
# NST_analysis.R — ARG/VFG/细菌群落组装 NST 分析 + 稳健性检验 + 绘图（通用）
#
# 目的: 计算标准化随机性比率（Normalized stochasticity ratio, tNST;
#       Ning et al. 2019 PNAS）评估群落组装中随机/确定性过程的主导性，
#       并对结果做留一法 + bootstrap 稳健性检验与组合图绘制
# 方法: microeco::trans_nullmodel -> NST::tNST
#       (相对丰度归一化, filter_thres=0.0001, bray + 丰度加权,
#        null model=PF(比例数据自动 Dirichlet), rand=1000, nworker=8, seed=123)
# 分阶段运行（--mode）:
#   run        各群落 tNST 计算 -> {群落}/NST_index_pair_grp.csv + NST_index_grp.csv
#   resampling 稳健性检验: 留一法(k-1 子采样) + 样本层次 bootstrap(B=1000) +
#              重点对比差异 CI + 森林图（--contrast_file 提供时）
#   figure     组合柱状图（三群落面板 + 显著性字母）+ 留一法点图
#   all        依次执行以上全部
# 输入:
#   --counts "ARG=file,VFG=file,Bacteria=file"（标签=计数表路径，逗号分隔;
#             仅 run/all 模式需要）
#   --metadata FILE（TSV: 样本行名 + Group 列; run/all 模式需要）
# 输出（output_dir 下）: 各群落子目录 + NST_resampling_*.csv/图 + NST_combined_barplot
# 环境: R（conda Rsoftware），microeco + NST + ggplot2 + dplyr + ggsci +
#       multcompView + ggrepel
#
# 用法示例:
#   Rscript NST_analysis.R --mode run \
#       --counts "ARG=subtype_counts.txt,VFG=VFG_counts.txt,Bacteria=species.txt" \
#       --metadata metadata.txt --output_dir ./NST
#   Rscript NST_analysis.R --mode resampling --output_dir ./NST
#   Rscript NST_analysis.R --mode figure --output_dir ./NST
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
mode_arg      <- get_arg("--mode", "all")            # run|resampling|figure|all
output_dir    <- get_arg("--output_dir", "./NST")
counts_arg    <- get_arg("--counts", "")
metadata_file <- get_arg("--metadata", "")
group_col     <- get_arg("--group_col", "Group")
contrast_file <- get_arg("--contrast_file", "")      # CSV: g1,g2,type（可选）
grp_order_arg <- get_arg("--groups", "")
filter_thres  <- as.numeric(get_arg("--filter_thres", "0.0001"))
rand_n        <- as.integer(get_arg("--rand", "1000"))
nworker_n     <- as.integer(get_arg("--nworker", "8"))
boot_B        <- as.integer(get_arg("--B", "1000"))
seed_n        <- as.integer(get_arg("--seed", "123"))
no_plot       <- "--no_plot" %in% argv
if (!mode_arg %in% c("run", "resampling", "figure", "all"))
  stop("--mode 仅支持 run|resampling|figure|all")
run_mode  <- mode_arg %in% c("run", "all")
res_mode  <- mode_arg %in% c("resampling", "all")
fig_mode  <- mode_arg %in% c("figure", "all")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 群落定义: 标签 = 目录名（由 --counts 对解析，或从已有子目录推断）
if (nzchar(counts_arg)) {
  specs <- strsplit(counts_arg, ",")[[1]]
  comms <- setNames(sub("=.*$", "", specs), sub("=.*$", "", specs))
  files <- sub("^.*=", "", specs)
  names(files) <- names(comms)
} else {
  subdirs <- list.dirs(output_dir, recursive = FALSE, full.names = FALSE)
  have <- subdirs[file.exists(file.path(output_dir, subdirs, "NST_index_pair_grp.csv"))]
  comms <- setNames(have, have)
  files <- character(0)
}
if (!length(comms)) stop("未找到群落定义（--counts 或已有输出子目录）")

if (nzchar(grp_order_arg)) {
  grp_order <- strsplit(grp_order_arg, "[[:space:]]+")[[1]]
} else {
  grp_order <- NULL   # 留空时按数据中出现顺序
}

# ==============================================================================
# 阶段 1: tNST 计算（每群落）
# ==============================================================================
if (run_mode) {
  if (!nzchar(counts_arg)) stop("run 模式需要 --counts")
  if (!file.exists(metadata_file)) stop(sprintf("metadata 不存在: %s", metadata_file))
  suppressPackageStartupMessages({ library(microeco); library(NST) })
  set.seed(seed_n)

  sample_table <- read.delim(metadata_file, header = TRUE, sep = "\t", row.names = 1)
  stopifnot(group_col %in% names(sample_table))

  for (tag in names(comms)) {
    otu_table <- read.delim(files[tag], header = TRUE, sep = "\t", row.names = 1,
                            check.names = FALSE)
    cat(sprintf("[%s] 原始维度: 特征 %d × 样本 %d\n",
                tag, nrow(otu_table), ncol(otu_table)))
    # 相对丰度归一化（列和 = 1）
    otu_table <- sweep(otu_table, 2, colSums(otu_table), "/")

    mt <- microtable$new(otu_table = otu_table, sample_table = sample_table)
    mt$tidy_dataset()
    t1 <- trans_nullmodel$new(mt, filter_thres = filter_thres)
    t1$cal_NST(method = "tNST", group = group_col, dist.method = "bray",
               abundance.weighted = TRUE, output.rand = TRUE, SES = TRUE,
               rand = rand_n, nworker = nworker_n)

    gdir <- file.path(output_dir, tag)
    dir.create(gdir, showWarnings = FALSE, recursive = TRUE)
    write.csv(t1$res_NST$index.pair.grp, file.path(gdir, "NST_index_pair_grp.csv"),
              row.names = FALSE)
    write.csv(t1$res_NST$index.grp, file.path(gdir, "NST_index_grp.csv"),
              row.names = FALSE)
    cat(sprintf("[%s] 完成; 组水平 NST:\n", tag))
    print(t1$res_NST$index.grp)
  }
}

# ==============================================================================
# 阶段 2: 稳健性检验（留一法 + bootstrap + 对比差异 CI）
# ==============================================================================
if (res_mode) {
  suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
  set.seed(seed_n)

  # 组顺序: 未指定时用第一个群落的组出现顺序
  if (is.null(grp_order)) {
    d0 <- read.csv(file.path(output_dir, comms[[1]], "NST_index_pair_grp.csv"))
    grp_order <- unique(d0$group)
  }

  # 重点梯度对比（可选 CSV: g1,g2,type）
  contrasts <- NULL
  if (nzchar(contrast_file)) {
    if (!file.exists(contrast_file)) stop(sprintf("对比文件不存在: %s", contrast_file))
    contrasts <- read.csv(contrast_file, stringsAsFactors = FALSE)
    stopifnot(all(c("g1", "g2", "type") %in% names(contrasts)))
  }

  jk_all <- list(); boot_all <- list(); diff_all <- list()

  for (tag in names(comms)) {
    d <- read.csv(file.path(output_dir, comms[[tag]], "NST_index_pair_grp.csv"))
    boot_means <- list()
    for (g in grp_order) {
      dg <- d[d$group == g, ]
      if (!nrow(dg)) next
      samp <- sort(unique(c(dg$name1, dg$name2)))
      m <- length(samp); np <- nrow(dg)
      i_idx <- match(dg$name1, samp); j_idx <- match(dg$name2, samp)
      nst <- dg$NST.ij.bray

      # 留一法: 逐一剔除样本后剩余样本对的均值
      loo <- sapply(seq_len(m), function(s) mean(nst[i_idx != s & j_idx != s]))
      jk_all[[paste(tag, g)]] <- data.frame(
        community = tag, group = g, m = m, n_pairs = np,
        obs_mean = mean(nst), loo_min = min(loo), loo_max = max(loo),
        loo_range = max(loo) - min(loo),
        loo_means = paste(round(loo, 3), collapse = "; "),
        stringsAsFactors = FALSE)

      # 样本层次 bootstrap（有放回，权重 = 抽中次数乘积 n_i*n_j）
      D <- matrix(sample(seq_len(m), boot_B * m, replace = TRUE), boot_B, m)
      wmat <- matrix(0, boot_B, np)
      for (k in seq_len(np))
        wmat[, k] <- rowSums(D == i_idx[k]) * rowSums(D == j_idx[k])
      wtot <- rowSums(wmat)
      bm <- rowSums(wmat * matrix(nst, boot_B, np, byrow = TRUE)) / wtot
      bm[wtot == 0] <- NA
      boot_means[[g]] <- bm
      p_two <- 2 * min(mean(bm < 0.5, na.rm = TRUE), mean(bm > 0.5, na.rm = TRUE))
      boot_all[[paste(tag, g)]] <- data.frame(
        community = tag, group = g, m = m, obs_mean = mean(nst),
        boot_mean = mean(bm, na.rm = TRUE), boot_sd = sd(bm, na.rm = TRUE),
        ci_lo = quantile(bm, 0.025, na.rm = TRUE),
        ci_hi = quantile(bm, 0.975, na.rm = TRUE),
        p_vs_0.5 = p_two, n_na = sum(is.na(bm)), stringsAsFactors = FALSE)
    }

    # 重点对比的 bootstrap 差异 CI（同轮迭代相减）
    if (!is.null(contrasts)) for (r in seq_len(nrow(contrasts))) {
      g1 <- contrasts$g1[r]; g2 <- contrasts$g2[r]
      if (!g1 %in% names(boot_means) || !g2 %in% names(boot_means)) next
      b1 <- boot_means[[g1]]; b2 <- boot_means[[g2]]
      diff_b <- b1 - b2
      obs_diff <- mean(d[d$group == g1, "NST.ij.bray"]) -
                  mean(d[d$group == g2, "NST.ij.bray"])
      diff_all[[paste(tag, r)]] <- data.frame(
        community = tag, comparison = paste0(g1, " - ", g2),
        type = contrasts$type[r], obs_diff = obs_diff,
        ci_lo = quantile(diff_b, 0.025, na.rm = TRUE),
        ci_hi = quantile(diff_b, 0.975, na.rm = TRUE),
        emp_p = 2 * min(mean(diff_b <= 0, na.rm = TRUE),
                        mean(diff_b >= 0, na.rm = TRUE)),
        n_na = sum(is.na(diff_b)), stringsAsFactors = FALSE)
    }
  }

  jk_tbl <- bind_rows(jk_all)
  boot_tbl <- bind_rows(boot_all)
  diff_tbl <- if (length(diff_all)) bind_rows(diff_all) else NULL

  write.csv(jk_tbl, file.path(output_dir, "NST_resampling_jackknife.csv"), row.names = FALSE)
  write.csv(boot_tbl, file.path(output_dir, "NST_resampling_bootstrap.csv"), row.names = FALSE)
  if (!is.null(diff_tbl))
    write.csv(diff_tbl, file.path(output_dir, "NST_resampling_diff_CI.csv"), row.names = FALSE)

  cat("===== 留一法结果 =====\n")
  print(jk_tbl[, c("community", "group", "obs_mean", "loo_min", "loo_max", "loo_range")],
        row.names = FALSE)

  # 差异 CI 森林图
  if (!is.null(diff_tbl) && !no_plot) {
    diff_tbl$community <- factor(diff_tbl$community, levels = names(comms))
    diff_tbl$comparison <- factor(diff_tbl$comparison, levels = unique(diff_tbl$comparison))
    diff_tbl$type <- factor(diff_tbl$type, levels = unique(diff_tbl$type))
    n_type <- length(levels(diff_tbl$type))
    type_cols <- setNames(hcl.colors(max(n_type, 3), "Viridis")[seq_len(n_type)],
                          levels(diff_tbl$type))

    p <- ggplot(diff_tbl, aes(x = obs_diff, y = comparison, color = type)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
      geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.25, linewidth = 0.7) +
      geom_point(size = 2.2, shape = 16) +
      facet_grid(community ~ ., scales = "free_y", space = "free_y") +
      scale_color_manual(values = type_cols) +
      labs(x = "Bootstrap difference in group-level tNST (95% CI)",
           y = "", color = "Contrast type",
           caption = sprintf("Sample-level bootstrap (B = %d, with replacement). Dashed line: zero difference.",
                             boot_B)) +
      theme_bw() +
      theme(strip.text = element_text(face = "bold", size = 12, color = "black"),
            axis.text = element_text(size = 10, color = "black"),
            axis.title = element_text(size = 12, color = "black"),
            legend.text = element_text(size = 10),
            legend.title = element_text(size = 11),
            plot.caption = element_text(hjust = 0, size = 9),
            legend.position = "bottom")
    ggsave(file.path(output_dir, "NST_resampling_diff_forest.pdf"), plot = p,
           width = 8, height = 8)
    ggsave(file.path(output_dir, "NST_resampling_diff_forest.png"), plot = p,
           width = 8, height = 8, dpi = 300)
    cat("森林图已保存: NST_resampling_diff_forest.pdf / .png\n")
  }
}

# ==============================================================================
# 阶段 3: 组合柱状图 + 留一法点图
# ==============================================================================
if (fig_mode) {
  suppressPackageStartupMessages({
    library(ggplot2); library(dplyr); library(ggsci); library(multcompView)
  })

  if (is.null(grp_order)) {
    d0 <- read.csv(file.path(output_dir, comms[[1]], "NST_index_pair_grp.csv"))
    grp_order <- unique(d0$group)
  }

  # ---- 3.1 汇总三个群落的样本对数据 ----
  pairs_all <- bind_rows(lapply(names(comms), function(tag) {
    d <- read.csv(file.path(output_dir, comms[[tag]], "NST_index_pair_grp.csv"),
                  check.names = FALSE)
    d$community <- comms[[tag]]
    d
  }))
  pairs_all$community <- factor(pairs_all$community, levels = unname(comms))
  pairs_all$group <- factor(pairs_all$group, levels = grp_order)

  n_samp <- as.data.frame(table(pairs_all$group[pairs_all$community == comms[[1]]]))
  names(n_samp) <- c("group", "n")
  n_samp_v <- setNames(n_samp$n, n_samp$group)

  summ_all <- list(); kw_all <- list()
  for (tag in names(comms)) {
    d <- pairs_all[pairs_all$community == comms[[tag]], ]
    s <- d %>% group_by(group) %>%
      summarise(n_pairs = n(), mean_NST = mean(NST.ij.bray),
                sd_NST = sd(NST.ij.bray), pt_max = max(NST.ij.bray),
                .groups = "drop")
    s$community <- comms[[tag]]
    kw <- kruskal.test(NST.ij.bray ~ group, data = d)
    cat(sprintf("[%s] Kruskal-Wallis: chi2=%.1f, df=%d, p=%.3e\n",
                comms[[tag]], kw$statistic, kw$parameter, kw$p.value))
    kw_all[[tag]] <- data.frame(community = comms[[tag]],
                                chi2 = as.numeric(kw$statistic),
                                df = as.numeric(kw$parameter),
                                p.value = as.numeric(kw$p.value))
    pwt <- pairwise.wilcox.test(d$NST.ij.bray, as.character(d$group),
                                p.adjust.method = "fdr")
    grps <- sort(unique(as.character(d$group)))
    cmb <- combn(grps, 2)
    pvals <- pwt$p.value[cbind(cmb[2, ], cmb[1, ])]
    pmat <- matrix(1, length(grps), length(grps), dimnames = list(grps, grps))
    pmat[cbind(cmb[1, ], cmb[2, ])] <- pvals
    pmat[cbind(cmb[2, ], cmb[1, ])] <- pvals
    cld <- multcompLetters(pmat, compare = "<", threshold = 0.05, Letters = letters)
    s$letter <- cld$Letters[as.character(s$group)]
    s$letter_y <- pmin(pmax(s$mean_NST + s$sd_NST, s$pt_max) + 0.05, 1.33)
    s$n_samp <- n_samp_v[as.character(s$group)]
    summ_all[[tag]] <- s
  }
  summ_all <- bind_rows(summ_all)
  summ_all$community <- factor(summ_all$community, levels = unname(comms))
  summ_all$group <- factor(summ_all$group, levels = grp_order)
  summ_all$group_n <- paste0(summ_all$group, "\n(n=", summ_all$n_samp, ")")

  note_tbl <- data.frame(
    community = factor(unname(comms), levels = unname(comms)),
    label = "Pairwise Wilcoxon rank-sum test, FDR-adjusted; different letters: P < 0.05")

  if (!no_plot) {
    p <- ggplot(summ_all, aes(x = group, y = mean_NST, fill = group)) +
      geom_jitter(data = pairs_all, inherit.aes = FALSE,
                  aes(x = group, y = NST.ij.bray),
                  width = 0.28, alpha = 0.35, size = 1.2, color = "grey25") +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40") +
      geom_col(width = 0.5, color = "black", linewidth = 0.3) +
      geom_errorbar(aes(ymin = pmax(mean_NST - sd_NST, 0), ymax = mean_NST + sd_NST),
                    width = 0.18, linewidth = 0.35) +
      geom_text(aes(y = letter_y, label = letter), size = 4.5, fontface = "bold",
                color = "black") +
      geom_text(data = note_tbl, inherit.aes = FALSE,
                aes(x = Inf, y = Inf, label = label),
                hjust = 1.05, vjust = 1.6, size = 3.8, color = "black") +
      facet_grid(community ~ ., scales = "fixed") +
      scale_y_continuous(limits = c(-0.4, 1.35), expand = expansion(mult = c(0, 0.01)),
                         breaks = seq(0, 1, 0.25)) +
      scale_x_discrete(labels = setNames(summ_all$group_n, summ_all$group)) +
      scale_fill_npg() +
      labs(y = "Normalized stochasticity ratio (tNST)", x = "") +
      theme(legend.position = "none",
            panel.grid = element_blank(),
            strip.text = element_text(face = "bold", size = 14, color = "black"),
            strip.background = element_rect(fill = "grey90"),
            axis.text.x = element_text(angle = 0, size = 9.5, color = "black"),
            axis.text.y = element_text(size = 12, color = "black"),
            axis.title.y = element_text(size = 14, color = "black"))
    ggsave(file.path(output_dir, "NST_combined_barplot.pdf"), plot = p,
           width = 6.5, height = 9)
    ggsave(file.path(output_dir, "NST_combined_barplot.png"), plot = p,
           width = 6.5, height = 9, dpi = 300)
  }
  write.csv(bind_rows(kw_all), file.path(output_dir, "NST_kruskal_test.csv"),
            row.names = FALSE)

  # ---- 3.2 留一法点图 ----
  if (!no_plot) {
    suppressPackageStartupMessages(library(ggrepel))
    loo_all <- list()
    for (tag in names(comms)) {
      d <- read.csv(file.path(output_dir, comms[[tag]], "NST_index_pair_grp.csv"))
      for (g in grp_order) {
        dg <- d[d$group == g, ]
        if (!nrow(dg)) next
        samp <- sort(unique(c(dg$name1, dg$name2)))
        i_idx <- match(dg$name1, samp); j_idx <- match(dg$name2, samp)
        nst <- dg$NST.ij.bray
        obs <- mean(nst)
        loo <- sapply(seq_along(samp), function(s) mean(nst[i_idx != s & j_idx != s]))
        loo_all[[paste(tag, g)]] <- data.frame(
          community = comms[[tag]], group = g, removed = samp,
          loo_mean = loo, obs_mean = obs,
          cross_flip = (loo > 0.5) != (obs > 0.5), stringsAsFactors = FALSE)
      }
    }
    loo_df <- bind_rows(loo_all)
    loo_df$community <- factor(loo_df$community, levels = unname(comms))
    loo_df$group <- factor(loo_df$group, levels = grp_order)
    loo_df$pt_type <- ifelse(loo_df$cross_flip, "cross", "loo")

    p2 <- ggplot() +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40") +
      geom_jitter(data = loo_df[loo_df$pt_type == "loo", ],
                  aes(group, loo_mean), width = 0.18, alpha = 0.6,
                  size = 1.6, color = "grey30", shape = 16) +
      geom_point(data = loo_df[loo_df$pt_type == "cross", ],
                 aes(group, loo_mean), color = "#C0392B", size = 2.2, shape = 16) +
      geom_point(data = unique(loo_df[, c("community", "group", "obs_mean")]),
                 aes(group, obs_mean), color = "#0072B5", size = 2.6, shape = 18) +
      geom_text_repel(data = loo_df[loo_df$pt_type == "cross", ],
                      aes(group, loo_mean, label = removed),
                      color = "#C0392B", size = 3) +
      facet_grid(community ~ ., scales = "free_y") +
      labs(y = "Group-level tNST (leave-one-out mean)", x = "",
           caption = "Grey points: leave-one-out means (one sample removed); blue diamonds: full-data group mean;\nred points: leave-one-out mean crosses the NST = 0.5 boundary.") +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 9),
            strip.text = element_text(face = "bold"),
            legend.position = "none",
            plot.caption = element_text(hjust = 0, size = 9))
    ggsave(file.path(output_dir, "NST_resampling_jackknife.pdf"), plot = p2,
           width = 8, height = 9)
    ggsave(file.path(output_dir, "NST_resampling_jackknife.png"), plot = p2,
           width = 8, height = 9, dpi = 300)
    cat("组合图与留一法点图已保存\n")
  }
}

cat("NST 分析完成。输出目录:", output_dir, "\n")
