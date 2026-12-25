#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# =============================================================================
# Cooccurrence_network_analysis.R — 细菌属共现网络分析 + 留一法稳健性检验（通用）
#
# 目的: 基于特征丰度表构建共现网络（Spearman 相关 + BH 校正阈值筛选），
#       计算网络拓扑参数（模块/中心性/Zi-Pi 角色），并用留一法（Leave-one-out）
#       评估网络对单一样本扰动的稳健性
# 阈值（默认与论文一致）:
#   1. 低丰度过滤: 至少一个样本中相对丰度 >= 0.1%（--abun_thresh 0.001）
#   2. 相关性阈值: Spearman |rho| > 0.8（--rho_thresh）
#   3. 显著性阈值: BH 校正后 p < 0.01（--p_thresh）
# 输入:
#   abundance 表（TSV）: 行 = 特征（属/基因），列 = 样本
#   taxonomy 表（可选 CSV）: 首列为特征名，含 phylum 列时写入节点属性
# 输出（output_dir 下）:
#   [network]  cor.matrix.csv / net.graphml / network.edge_list.csv / network.node_list.csv
#   [topology] network-node.csv / network-edge.csv / network_factor.csv
#   [loo]      robustness_leaveoneout_rounds.csv / _edges.csv / _nodes.csv / _summary.csv
# 方法要点:
#   - 相似性网络: 边权重 = |rho|，correlation 列保留符号（正红/负蓝）
#   - igraph 2.x 的距离类指标（介数/接近/直径）统一在无权副本上计算
#   - Zi/Pi 按 Olesen et al. 2007 标准公式直接计算（不依赖第三方包）;
#     角色阈值: Zi>=2.5、Pi>=0.62
#   - 留一法: 每轮去掉 1 个样本按相同阈值重建网络, 统计参考网络边/节点保留率、
#     Jaccard、最大组分、模块度（含完整数据参考基线）
# 环境: R（conda Rsoftware），Hmisc + igraph
#       本服务器附加库路径: /disk/long1996/Rlibs（脚本自动尝试加入）
#
# 用法示例:
#   Rscript Cooccurrence_network_analysis.R \
#       --abundance Bacteria_genus.txt --taxonomy tax.csv \
#       --output_dir ./network --mode all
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
taxonomy_file  <- get_arg("--taxonomy", "")
output_dir     <- get_arg("--output_dir", "./network")
mode_arg       <- get_arg("--mode", "all")          # all|network|topology|loo
rho_thres      <- as.numeric(get_arg("--rho_thresh", "0.8"))
p_thres        <- as.numeric(get_arg("--p_thresh", "0.01"))
abun_thres     <- as.numeric(get_arg("--abun_thresh", "0.001"))
seed_n         <- as.integer(get_arg("--seed", "123"))
if (!file.exists(abundance_file)) stop(sprintf("输入文件不存在: %s", abundance_file))
if (!mode_arg %in% c("all", "network", "topology", "loo"))
  stop("--mode 仅支持 all|network|topology|loo")
run_network <- mode_arg %in% c("all", "network")
run_topology <- mode_arg %in% c("all", "topology")
run_loo <- mode_arg %in% c("all", "loo")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 加载依赖（Hmisc/igraph 可能装在附加库路径）
if (!requireNamespace("Hmisc", quietly = TRUE) && dir.exists("/disk/long1996/Rlibs"))
  .libPaths(c("/disk/long1996/Rlibs", .libPaths()))
suppressPackageStartupMessages({ library(Hmisc); library(igraph) })

# ==============================================================================
# 步骤 1: 相关性共现网络
# ==============================================================================
build_network <- function(mat) {
  # 相对丰度（按样本归一化）
  mat2 <- apply(mat, 2, function(x) x / sum(x))
  # 低丰度过滤: 至少一个样本相对丰度 >= 阈值
  mat3 <- mat2[apply(mat2, 1, max) >= abun_thres, , drop = FALSE]
  if (nrow(mat3) < 2) return(list(g = NULL, kept = rownames(mat3)))
  # Spearman 相关（Hmisc rcorr）
  corr <- rcorr(t(mat3), type = "spearman")
  r <- corr$r; p <- corr$P
  p_adj <- p.adjust(p, method = "BH")
  keep <- p_adj < p_thres & abs(r) > rho_thres
  keep[is.na(keep)] <- FALSE                      # 对角线自相关置 FALSE
  r[!keep] <- 0
  # 加权无向网络（0 表示无边）
  g <- graph_from_adjacency_matrix(r, mode = "undirected", weighted = TRUE, diag = FALSE)
  g <- simplify(g, remove.loops = TRUE)
  g <- delete_vertices(g, names(degree(g)[degree(g) == 0]))
  list(g = g, kept = rownames(mat3), r_mat = r)
}

if (run_network) {
  otu1 <- read.delim(abundance_file, row.names = 1, check.names = FALSE)
  cat("输入特征数:", nrow(otu1), "；样本数:", ncol(otu1), "\n")

  net <- build_network(otu1)
  g <- net$g
  if (is.null(g)) stop("低丰度过滤后特征数不足，无法构建网络")
  cat("低丰度过滤后保留特征数:", nrow(net$r_mat), "\n")
  cat("网络节点数:", vcount(g), "；边数:", ecount(g),
      "；正相关边:", sum(E(g)$correlation > 0),
      "；负相关边:", sum(E(g)$correlation < 0), "\n")

  # 筛选后相关系数矩阵
  write.csv(data.frame(net$r_mat, check.names = FALSE),
            file.path(output_dir, "cor.matrix.csv"))

  # 边属性: weight = |rho|（布局/拓扑用），correlation 保留符号，颜色/宽度随导出
  E(g)$correlation <- E(g)$weight
  E(g)$weight <- abs(E(g)$weight)
  E(g)$color <- ifelse(E(g)$correlation > 0, "#C62828", "#1565C0")
  E(g)$width <- E(g)$weight * 2.5

  # 节点属性: 丰度（原始丰度和的 log10 缩放）+ 可选门分类
  data.spot <- rowSums(otu1)
  V(g)$size <- log10(data.spot[V(g)$name] + 1) * 2.5
  V(g)$abundance <- data.spot[V(g)$name]
  has_tax <- nzchar(taxonomy_file) && file.exists(taxonomy_file)
  if (has_tax) {
    tax <- read.csv(taxonomy_file, row.names = 1, check.names = FALSE)
    tax[tax == ""] <- "unassigned"
    V(g)$phylum <- as.character(tax[V(g)$name, "phylum"])
  }

  write_graph(g, file.path(output_dir, "net.graphml"), format = "graphml")

  edge <- as_edgelist(g)
  edge_list <- data.frame(source = edge[, 1], target = edge[, 2],
                          weight = E(g)$weight,
                          correlation = E(g)$correlation)
  write.csv(edge_list, file.path(output_dir, "network.edge_list.csv"), row.names = FALSE)

  node_list <- data.frame(label = names(V(g)),
                          abundance = data.spot[names(V(g))],
                          degree = degree(g), check.names = FALSE)
  if (has_tax) node_list$phylum <- V(g)$phylum
  write.csv(node_list, file.path(output_dir, "network.node_list.csv"), row.names = FALSE)
  cat("步骤1完成: 相关矩阵、graphml、边列表、节点列表已输出\n")
} else if (run_topology || run_loo) {
  # 后续模式需要 network.edge_list.csv（LOO）或 net.graphml（拓扑）
  otu1 <- read.delim(abundance_file, row.names = 1, check.names = FALSE)
}

# ==============================================================================
# 步骤 2: 网络拓扑参数
# ==============================================================================
if (run_topology) {
  g <- read_graph(file.path(output_dir, "net.graphml"), format = "graphml")
  # 注意: 不要用 simplify()！igraph 2.x 的 simplify 会丢弃 weight 以外的边属性
  cat("拓扑: 节点", vcount(g), "边", ecount(g),
      "正相关", sum(E(g)$correlation > 0), "负相关", sum(E(g)$correlation < 0), "\n")

  set.seed(seed_n)
  cl <- cluster_fast_greedy(g, weights = E(g)$weight)
  mod <- membership(cl)
  cat("模块数:", max(mod), "\n")

  # igraph 2.x 的距离类函数默认把 weight 当边长度（负权重报错），
  # 直径/路径/介数/接近中心性统一在无权副本上计算
  g_unw <- delete_edge_attr(g, "weight")
  V(g)$degree <- degree(g)
  V(g)$weight_degree <- strength(g, weights = E(g)$weight)
  V(g)$closeness_centrality <- closeness(g_unw)
  V(g)$betweenness_centrality <- betweenness(g_unw)
  V(g)$eigenvector_centrality <- eigen_centrality(g, weights = E(g)$weight)$vector

  # Zi / Pi（Olesen et al. 2007 标准公式）
  A <- as_adjacency_matrix(g, attr = "weight", sparse = FALSE)
  ki <- rowSums(A)
  Zi <- Pi <- numeric(vcount(g))
  mods <- sort(unique(mod))
  for (m in mods) {
    idx <- which(mod == m)
    ki_T <- rowSums(A[idx, idx, drop = FALSE])
    s <- sd(ki_T)
    Zi[idx] <- if (!is.na(s) && s > 0) (ki_T - mean(ki_T)) / s else 0
  }
  for (v in seq_len(vcount(g))) {
    parts <- sapply(mods, function(m) sum(A[v, which(mod == m)]))
    Pi[v] <- if (ki[v] > 0) 1 - sum((parts / ki[v])^2) else 0
  }
  taxa_roles <- ifelse(Zi >= 2.5 & Pi >= 0.62, "Network hubs",
                ifelse(Zi >= 2.5 & Pi <  0.62, "Module hubs",
                ifelse(Zi <  2.5 & Pi >= 0.62, "Connectors", "Peripherals")))

  node_list <- data.frame(
    Id = V(g)$name, Label = V(g)$name, abundance = V(g)$abundance,
    degree = V(g)$degree, weight_degree = V(g)$weight_degree,
    closeness_centrality = V(g)$closeness_centrality,
    betweenness_centrality = V(g)$betweenness_centrality,
    eigenvector_centrality = V(g)$eigenvector_centrality,
    module = mod, Zi = Zi, Pi = Pi, taxa_roles = taxa_roles,
    check.names = FALSE)
  write.csv(node_list, file.path(output_dir, "network-node.csv"), row.names = FALSE)
  cat("节点角色统计:\n"); print(table(taxa_roles))

  edge <- as_edgelist(g)
  edge_list <- data.frame(
    Source = edge[, 1], Target = edge[, 2],
    weight = E(g)$weight, correlation = E(g)$correlation,
    betweenness_centrality = edge_betweenness(g_unw), check.names = FALSE)
  write.csv(edge_list, file.path(output_dir, "network-edge.csv"), row.names = FALSE)

  network_factor <- data.frame(
    nodes_num = vcount(g), edges_num = ecount(g),
    positive.cor_num = sum(E(g)$correlation > 0),
    negative.cor_num = sum(E(g)$correlation < 0),
    average_degree = mean(degree(g)),
    average_weight_degree = mean(strength(g, weights = E(g)$weight)),
    average_path_length = mean_distance(g_unw, directed = FALSE),
    network_diameter = diameter(g_unw, directed = FALSE),
    network_density = edge_density(g),
    clustering_coefficient = transitivity(g_unw),
    betweenness_centralization = centr_betw(g_unw)$centralization,
    modularity = modularity(g, mod),
    modules_num = max(mod),
    check.names = FALSE)
  write.csv(network_factor, file.path(output_dir, "network_factor.csv"), row.names = FALSE)
  cat("步骤2完成: 节点/边/网络级拓扑参数已输出\n")
}

# ==============================================================================
# 步骤 3: 留一法稳健性检验
# ==============================================================================
if (run_loo) {
  ref_edge <- read.csv(file.path(output_dir, "network.edge_list.csv"),
                       check.names = FALSE)
  norm_pair <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "||")
  ref_pairs <- norm_pair(ref_edge$source, ref_edge$target)
  ref_nodes <- unique(c(ref_edge$source, ref_edge$target))
  samples <- colnames(otu1)
  n <- length(samples)
  cat("留一法: 样本数", n, "；参考网络: 节点", length(ref_nodes),
      "边", length(ref_pairs), "\n")

  # 重建函数: 与正式分析完全相同的阈值
  build_edges <- function(mat) {
    net <- build_network(mat)
    if (is.null(net$g) || ecount(net$g) == 0)
      return(list(edges = character(0), nodes = character(0), g = NULL))
    ed <- as_edgelist(net$g)
    list(edges = norm_pair(ed[, 1], ed[, 2]), nodes = V(net$g)$name, g = net$g)
  }

  edge_ret <- matrix(0, nrow = length(ref_pairs), ncol = n,
                     dimnames = list(ref_pairs, samples))
  node_ret <- matrix(0, nrow = nrow(otu1), ncol = n,
                     dimnames = list(rownames(otu1), samples))
  loo_stats <- data.frame()
  for (i in seq_len(n)) {
    out <- build_edges(otu1[, -i, drop = FALSE])
    edge_ret[, i] <- as.integer(ref_pairs %in% out$edges)
    node_ret[, i] <- as.integer(rownames(otu1) %in% out$nodes)
    overlap <- sum(ref_pairs %in% out$edges)
    if (!is.null(out$g)) {
      max_comp <- max(components(out$g)$csize)
      set.seed(seed_n)
      modu <- modularity(out$g, membership(cluster_fast_greedy(
        out$g, weights = abs(E(out$g)$weight))), weights = abs(E(out$g)$weight))
    } else { max_comp <- 0; modu <- NA }
    loo_stats <- rbind(loo_stats, data.frame(
      removed_sample = samples[i],
      nodes = length(out$nodes), edges = length(out$edges), overlap = overlap,
      jaccard = round(overlap / (length(ref_pairs) + length(out$edges) - overlap), 4),
      max_component = max_comp, modularity = round(modu, 4),
      stringsAsFactors = FALSE))
  }

  # 参考基线: 完整数据按相同流程重建
  ref_full <- build_edges(otu1)
  if (!is.null(ref_full$g)) {
    set.seed(seed_n)
    ref_modu <- modularity(ref_full$g,
      membership(cluster_fast_greedy(ref_full$g, weights = abs(E(ref_full$g)$weight))),
      weights = abs(E(ref_full$g)$weight))
    loo_stats <- rbind(loo_stats, data.frame(
      removed_sample = "Reference", nodes = length(ref_full$nodes),
      edges = length(ref_full$edges), overlap = length(ref_full$edges),
      jaccard = 1, max_component = max(components(ref_full$g)$csize),
      modularity = round(ref_modu, 4), stringsAsFactors = FALSE))
  }
  cat("各轮重建情况（含参考基线）:\n"); print(loo_stats, row.names = FALSE)
  write.csv(loo_stats, file.path(output_dir, "robustness_leaveoneout_rounds.csv"),
            row.names = FALSE)

  # 边级稳健性
  ret <- rowSums(edge_ret)
  edge_out <- data.frame(
    source = ref_edge$source, target = ref_edge$target,
    correlation = ref_edge$correlation, retention = ret,
    retained_rounds = apply(edge_ret, 1,
                            function(x) paste(samples[as.logical(x)], collapse = ";")),
    check.names = FALSE)
  write.csv(edge_out, file.path(output_dir, "robustness_leaveoneout_edges.csv"),
            row.names = FALSE)
  cat("\n边保留轮数分布:\n"); print(table(ret))

  # 节点级稳健性
  node_out <- data.frame(
    label = rownames(otu1), retention = rowSums(node_ret),
    retained_rounds = apply(node_ret, 1,
                            function(x) paste(samples[as.logical(x)], collapse = ";")),
    check.names = FALSE)
  node_out <- node_out[node_out$label %in% ref_nodes, ]
  write.csv(node_out, file.path(output_dir, "robustness_leaveoneout_nodes.csv"),
            row.names = FALSE)
  cat("\n节点保留轮数分布:\n"); print(table(node_out$retention))

  # 稳健性汇总
  summary_tab <- data.frame(
    metric = c("mean_edge_retention_rate", "mean_node_retention_rate",
               "mean_jaccard", "n_rounds"),
    value = c(round(mean(ret / n), 4),
              round(mean(node_out$retention / n), 4),
              round(mean(loo_stats$jaccard[loo_stats$removed_sample != "Reference"]), 4),
              n),
    stringsAsFactors = FALSE)
  write.csv(summary_tab, file.path(output_dir, "robustness_leaveoneout_summary.csv"),
            row.names = FALSE)
  print(summary_tab)
  cat("步骤3完成: 留一法稳健性结果已输出\n")
}

cat("共现网络分析完成。输出目录:", output_dir, "\n")
