#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Strain_ARG_VFG_correlation.py — 菌株-ARG/VFG 共丰度关联分析（通用）

目的: 计算菌株相对丰度与 ARG 亚型 / VFG 基因丰度的 Spearman 相关，
      BH-FDR 校正后筛选显著关联对，并汇总同时与 ARG 和 VFG 显著相关的菌株
阈值（默认与论文最终版一致）:
  |Spearman rho| >= 0.8；q值_BH < 0.01；
  菌株平均细菌内相对丰度 >= 0.01%；ARG/VFG 特征非零样本数 >= 5
方法: 秩标准化后矩阵乘（向量化 Spearman）-> t 分布近似 p 值 -> BH 校正

输入（均为 特征×样本 的 TSV 丰度矩阵，样本列须一致）:
  strain 表: 菌株相对丰度（%，菌株内归一化）
  ARG 表:   ARG 亚型丰度
  VFG 表:   VFG 基因丰度
输出:
  {prefix}_strain_ARG_significant_pairs.tsv    菌株×ARG 显著关联对
  {prefix}_strain_VFG_significant_pairs.tsv    菌株×VFG 显著关联对
  {prefix}_strains_correlated_both_ARG_VFG.tsv 同时显著相关的菌株汇总
依赖: python3 + numpy + pandas + scipy

用法示例:
  python3 Strain_ARG_VFG_correlation.py \
      --strain strain_abundance_matrix_norm_bacteria.tsv \
      --arg ARG_subtype.txt --vfg VFG_gene.txt \
      --output_dir ./ --prefix strain \
      --r_thresh 0.8 --q_thresh 0.01 --min_mean_ab 0.01 --min_prev 5
"""

import argparse
import sys

import numpy as np
import pandas as pd
from scipy import stats


def spearman_matrix(A, B):
    """向量化 Spearman 相关矩阵: A(行=特征) × B(行=特征) -> 相关系数矩阵"""
    Ar = A.rank(axis=1).values
    Br = B.rank(axis=1).values
    ZA = (Ar - Ar.mean(1, keepdims=True)) / Ar.std(1, keepdims=True)
    ZB = (Br - Br.mean(1, keepdims=True)) / Br.std(1, keepdims=True)
    n = A.shape[1]
    return np.clip((ZA @ ZB.T) / (n - 1), -1 + 1e-15, 1 - 1e-15)


def p_from_r(R, n):
    """由相关系数与样本数近似 p 值（t 分布双尾）"""
    t = R * np.sqrt((n - 2) / (1 - R**2))
    return 2 * stats.t.sf(np.abs(t), n - 2)


def bh(p):
    """Benjamini-Hochberg FDR 校正（向量化）"""
    p = p.ravel()
    idx = np.argsort(p)
    qs = np.minimum.accumulate((p[idx] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    q = np.empty(len(p))
    q[idx] = qs
    return np.minimum(q, 1.0).reshape(-1)


def main():
    ap = argparse.ArgumentParser(description="菌株-ARG/VFG 共丰度关联分析（通用）")
    ap.add_argument("--strain", required=True, help="菌株丰度矩阵（TSV: 菌株×样本）")
    ap.add_argument("--arg", required=True, help="ARG 亚型丰度矩阵（TSV: 亚型×样本）")
    ap.add_argument("--vfg", required=True, help="VFG 基因丰度矩阵（TSV: 基因×样本）")
    ap.add_argument("--output_dir", default=".", help="输出目录（默认: ./）")
    ap.add_argument("--prefix", default="strain", help="输出文件名前缀（默认: strain）")
    ap.add_argument("--r_thresh", type=float, default=0.8, help="|rho| 阈值（默认: 0.8）")
    ap.add_argument("--q_thresh", type=float, default=0.01, help="q值_BH 显著性阈值（默认: 0.01）")
    ap.add_argument("--min_mean_ab", type=float, default=0.01,
                    help="菌株平均相对丰度阈值 %%（默认: 0.01）")
    ap.add_argument("--min_prev", type=int, default=5,
                    help="特征非零样本数阈值（默认: 5）")
    args = ap.parse_args()

    # ---- 读入三个矩阵（样本列须一致） ----
    strain = pd.read_csv(args.strain, sep="\t", index_col=0)
    arg = pd.read_csv(args.arg, sep="\t", index_col=0)
    vfg = pd.read_csv(args.vfg, sep="\t", index_col=0)

    common = strain.columns.intersection(arg.columns).intersection(vfg.columns)
    if len(common) == 0:
        sys.exit("错误: 三个矩阵无共同样本列")
    if len(common) < len(strain.columns):
        print(f"警告: 样本列不完全一致，取共同 {len(common)} 个样本", file=sys.stderr)
    strain, arg, vfg = strain[common], arg[common], vfg[common]

    n = strain.shape[1]
    mean_ab = strain.mean(axis=1)
    prev = (strain > 0).sum(axis=1)

    # ---- 过滤: 菌株平均丰度 + 特征检出样本数 ----
    strain_s = strain[mean_ab >= args.min_mean_ab]
    arg_f = arg[(arg > 0).sum(axis=1) >= args.min_prev]
    vfg_f = vfg[(vfg > 0).sum(axis=1) >= args.min_prev]
    print(f"菌株: 平均丰度>={args.min_mean_ab}% 的 {len(strain_s)} 个（全部 {len(strain)}）"
          f" | ARG 特征 {len(arg_f)} | VFG 特征 {len(vfg_f)} | n={n} 样本")

    # ---- 扫描函数: 相关矩阵 -> 筛选显著对 ----
    def scan(feat, fname, tag):
        R = spearman_matrix(strain_s, feat)
        P = p_from_r(R, n)
        Q = bh(P.copy()).reshape(R.shape)
        ii, jj = np.where((Q < args.q_thresh) & (np.abs(R) >= args.r_thresh))
        out = pd.DataFrame({
            "Strain": strain_s.index.values[ii],
            "Feature": feat.index.values[jj],
            "rho": R[ii, jj],
            "p_value": P[ii, jj],
            "q_value_BH": Q[ii, jj],
            "strain_mean_abundance_pct": mean_ab[strain_s.index.values[ii]].values,
            "strain_prevalence": prev[strain_s.index.values[ii]].values,
        }).sort_values(["Strain", "q_value_BH"])
        out.to_csv(f"{args.output_dir}/{args.prefix}_{fname}", sep="\t", index=False)
        print(f"{tag}: 显著关联对 {len(out)}，涉及菌株 {out['Strain'].nunique()}")
        return out

    pa = scan(arg_f, "strain_ARG_significant_pairs.tsv", "菌株×ARG")
    pv = scan(vfg_f, "strain_VFG_significant_pairs.tsv", "菌株×VFG")

    # ---- 同时与 ARG 和 VFG 显著相关的菌株 ----
    sa, sv = set(pa["Strain"]), set(pv["Strain"])
    both = sorted(sa & sv)
    n_arg = pa.groupby("Strain").size()
    n_vfg = pv.groupby("Strain").size()
    inter = pd.DataFrame({
        "n_ARG_correlations": n_arg[list(both)],
        "n_VFG_correlations": n_vfg[list(both)],
    })
    inter["total"] = inter.sum(axis=1)
    inter = inter.sort_values("total", ascending=False)
    inter.to_csv(f"{args.output_dir}/{args.prefix}_strains_correlated_both_ARG_VFG.tsv",
                 sep="\t")

    print(f"\n仅 ARG: {len(sa - sv)}, 仅 VFG: {len(sv - sa)}, 同时相关: {len(both)}")
    if len(inter):
        print("TOP10 同时相关菌株:")
        for s in inter.head(10).index:
            print(f"  {s:36s} ARG={inter.loc[s, 'n_ARG_correlations']:4d} "
                  f"VFG={inter.loc[s, 'n_VFG_correlations']:4d} "
                  f"丰度={mean_ab[s]:.3f}%")


if __name__ == "__main__":
    main()
