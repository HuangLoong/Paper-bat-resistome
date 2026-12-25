#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Contig_ARG_VFG_MGE_statistics.py — ARG/VFG/MGE contigs 及共现 contigs 数量统计（通用）

目的: 统计各栖息地中:
  1) ACC（携带 ARG 的 contigs）  2) VCC（携带 VFG 的 contigs）
  3) 携带 MGE 的 ACC             4) 携带 MGE 的 VCC
  5) 同时携带 ARG 和 VFG 的 contigs（ACC ∩ VCC）
  6) 同时携带 ARG/VFG/MGE 的 contigs（ACC ∩ VCC ∩ MGE）
  并可选输出各计数占比（需提供各栖息地总 contigs 数）

输入（每个栖息地目录下，文件名可自定义）:
  SARGblast.txt                                   ARG 注释（过滤后，第 1 列 = contig ID）
  VFGblast.txt                                    VFG 注释（过滤后，第 1 列 = contig ID）
  MGE_anno/merged_ge1000/merged_ge1000.fasta.summary.csv
                                                  MGE 注释 summary（第 2 列 = Specific Contig）
  说明: mobileOG 仅对携带 MGE 命中的 contig 输出行，故 summary 中的 contig 即 MGE 携带者

输出:
  {prefix}_counts.tsv / .md                       各类计数汇总
  {prefix}_cocarriage.tsv / .md                   计数 + 占比（需 --total 提供总 contigs 数）
  占比口径: ACC/VCC/ARG_VFG_MGE 占总 contigs；ARG_MGE 占 ACC；VFG_MGE 占 VCC；
           ARG_VFG_MGE 另附占 ARG&VFG 共现 contigs 的比例

依赖: python3（标准库，无第三方依赖）

用法示例:
  python3 Contig_ARG_VFG_MGE_statistics.py \
      --base /path/to/Contig_analysis \
      --habitats "Water Soil Insect Bat UNFsoil Air" \
      --total /path/to/habitat_total_contigs.tsv \
      --out_dir /path/to/output
"""

import argparse
import os
import sys


def load_ids(path, col_idx, skip_header=False):
    """读取表格文件指定列（1 起始）的 ID 集合"""
    ids = set()
    with open(path) as f:
        if skip_header:
            next(f, None)
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            cols = line.split("\t") if "\t" in line else line.split(",")
            if len(cols) >= col_idx and cols[col_idx - 1].strip():
                ids.add(cols[col_idx - 1].strip())
    return ids


def fmt_pct(x):
    """百分比格式化: nan 显示为 -"""
    if x != x:  # NaN
        return "-"
    return f"{x:.4f}" if x < 0.01 else f"{x:.2f}"


def main():
    ap = argparse.ArgumentParser(
        description="ARG/VFG/MGE contigs 及共现 contigs 数量统计（通用）")
    ap.add_argument("--base", required=True,
                    help="各栖息地结果目录的父目录（含 {hab}/{sarg_file} 等）")
    ap.add_argument("--habitats", default="Water Soil Insect Bat UNFsoil Air",
                    help="栖息地列表，空格分隔（默认: Water Soil Insect Bat UNFsoil Air）")
    ap.add_argument("--sarg_file", default="SARGblast.txt", help="ARG 注释文件名")
    ap.add_argument("--vfg_file", default="VFGblast.txt", help="VFG 注释文件名")
    ap.add_argument("--mge_summary",
                    default="MGE_anno/merged_ge1000/merged_ge1000.fasta.summary.csv",
                    help="MGE 注释 summary.csv 相对路径")
    ap.add_argument("--arg_id_col", type=int, default=1, help="ARG 注释 contig ID 列（1 起始，默认 1）")
    ap.add_argument("--vfg_id_col", type=int, default=1, help="VFG 注释 contig ID 列（1 起始，默认 1）")
    ap.add_argument("--mge_id_col", type=int, default=2, help="MGE summary 中 Specific Contig 列（1 起始，默认 2）")
    ap.add_argument("--total", help="各栖息地总 contigs 数（TSV: 栖息地<Tab>总数；提供则输出占比表）")
    ap.add_argument("--out_dir", help="输出目录（默认: --base 目录）")
    ap.add_argument("--prefix", default="ACC_VCC_MGE", help="输出文件名前缀（默认: ACC_VCC_MGE）")
    args = ap.parse_args()

    base = os.path.abspath(args.base)
    out_dir = os.path.abspath(args.out_dir) if args.out_dir else base
    os.makedirs(out_dir, exist_ok=True)

    habitats = args.habitats.split()

    # 可选: 各栖息地总 contigs 数
    total = {}
    if args.total:
        with open(args.total) as f:
            for line in f:
                line = line.rstrip("\n")
                if not line or line.startswith("#"):
                    continue
                cols = line.split("\t")
                if len(cols) >= 2 and cols[0] and cols[1].replace(",", "").strip().isdigit():
                    total[cols[0]] = int(cols[1].replace(",", ""))

    # ---------- 各栖息地集合与计数 ----------
    results = {}
    for s in habitats:
        d = os.path.join(base, s)
        sarg_f, vfg_f = os.path.join(d, args.sarg_file), os.path.join(d, args.vfg_file)
        mge_f = os.path.join(d, args.mge_summary)

        acc, vcc, mge = set(), set(), set()
        if os.path.isfile(sarg_f):
            acc = load_ids(sarg_f, args.arg_id_col)
        else:
            print(f"警告: {sarg_f} 不存在，ARG 集合按空处理", file=sys.stderr)
        if os.path.isfile(vfg_f):
            vcc = load_ids(vfg_f, args.vfg_id_col)
        else:
            print(f"警告: {vfg_f} 不存在，VFG 集合按空处理", file=sys.stderr)
        if os.path.isfile(mge_f):
            mge = load_ids(mge_f, args.mge_id_col, skip_header=True)
        else:
            print(f"警告: {mge_f} 不存在，MGE 集合按空处理", file=sys.stderr)

        acc_mge = acc & mge
        vcc_mge = vcc & mge
        acc_vcc = acc & vcc
        acc_vcc_mge = acc_vcc & mge

        results[s] = {
            "ACC": len(acc), "VCC": len(vcc),
            "ACC_MGE": len(acc_mge), "VCC_MGE": len(vcc_mge),
            "ACC_VCC": len(acc_vcc), "ACC_VCC_MGE": len(acc_vcc_mge),
        }

    # ---------- 输出 1: 计数表 TSV + MD ----------
    header = ["Sample", "ACC(ARG)", "VCC(VFG)", "ACC+MGE", "VCC+MGE", "ARG&VFG", "ARG&VFG&MGE"]
    counts_tsv = os.path.join(out_dir, f"{args.prefix}_counts.tsv")
    with open(counts_tsv, "w") as f:
        f.write("\t".join(header) + "\n")
        for s in habitats:
            r = results[s]
            f.write("\t".join([s, r["ACC"], r["VCC"], r["ACC_MGE"], r["VCC_MGE"],
                               r["ACC_VCC"], r["ACC_VCC_MGE"]]) + "\n")
    print(f"计数表: {counts_tsv}")

    counts_md = os.path.join(out_dir, f"{args.prefix}_counts.md")
    with open(counts_md, "w") as f:
        f.write(f"# {args.prefix} 计数汇总\n\n")
        f.write("| 栖息地 | ACC(ARG) | VCC(VFG) | ACC+MGE | VCC+MGE | ARG&VFG | ARG&VFG&MGE |\n")
        f.write("|--------|---------:|---------:|--------:|--------:|--------:|------------:|\n")
        for s in habitats:
            r = results[s]
            f.write(f"| {s} | {r['ACC']} | {r['VCC']} | {r['ACC_MGE']} | {r['VCC_MGE']} | "
                    f"{r['ACC_VCC']} | {r['ACC_VCC_MGE']} |\n")
    print(f"计数汇总: {counts_md}")

    # ---------- 输出 2（可选）: 占比表 ----------
    if not total:
        print("提示: 未提供 --total，跳过占比计算")
        return 0

    rows = []
    for s in habitats:
        r = results[s]
        tot = total.get(s)
        if tot is None:
            print(f"警告: 栖息地 {s} 无总 contigs 数，占比按 NaN 处理", file=sys.stderr)
            tot = 0
        pct = lambda n, den: n / den * 100 if den else float("nan")
        rows.append({
            "Sample": s, "Total": tot,
            "ACC": r["ACC"], "ACC_pct": pct(r["ACC"], tot),
            "VCC": r["VCC"], "VCC_pct": pct(r["VCC"], tot),
            "ARG_MGE": r["ACC_MGE"], "ARG_MGE_pct_of_ACC": pct(r["ACC_MGE"], r["ACC"]),
            "VFG_MGE": r["VCC_MGE"], "VFG_MGE_pct_of_VCC": pct(r["VCC_MGE"], r["VCC"]),
            "ARG&VFG": r["ACC_VCC"],
            "ARG_VFG_MGE": r["ACC_VCC_MGE"],
            "ARG_VFG_MGE_pct_of_total": pct(r["ACC_VCC_MGE"], tot),
            "ARG_VFG_MGE_pct_of_AV": pct(r["ACC_VCC_MGE"], r["ACC_VCC"]),
        })

    coc_tsv = os.path.join(out_dir, f"{args.prefix}_cocarriage.tsv")
    with open(coc_tsv, "w") as f:
        f.write("\t".join(rows[0].keys()) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in r) + "\n")

    coc_md = os.path.join(out_dir, f"{args.prefix}_cocarriage.md")
    with open(coc_md, "w") as f:
        f.write(f"# 各栖息地 {args.prefix} 共现 contigs 数量及占比\n\n")
        f.write("> 总 contigs = 各栖息地 ≥1000 bp 过滤后 contig 数；\n")
        f.write("> ACC/VCC/ARG_VFG_MGE 占比 = 占总 contigs；ARG_MGE = 占 ACC、VFG_MGE = 占 VCC。\n\n")
        f.write("## 1. 计数\n\n")
        f.write("| 栖息地 | 总 contigs | ACC | VCC | ARG_MGE | VFG_MGE | ARG&VFG | ARG_VFG_MGE |\n")
        f.write("|--------|-----------:|----:|----:|--------:|--------:|--------:|------------:|\n")
        for r in rows:
            f.write(f"| {r['Sample']} | {r['Total']:,} | {r['ACC']} | {r['VCC']} | "
                    f"{r['ARG_MGE']} | {r['VFG_MGE']} | {r['ARG&VFG']} | {r['ARG_VFG_MGE']} |\n")
        f.write("\n## 2. 占比（%）\n\n")
        f.write("| 栖息地 | ACC/总 | VCC/总 | ARG_MGE/ACC | VFG_MGE/VCC | ARG_VFG_MGE/总 | ARG_VFG_MGE/ARG&VFG |\n")
        f.write("|--------|-------:|-------:|------------:|------------:|----------------:|---------------------:|\n")
        for r in rows:
            f.write(f"| {r['Sample']} | {fmt_pct(r['ACC_pct'])} | {fmt_pct(r['VCC_pct'])} | "
                    f"{fmt_pct(r['ARG_MGE_pct_of_ACC'])} | {fmt_pct(r['VFG_MGE_pct_of_VCC'])} | "
                    f"{fmt_pct(r['ARG_VFG_MGE_pct_of_total'])} | {fmt_pct(r['ARG_VFG_MGE_pct_of_AV'])} |\n")

    print(f"占比表: {coc_tsv}")
    print(f"占比汇总: {coc_md}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
