#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ARG_VFG_location_plot.py — ARG/VFG 遗传定位三元图绘制（通用）

目的: 绘制合并版三相图（SCI 论文用，全英文），展示 ARG types 与 VFG categories
      在 Chromosome / Plasmid / Unclassified 三种遗传位置上的分布；
      ARG 用圆形、VFG 用三角形区分，颜色区分类别，点大小表示丰度
      （contig 数，面积正比）

输入（每行一个类型/类别）:
  {sample}_ARG_VFG_location_ARG_data.csv   列: type, chromosome, plasmid, unclassified, total
  {sample}_ARG_VFG_location_VFG_data.csv   同格式（VFG categories）
输出: {output_prefix}.png（300 dpi）+ .pdf（Type 42 可编辑字体）

规范: 参考调色板（CVD 校验通过）；图例按 ARG/VFG 两组分区置于图右；
      分类色按字母序固定分配；ARG 类型 >7 时保留丰度前 6 类、VFG 类别 >8 时
      保留前 7 大类，其余合并为 Others（受调色板槽数限制，可参数调整）

依赖: python3 + pandas + matplotlib（本服务器: conda activate HUMAnN3）

用法示例:
  # 方式一: 目录 + 样本名（自动找 {sample}_ARG_VFG_location_ARG_data.csv / _VFG_data.csv）
  python3 ARG_VFG_location_plot.py --input_dir /path/to/genetic_location \
      --sample Air --output_prefix Air_ARG_VFG_location

  # 方式二: 显式指定两个 CSV
  python3 ARG_VFG_location_plot.py \
      --arg_csv /path/to/ARG_data.csv --vfg_csv /path/to/VFG_data.csv \
      --output_prefix /path/to/ARG_VFG_location
"""

import argparse
import math
import sys

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ----------------------------- 配色与字体 -----------------------------
# ARG 用参考调色板浅色系 (7 色), VFG 用同色相深色变体系 (8 色), 15 色互不重复;
# 相邻对模式已通过 CVD（色觉障碍）校验（形状为二次编码）
ARG_PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100",
               "#e87ba4", "#008300", "#6250d6"]
VFG_PALETTE = ["#0e8aa8", "#d95926", "#199e70", "#c98500",
               "#d55181", "#007a1a", "#9085e9", "#e66767"]
INK = "#262522"
MUTED = "#8a887f"
SURFACE = "#fcfcfb"

# 字体: 优先 Liberation Sans（度量兼容 Arial），不存在则退回 matplotlib 默认
from matplotlib import font_manager as _fm
import os as _os
_LIB_DIR = "/usr/share/fonts/liberation-sans"
if _os.path.isdir(_LIB_DIR):
    for _f in ["LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf",
               "LiberationSans-Italic.ttf", "LiberationSans-BoldItalic.ttf"]:
        _path = _os.path.join(_LIB_DIR, _f)
        if _os.path.isfile(_path):
            _fm.fontManager.addfont(_path)
    plt.rcParams["font.family"] = ["Liberation Sans"]
plt.rcParams["axes.unicode_minus"] = False
# PDF 嵌入 TrueType 字体 (Type 42), 文字保持可选中/可编辑
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

# ----------------------------- 三元坐标 -----------------------------
def ternary_xy(row):
    # 用 get 容错: 某位置无命中时该列可能缺失（如某样本 ARG 仅 unclassified）
    c = row.get("chromosome", 0)
    p = row.get("plasmid", 0)
    u = row.get("unclassified", 0)
    t = c + p + u
    return p / t + 0.5 * c / t, math.sqrt(3) / 2 * c / t


def draw_ternary(ax):
    h = math.sqrt(3) / 2
    for i in range(1, 5):
        f = i / 5
        ax.plot([0.5 * f, 1 - 0.5 * f], [h * f, h * f], color=MUTED, lw=0.6, alpha=0.5)
        ax.plot([f * 0.5, f], [h * f, 0], color=MUTED, lw=0.6, alpha=0.5)
        ax.plot([1 - f * 0.5, 1 - f], [h * f, 0], color=MUTED, lw=0.6, alpha=0.5)
    ax.plot([0.5, 1, 0, 0.5], [h, 0, 0, h], color=INK, lw=1.2)
    for i in range(6):
        f = i / 5
        # 底边刻度 (0% 在左下角, 100% 在右下角)
        ax.text(f, -0.03, f"{f*100:.0f}%", ha="center", va="top",
                fontsize=10, color=MUTED)
        # 左边刻度 (0% 在左下角, 100% 在顶角)
        ax.text(f * 0.5 - 0.03, h * f, f"{f*100:.0f}%", ha="right", va="center",
                fontsize=10, color=MUTED, rotation=60)
        # 右边刻度 (0% 在右下角, 100% 在顶角)
        ax.text(1 - f * 0.5 + 0.03, h * f, f"{f*100:.0f}%", ha="left", va="center",
                fontsize=10, color=MUTED, rotation=-60)
    ax.text(0.5, h + 0.05, "Chromosome", ha="center", va="bottom",
            fontsize=15, color=INK, fontweight="bold")
    ax.text(1.03, -0.04, "Plasmid", ha="left", va="top",
            fontsize=15, color=INK, fontweight="bold")
    ax.text(-0.03, -0.04, "Unclassified", ha="right", va="top",
            fontsize=15, color=INK, fontweight="bold")
    ax.set_xlim(-0.18, 1.18)
    ax.set_ylim(-0.18, h + 0.18)
    ax.set_aspect("equal")
    ax.axis("off")


def main():
    ap = argparse.ArgumentParser(description="ARG/VFG 遗传定位三元图绘制（通用）")
    ap.add_argument("--input_dir", help="数据目录（与 --sample 配合使用）")
    ap.add_argument("--sample", help="样本名前缀（如 Air；在 input_dir 下找 {sample}_ARG_VFG_location_*.csv）")
    ap.add_argument("--arg_csv", help="ARG 数据 CSV（显式指定，优先于 input_dir）")
    ap.add_argument("--vfg_csv", help="VFG 数据 CSV（显式指定）")
    ap.add_argument("--output_prefix", required=True, help="输出文件前缀（生成 .png/.pdf）")
    ap.add_argument("--arg_top", type=int, default=6, help="ARG 保留前 N 类（默认 6，+Others）")
    ap.add_argument("--vfg_top", type=int, default=7, help="VFG 保留前 N 类（默认 7，+Others）")
    ap.add_argument("--width", type=float, default=15.5, help="图宽 inch（默认 15.5）")
    ap.add_argument("--height", type=float, default=8.6, help="图高 inch（默认 8.6）")
    ap.add_argument("--dpi", type=int, default=300, help="PNG 分辨率（默认 300）")
    ap.add_argument("--no_pdf", action="store_true", help="不输出 PDF")
    args = ap.parse_args()

    # ---- 输入文件解析: --arg_csv/--vfg_csv 优先，否则 input_dir + sample ----
    arg_csv = args.arg_csv
    vfg_csv = args.vfg_csv
    if not arg_csv or not vfg_csv:
        if not args.input_dir or not args.sample:
            sys.exit("错误: 需提供 --arg_csv/--vfg_csv，或 --input_dir + --sample")
        base = args.input_dir.rstrip("/")
        s = args.sample
        arg_csv = arg_csv or f"{base}/{s}_ARG_VFG_location_ARG_data.csv"
        vfg_csv = vfg_csv or f"{base}/{s}_ARG_VFG_location_VFG_data.csv"

    # ---- 数据准备 ----
    arg_all = pd.read_csv(arg_csv, index_col=0)
    # ARG 类型超过调色板槽数时保留丰度前 N 类, 其余合并为 Others
    if len(arg_all) > args.arg_top + 1:
        top = arg_all["total"].sort_values(ascending=False).index[:args.arg_top]
        arg = arg_all.loc[top]
        arg.loc["Others"] = arg_all.drop(index=top).sum()
    else:
        arg = arg_all.copy()
    arg = arg.sort_index()

    vfg_all = pd.read_csv(vfg_csv, index_col=0)
    if len(vfg_all) > args.vfg_top + 1:
        top = vfg_all["total"].sort_values(ascending=False).index[:args.vfg_top]
        vfg = vfg_all.loc[top]
        vfg.loc["Others"] = vfg_all.drop(index=top).sum()
    else:
        vfg = vfg_all.copy()
    vfg = vfg.sort_index()

    # ---- 绘图 ----
    # 画布布局: 左侧为三元图 (约 55% 宽), 右侧为独立图例区 (约 40% 宽)
    fig = plt.figure(figsize=(args.width, args.height), facecolor=SURFACE)
    ax = fig.add_axes([0.02, 0.05, 0.52, 0.94])
    draw_ternary(ax)

    max_total = max(arg["total"].max(), vfg["total"].max())

    # ARG: 圆形（图内不保留标签, 全部信息放入右侧图例）
    arg_handles = []
    for i, (entity, row) in enumerate(arg.iterrows()):
        x, y = ternary_xy(row)
        s = 70 + 900 * (row["total"] / max_total)          # 面积正比, 比例缓和
        ax.scatter([x], [y], s=s, marker="o", facecolor=ARG_PALETTE[i],
                   edgecolor="none", zorder=3)
        arg_handles.append(Line2D([], [], marker="o", linestyle="none", markersize=10,
                                  markerfacecolor=ARG_PALETTE[i], markeredgecolor="none",
                                  label=f"{entity} (n={int(row['total'])})"))

    # VFG: 三角形
    vfg_handles = []
    for i, (entity, row) in enumerate(vfg.iterrows()):
        x, y = ternary_xy(row)
        s = 70 + 900 * (row["total"] / max_total)
        ax.scatter([x], [y], s=s, marker="^", facecolor=VFG_PALETTE[i],
                   edgecolor="none", zorder=3)
        vfg_handles.append(Line2D([], [], marker="^", linestyle="none", markersize=10,
                                  markerfacecolor=VFG_PALETTE[i], markeredgecolor="none",
                                  label=f"{entity} (n={int(row['total'])})"))

    # 图例: 图右侧独立区域, 三个分区 (ARG 类型 / VFG 类别 / 丰度参考)
    leg_arg = ax.legend(handles=arg_handles, title="ARG types (circle)",
                        loc="upper left", bbox_to_anchor=(1.03, 1.00),
                        fontsize=12, frameon=False, title_fontsize=13.5)
    leg_arg.get_title().set_fontweight("bold")
    ax.add_artist(leg_arg)

    leg_vfg = ax.legend(handles=vfg_handles, title="VFG categories (triangle)",
                        loc="upper left", bbox_to_anchor=(1.03, 0.52),
                        fontsize=12, frameon=False, title_fontsize=13.5)
    leg_vfg.get_title().set_fontweight("bold")
    ax.add_artist(leg_vfg)

    # 大小图例 (丰度参考, 与散点同一面积公式; 圆形=ARG, 三角形=VFG 并列)
    ref_n = [10, 50, 200]
    size_handles = []
    for n in ref_n:
        ms = math.sqrt(70 + 900 * n / max_total)
        size_handles.append(Line2D([], [], marker="o", linestyle="none",
                                   markersize=ms, markerfacecolor="none",
                                   markeredgecolor=INK, markeredgewidth=1.2,
                                   label=f"n = {n}"))
        size_handles.append(Line2D([], [], marker="^", linestyle="none",
                                   markersize=ms * 1.15, markerfacecolor="none",
                                   markeredgecolor=INK, markeredgewidth=1.2,
                                   label=""))
    leg_size = ax.legend(handles=size_handles, loc="upper left", ncol=2,
                         columnspacing=1.2, handletextpad=0.6,
                         bbox_to_anchor=(1.03, 0.02), fontsize=12, frameon=False,
                         title="Abundance\n(no. of contigs)", title_fontsize=13.5)
    leg_size.get_title().set_fontweight("bold")

    out_png = f"{args.output_prefix}.png"
    fig.savefig(out_png, dpi=args.dpi, facecolor=SURFACE, bbox_inches="tight")
    if not args.no_pdf:
        out_pdf = f"{args.output_prefix}.pdf"
        fig.savefig(out_pdf, facecolor=SURFACE, bbox_inches="tight")
        print(f"已输出: {out_png} / {out_pdf}")
    else:
        print(f"已输出: {out_png}")


if __name__ == "__main__":
    main()
