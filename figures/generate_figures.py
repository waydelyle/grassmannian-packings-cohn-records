#!/usr/bin/env python3
"""Generate publication-grade PNG figures from repository CSV/JSON data.

Run from repository root:
  python3 figures/generate_figures.py
"""
import collections
import csv
import json
import os
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from PIL import Image

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(REPO_ROOT, "data")
FIG_DIR = os.path.join(REPO_ROOT, "figures")

INK = "#191919"
SEC = "#555555"
MUTED = "#888888"
GRID = "#e6e6e6"
BLUE = "#1f6fd1"
ORANGE = "#e86a24"
TEAL = "#138a72"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "text.color": INK,
        "axes.edgecolor": "#bdbdbd",
        "axes.labelcolor": SEC,
        "xtick.color": SEC,
        "ytick.color": SEC,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def save_optimized_png(fig, out_path, dpi=180):
    tmp_path = out_path + ".raw.png"
    fig.savefig(tmp_path, dpi=dpi)
    plt.close(fig)
    im = Image.open(tmp_path).convert("RGBA")
    bg = Image.new("RGB", im.size, (255, 255, 255))
    bg.paste(im, mask=im.split()[3])
    q = bg.quantize(colors=128, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    q.save(out_path, format="PNG", optimize=True)
    os.remove(tmp_path)
    sz = os.path.getsize(out_path)
    print(f"Saved {os.path.basename(out_path)}: {sz:,} bytes ({sz / 1024:.1f} KB)")


def make_fig1(records, baselines):
    new_map = {
        (int(r["m"]), int(r["n"]), int(r["N"])): float(r["new_d2_lower_bound"])
        for r in records
    }
    exact_keys = {
        (int(r["m"]), int(r["n"]), int(r["N"]))
        for r in records
        if r["tier"] in ("exact_optimal", "exact_plateau")
    }

    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.75))
    fig.subplots_adjust(left=0.065, right=0.985, top=0.695, bottom=0.135, wspace=0.26)

    specs = [
        (
            axes[0],
            9,
            3,
            46,
            68,
            "G(3, R^9) [Cohn (9, 3, N)]",
            "Orthoplex bound 2 met up to N = 63",
            2.0,
            "orthoplex bound = 2",
            (63, 2.0),
            (61.8, 1.9905),
            "N = 63",
            "right",
        ),
        (
            axes[1],
            12,
            2,
            76,
            92,
            "G(2, R^12) [Cohn (12, 2, N)]",
            "Exact Z_13 plateau at 59/36 (N = 81..84)",
            59.0 / 36.0,
            "plateau 59/36 (bound 5/3)",
            (84, 59.0 / 36.0),
            (82.0, 1.6468),
            "N = 84 (59/36)",
            "center",
        ),
        (
            axes[2],
            8,
            3,
            36,
            54,
            "G(3, R^8) [Cohn (8, 3, N)]",
            "N = 40 reaches orthoplex bound 15/8",
            15.0 / 8.0,
            "orthoplex bound = 15/8",
            (40, 15.0 / 8.0),
            (44.2, 1.906),
            "N = 40 (exact 15/8)",
            "left",
        ),
    ]

    for ax, m, n, lo, hi, title, subtitle, ref_y, ref_lab, pt, txt_xy, clab, ha in specs:
        Ns = [N for N in range(lo, hi + 1) if f"{m}-{n}-{N}" in baselines]
        old_vals = [baselines[f"{m}-{n}-{N}"]["best_public"] for N in Ns]
        new_vals = [max(new_map.get((m, n, N), 0.0), o) for N, o in zip(Ns, old_vals)]

        ax.axhline(ref_y, color=SEC, lw=1.0, ls=(0, (4, 3)), zorder=1)
        ax.annotate(
            ref_lab,
            (hi, ref_y),
            xytext=(0, 5),
            textcoords="offset points",
            ha="right",
            va="bottom",
            fontsize=8.0,
            color=SEC,
        )

        ax.plot(
            Ns,
            old_vals,
            color=ORANGE,
            lw=1.8,
            marker="o",
            ms=3.8,
            mec="white",
            mew=0.6,
            zorder=3,
        )
        ax.plot(Ns, new_vals, color=BLUE, lw=1.8, zorder=4)

        imp_exact = [
            (N, nv)
            for N, nv, ov in zip(Ns, new_vals, old_vals)
            if nv > ov + 1e-12 and (m, n, N) in exact_keys
        ]
        imp_num = [
            (N, nv)
            for N, nv, ov in zip(Ns, new_vals, old_vals)
            if nv > ov + 1e-12 and (m, n, N) not in exact_keys
        ]
        if imp_num:
            ax.plot(
                *zip(*imp_num),
                color="white",
                mec=BLUE,
                mew=1.3,
                lw=0,
                marker="o",
                ms=5.0,
                zorder=5,
            )
        if imp_exact:
            ax.plot(
                *zip(*imp_exact),
                color=BLUE,
                mec="white",
                mew=0.8,
                lw=0,
                marker="D",
                ms=5.5,
                zorder=6,
            )

        ax.annotate(
            clab,
            xy=pt,
            xytext=txt_xy,
            ha=ha,
            va="center",
            fontsize=8.3,
            fontweight="bold",
            color=BLUE,
            arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.0, shrinkA=2, shrinkB=4),
            zorder=7,
        )

        ax.set_title(f"{title}\n{subtitle}", loc="left", fontsize=9.6, fontweight="bold", pad=10)
        ax.set_xlabel("Number of subspaces N", fontsize=9.0)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
        ax.grid(axis="y", color=GRID, lw=0.7)
        ax.set_axisbelow(True)
        ax.tick_params(length=0)
        ax.margins(y=0.15)

    axes[0].set_ylabel("Minimal squared chordal distance d^2", fontsize=9.2)

    handles = [
        plt.Line2D([], [], color=BLUE, lw=1.8, marker="D", ms=5.5, mec="white"),
        plt.Line2D([], [], color=BLUE, lw=1.8, marker="o", ms=5.0, mfc="white", mec=BLUE, mew=1.3),
        plt.Line2D([], [], color=ORANGE, lw=1.8, marker="o", ms=4.0, mec="white"),
    ]
    fig.legend(
        handles,
        [
            "Exact proved construction (this work)",
            "Certified numerical lower bound (this work)",
            "Best public baseline (30 Dec 2026)",
        ],
        loc="upper left",
        bbox_to_anchor=(0.06, 0.875),
        ncol=3,
        frameon=False,
        fontsize=9.0,
    )
    fig.text(
        0.065,
        0.952,
        "Exact Algebraic and Computer-Assisted Packings in Real Grassmannians",
        fontsize=13.5,
        fontweight="bold",
        va="center",
    )
    fig.text(
        0.065,
        0.905,
        "Notation: G(n, R^m) paired with Cohn's (m, n, N) convention (n-spaces in R^m, cardinality N). Higher d^2 is better.",
        fontsize=9.0,
        color=SEC,
        va="center",
    )
    save_optimized_png(fig, os.path.join(FIG_DIR, "fig1_exact_constructions.png"))


def make_fig2(records):
    fig, ax = plt.subplots(figsize=(12.6, 4.95))
    fig.subplots_adjust(left=0.07, right=0.985, top=0.765, bottom=0.225)

    spaces = sorted({(int(r["m"]), int(r["n"])) for r in records})
    pos = {sp: idx for idx, sp in enumerate(spaces)}

    # Draw substantial threshold line at 1e-5
    ax.axhline(1e-5, color="#c44536", lw=1.1, ls=(0, (5, 3)), zorder=2)
    ax.text(
        len(spaces) - 0.45,
        8.2e-6,
        "substantial threshold (1e-5; 4 marginal refinements below)",
        ha="right",
        va="top",
        fontsize=8.2,
        color="#c44536",
        fontweight="bold",
    )
    ax.axhspan(2.2e-7, 1e-5, color="#f5f5f5", zorder=0)

    cnt = collections.Counter()
    totals = collections.Counter((int(r["m"]), int(r["n"])) for r in records)
    subst_counts = collections.Counter(
        (int(r["m"]), int(r["n"])) for r in records if r["tier"] != "marginal_lt_1e-5"
    )

    for r in sorted(records, key=lambda x: float(x["gain"])):
        sp = (int(r["m"]), int(r["n"]))
        g = float(r["gain"])
        tier = r["tier"]
        tot = totals[sp]
        j = (cnt[sp] + 0.5) / tot - 0.5
        cnt[sp] += 1
        x = pos[sp] + j * 0.65

        if tier == "exact_optimal":
            ax.plot(x, g, marker="D", ms=6.5, color=BLUE, mec="white", mew=0.6, lw=0, zorder=5)
        elif tier == "exact_plateau":
            ax.plot(x, g, marker="D", ms=6.5, color=TEAL, mec="white", mew=0.6, lw=0, zorder=5)
        elif tier == "substantial_ge_1e-5":
            ax.plot(x, g, marker="o", ms=5.6, color="white", mec=BLUE, mew=1.35, lw=0, zorder=4)
        else:
            ax.plot(x, g, marker="x", ms=6.4, color=MUTED, mew=1.6, lw=0, zorder=4)

    ax.set_yscale("log")
    ax.set_ylim(2.2e-7, 4.5e-2)
    ax.set_xlim(-0.6, len(spaces) - 0.4)

    xlabels = []
    for m, n in spaces:
        sc = subst_counts[(m, n)]
        tc = totals[(m, n)]
        cnt_txt = f"{sc}" if sc == tc else f"{sc}+{tc - sc}m"
        xlabels.append(f"G({n},R^{m})\n({m},{n})\n[{cnt_txt}]")

    ax.set_xticks(range(len(spaces)))
    ax.set_xticklabels(xlabels, fontsize=7.8)
    ax.set_ylabel("Chordal d^2 gain over best public baseline", fontsize=9.2)
    ax.set_xlabel(
        "Space G(n, R^m), Cohn (m, n), and cell count in brackets (+1m denotes archived < 1e-5 refinement)",
        fontsize=9.0,
        labelpad=8,
    )
    ax.grid(axis="y", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, which="both")

    handles = [
        plt.Line2D([], [], marker="D", ms=6.5, color=BLUE, mec="white", lw=0),
        plt.Line2D([], [], marker="D", ms=6.5, color=TEAL, mec="white", lw=0),
        plt.Line2D([], [], marker="o", ms=5.6, color="white", mec=BLUE, mew=1.35, lw=0),
        plt.Line2D([], [], marker="x", ms=6.4, color=MUTED, mew=1.6, lw=0),
    ]
    ax.legend(
        handles,
        [
            "Exact orthoplex-optimal (13 cells)",
            "Exact plateau, optimality open (4 cells)",
            "Substantial numerical >= 1e-5 (69 cells)",
            "Archived marginal < 1e-5 (4 cells)",
        ],
        loc="upper left",
        bbox_to_anchor=(-0.01, 1.15),
        ncol=4,
        frameon=False,
        fontsize=8.6,
    )

    fig.text(
        0.07,
        0.942,
        "Chordal Distance Gains Across 86 Substantial Improvements (and 4 Archived Marginal Refinements)",
        fontsize=12.8,
        fontweight="bold",
        va="center",
    )
    fig.text(
        0.07,
        0.892,
        "All 90 cells strictly beat the live Cohn table (30 Dec 2026) and all audited public repositories in exact rational arithmetic.",
        fontsize=9.0,
        color=SEC,
        va="center",
    )
    save_optimized_png(fig, os.path.join(FIG_DIR, "fig2_record_gains.png"))


def main():
    with open(os.path.join(DATA_DIR, "new_records.csv"), "r", encoding="utf-8") as fh:
        records = list(csv.DictReader(fh))
    with open(os.path.join(DATA_DIR, "panel_baselines.json"), "r", encoding="utf-8") as fh:
        baselines = json.load(fh)
    make_fig1(records, baselines)
    make_fig2(records)


if __name__ == "__main__":
    main()
