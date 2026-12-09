"""Four figures for the lab talk: T22 overview, T30 genomes, T34 amplicons, cost.

Accuracy everywhere is the share of queries placed within 3 edges of the true
position (the T30/T34 decision metric); an unplaced query counts as a miss.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from phylobench.summaries import end_to_end

TOOLS = {
    "sepp-prod": ("SEPP (production)", "#222222", "o"),
    "bscampp": ("BSCAMPP", "#D55E00", "s"),
    "apples2": ("APPLES-2", "#0072B2", "^"),
    "dipper-m": ("DIPPER", "#009E73", "D"),
}
REGIONS = [
    "full-length",
    "V1-V2",
    "V1-V3",
    "V3-V4",
    "V4-150",
    "V4-V5",
    "V5-V6",
    "V6-V8",
    "V7-V9",
    "V7-V9c",
]
REGION_LABEL = {
    "full-length": "Full length",
    "V4-150": "V4 (150 nt)",
    "V7-V9c": "V7-V9",
}
SIM_BINS = [
    ("<85", ("<75", "75-80", "80-85")),
    ("85–95", ("85-90", "90-95")),
    ("95–99", ("95-97", "97-99")),
    ("99–99.9", ("99-99.9",)),
    ("≥99.9", (">=99.9",)),
]
SMALL_N = 200
MIN_BIN_N = 20
INK = "#222222"
MUTED = "#777777"
GRID = "#E6E6E6"

plt.rcParams.update(
    {
        "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 11,
        "axes.edgecolor": MUTED,
        "axes.labelcolor": INK,
        "axes.titlesize": 12,
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": MUTED,
        "ytick.color": INK,
        "legend.frameon": False,
        "savefig.bbox": "tight",
    }
)


def read_accuracy(path: Path) -> pd.DataFrame:
    acc = pd.read_csv(path, sep="\t")
    parts = acc["run_id"].str.split("/", expand=True)
    acc["backbone"], acc["region"], acc["aln"], acc["arm"] = (
        parts[1],
        parts[2],
        parts[3],
        parts[4],
    )
    acc["hit"] = acc["edge_dist"].le(3)
    return acc[(acc["backbone"] == "Bfull") & (acc["aln"] != "oracle")]


def wilson(hits: int, n: int) -> tuple[float, float]:
    z = 1.96
    p = hits / n
    centre = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    return centre - half, centre + half


def share(frame: pd.DataFrame) -> tuple[float, float, float, int]:
    n = len(frame)
    hits = int(frame["hit"].sum())
    lo, hi = wilson(hits, n)
    return 100 * hits / n, 100 * lo, 100 * hi, n


def region_panel(ax, acc, tools):
    regions = [r for r in REGIONS if r in set(acc["region"])]
    offsets = (np.arange(len(tools)) - (len(tools) - 1) / 2) * 0.16
    labels = []
    for y, region in enumerate(regions):
        cell = acc[acc["region"] == region]
        n = cell[cell["arm"] == "sepp-prod"].shape[0]
        name = REGION_LABEL.get(region, region)
        labels.append(f"{name}  (n={n:,})")
        for dy, tool in zip(offsets, tools):
            rows = cell[cell["arm"] == tool]
            if rows.empty:
                continue
            mid, lo, hi, _ = share(rows)
            _, color, marker = TOOLS[tool]
            alpha = 0.45 if n < SMALL_N else 1.0
            ax.plot([lo, hi], [y + dy] * 2, color=color, lw=1.4, alpha=alpha)
            ax.plot(
                mid,
                y + dy,
                marker,
                color=color,
                ms=6,
                alpha=alpha,
                mec="white",
                mew=0.6,
            )
    ax.set_yticks(range(len(regions)), labels)
    for tick, region in zip(ax.get_yticklabels(), regions):
        n = acc[(acc["region"] == region) & (acc["arm"] == "sepp-prod")].shape[0]
        if n < SMALL_N:
            tick.set_color(MUTED)
    ax.set_ylim(len(regions) - 0.5, -0.5)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Queries placed within 3 edges of the truth (%)")
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)


def similarity_panel(ax, acc, tools, region):
    cell = acc[acc["region"] == region]
    ref = cell[cell["arm"] == "sepp-prod"]
    kept = [
        (lab, bins)
        for lab, bins in SIM_BINS
        if ref["bin"].isin(bins).sum() >= MIN_BIN_N
    ]
    counts = [ref["bin"].isin(bins).sum() for _, bins in kept]
    xs = np.arange(len(kept))
    for tool in tools:
        rows = cell[cell["arm"] == tool]
        if rows.empty:
            continue
        _, color, marker = TOOLS[tool]
        pts = []
        for x, (_, bins) in zip(xs, kept):
            mid, lo, hi, _ = share(rows[rows["bin"].isin(bins)])
            pts.append((x, mid))
            ax.plot([x, x], [lo, hi], color=color, lw=1.2, alpha=0.6)
        px, py = zip(*pts)
        ax.plot(
            px, py, "-", marker=marker, color=color, lw=1.8, ms=6, mec="white", mew=0.6
        )
    ax.set_xticks(
        xs, [f"{lab}\nn={n:,}" for (lab, _), n in zip(kept, counts)], fontsize=9.5
    )
    for tick, n in zip(ax.get_xticklabels(), counts):
        if n < SMALL_N:
            tick.set_color(MUTED)
    ax.set_ylim(0, 100)
    ax.set_xlabel("Similarity to closest backbone sequence (%)")
    ax.set_title(REGION_LABEL.get(region, region), color=INK)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def legend(fig, tools, bars=False):
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=TOOLS[t][1])
        if bars
        else plt.Line2D(
            [], [], color=TOOLS[t][1], marker=TOOLS[t][2], lw=1.8, ms=6, mec="white"
        )
        for t in tools
    ]
    fig.legend(
        handles,
        [TOOLS[t][0] for t in tools],
        loc="upper center",
        ncol=len(tools),
        bbox_to_anchor=(0.5, 1.02),
        handlelength=1.6 if bars else 2.2,
    )


def accuracy_figure(acc, tools, out):
    fig = plt.figure(figsize=(13, 5.2))
    grid = fig.add_gridspec(1, 3, width_ratios=[1.25, 1, 1], wspace=0.28)
    ax_region = fig.add_subplot(grid[0])
    ax_full = fig.add_subplot(grid[1])
    ax_v4 = fig.add_subplot(grid[2], sharey=ax_full)
    region_panel(ax_region, acc, tools)
    ax_region.set_title("By primer region", color=INK)
    similarity_panel(ax_full, acc, tools, "full-length")
    similarity_panel(ax_v4, acc, tools, "V4-150")
    ax_full.set_ylabel("Within 3 edges (%)")
    ax_v4.tick_params(labelleft=False)
    for ax, letter in zip((ax_region, ax_full, ax_v4), "abc"):
        ax.text(
            -0.02,
            1.07,
            letter,
            transform=ax.transAxes,
            fontsize=13,
            fontweight="bold",
            ha="right",
        )
    legend(fig, tools)
    save(fig, out)


def cost_figure(runs_by_label, out):
    rows = []
    for label, runs in runs_by_label.items():
        e2e = end_to_end(runs[runs["backbone"] == "Bfull"])
        for region in ("full-length", "V4-150"):
            for tool in ("sepp-prod", "bscampp"):
                r = e2e[(e2e["region"] == region) & (e2e["arm"] == tool)].iloc[0]
                n = int(r["query_n"])
                rows.append(
                    {
                        "cell": f"{label}\n{REGION_LABEL[region]}, n={n:,}",
                        "tool": tool,
                        "minutes": r["e2e_s"] / 60,
                        "gb": r["peak_mem_mb"] / 1000,
                    }
                )
    cost = pd.DataFrame(rows)
    cells = list(dict.fromkeys(cost["cell"]))
    fig, axes = plt.subplots(
        1, 2, figsize=(12, 4.8), sharey=True, gridspec_kw={"wspace": 0.12}
    )
    for ax, metric, xlabel, verb in (
        (axes[0], "minutes", "Wall time, align + place (minutes)", "faster"),
        (axes[1], "gb", "Peak memory (GB)", "less memory"),
    ):
        for y, cell in enumerate(cells):
            sepp = cost[(cost["cell"] == cell) & (cost["tool"] == "sepp-prod")][
                metric
            ].item()
            bsc = cost[(cost["cell"] == cell) & (cost["tool"] == "bscampp")][
                metric
            ].item()
            ax.barh(y - 0.19, sepp, 0.36, color=TOOLS["sepp-prod"][1])
            ax.barh(y + 0.19, bsc, 0.36, color=TOOLS["bscampp"][1])
            ax.text(
                sepp, y - 0.19, f"  {sepp:,.0f}", va="center", fontsize=10, color=INK
            )
            ax.text(
                bsc,
                y + 0.19,
                f"  {bsc:,.0f}   ({sepp / bsc:.1f}× {verb})",
                va="center",
                fontsize=10,
                color=TOOLS["bscampp"][1],
            )
        ax.set_xlabel(xlabel)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.set_xlim(0, cost[metric].max() * 1.35)
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(range(len(cells)), cells)
    axes[0].invert_yaxis()
    legend(fig, ["sepp-prod", "bscampp"], bars=True)
    fig.text(
        0.01,
        -0.04,
        "Same machine for every bar: Intel Xeon Gold 6242, 16 threads. "
        "Production-size reference tree (~320k leaves).",
        color=MUTED,
        fontsize=9,
    )
    save(fig, out)


def save(fig, out: Path):
    fig.savefig(out.with_suffix(".png"), dpi=300)
    fig.savefig(out.with_suffix(".svg"))
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--t22", type=Path, default=Path("results"))
    parser.add_argument("--t30", type=Path, default=Path("results/t30-final"))
    parser.add_argument("--t34", type=Path, default=Path("results/t34-final"))
    parser.add_argument("--out", type=Path, default=Path("results/figures/lab"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    accuracy_figure(
        read_accuracy(args.t22 / "accuracy.tsv"),
        ["sepp-prod", "bscampp", "apples2", "dipper-m"],
        args.out / "1_original_benchmark",
    )
    accuracy_figure(
        read_accuracy(args.t30 / "accuracy.tsv"),
        ["sepp-prod", "bscampp", "apples2", "dipper-m"],
        args.out / "2_wol_genomes",
    )
    accuracy_figure(
        read_accuracy(args.t34 / "accuracy.tsv"),
        ["sepp-prod", "bscampp"],
        args.out / "3_amplicons",
    )
    cost_figure(
        {
            "WoL genomes": pd.read_csv(args.t30 / "runs.tsv", sep="\t"),
            "Amplicons": pd.read_csv(args.t34 / "runs.tsv", sep="\t"),
        },
        args.out / "4_resources",
    )


if __name__ == "__main__":
    main()
