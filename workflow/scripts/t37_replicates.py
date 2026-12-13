"""PERMANOVA R² across rarefaction seeds, and each arm's paired gap to sepp-prod."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from plot_common import arm_color, footnote, save

from phylobench.t37 import ARMS, REFERENCE, r2_replicates


def read_runs(runs: list[tuple[str, str]]) -> pd.DataFrame:
    return pd.concat(
        pd.read_csv(Path(d) / f"{arm}.permanova.tsv", sep="\t").assign(seed=int(seed))
        for seed, d in runs
        for arm in ARMS
    )


def figure(permanova: pd.DataFrame, summary: pd.DataFrame):
    r2 = permanova.pivot(index="seed", columns="arm", values="r2")[list(ARMS)]
    gap = r2.sub(r2[REFERENCE], axis=0).drop(columns=REFERENCE)
    jitter = np.random.default_rng(0).uniform(-0.12, 0.12, len(r2))
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(10, 3.8), layout="constrained", width_ratios=(4, 3)
    )
    for x, arm in enumerate(r2.columns):
        left.scatter(x + jitter, r2[arm], s=18, color=arm_color(arm), zorder=3)
    left.set_xticks(range(len(r2.columns)), r2.columns)
    left.set_ylabel("PERMANOVA R² (empo_3)")
    left.set_title(f"R² per rarefaction seed ({len(r2)} seeds)")
    above = summary.set_index("arm")
    for x, arm in enumerate(gap.columns):
        right.scatter(x + jitter, gap[arm], s=18, color=arm_color(arm), zorder=3)
    right.axhline(0, color="black", lw=1)
    right.set_xticks(
        range(len(gap.columns)),
        [
            f"{a}\n{above.at[a, 'seeds_above_reference']}/{above.at[a, 'seeds']} above"
            for a in gap.columns
        ],
    )
    right.set_ylabel(f"R² minus {REFERENCE} (same seed)")
    right.set_xlabel(f"seeds where the arm's R² is above {REFERENCE}'s", fontsize=8)
    right.set_title(f"Paired gap to {REFERENCE}")
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="0.9", zorder=0)
    footnote(
        fig,
        "Each seed re-rarefies the shared table to 1,000 reads and reruns UniFrac, "
        "PCoA and PERMANOVA (999 permutations) for every arm.",
        "Agreement with production SEPP, not accuracy: EMP ASVs have no true position.",
    )
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--run", nargs=2, action="append", required=True, metavar=("SEED", "DIR")
    )
    parser.add_argument("--out-table", type=Path, required=True)
    parser.add_argument("--out-figure", type=Path, required=True)
    args = parser.parse_args()

    permanova = read_runs(args.run)
    summary = r2_replicates(permanova)
    args.out_table.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.out_table, sep="\t", index=False)
    save(figure(permanova, summary), args.out_figure.parent, args.out_figure.name)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
