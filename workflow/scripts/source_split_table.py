import argparse
from pathlib import Path

import pandas as pd

from phylobench.summaries import source_split


def main():
    parser = argparse.ArgumentParser(
        description="Print the T33 split by query source against sepp-prod."
    )
    parser.add_argument("--accuracy", type=Path, default="results/accuracy.tsv")
    parser.add_argument("--heldout", type=Path, default="data/gg2/heldout.tsv")
    parser.add_argument("--dataset", default="gg2")
    args = parser.parse_args()

    accuracy = pd.read_csv(
        args.accuracy, sep="\t", usecols=["run_id", "query", "edge_dist"]
    )
    accuracy = accuracy[accuracy["run_id"].str.startswith(f"{args.dataset}/")]
    heldout = pd.read_csv(args.heldout, sep="\t")
    groups = heldout[heldout["query"] == 1].set_index("leaf")["group"]

    table = source_split(accuracy, groups).sort_values(
        ["backbone", "region", "arm", "source"], kind="stable"
    )
    print(
        "exploratory (T33): split chosen after T22 and T30; descriptive, no verdict.\n"
        "within_diff, within_lower: fraction within 3 edges, tool minus sepp-prod, "
        "one-sided 95% lower bound (cluster bootstrap).\n"
        "mean, ci_lo, ci_hi: edge-distance difference, tool minus sepp-prod, "
        "95% CI (per-query bootstrap, as in T22)."
    )
    print(table.to_string(index=False, float_format=lambda x: f"{x:.4f}"))


if __name__ == "__main__":
    main()
