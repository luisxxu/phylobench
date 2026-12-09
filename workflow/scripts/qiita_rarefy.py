"""Runs in envs/qiime2.yaml (biom-format as QIIME 2 2026.7 ships it)."""

import argparse
from pathlib import Path

import biom
import pandas as pd

from phylobench.qiita import placed_names, retained_rows


def main():
    parser = argparse.ArgumentParser(
        description="Rarefy a Qiita table once, over the ASVs every arm placed."
    )
    parser.add_argument("--biom", type=Path, required=True)
    parser.add_argument("--names", type=Path, required=True)
    parser.add_argument(
        "--tree", nargs=2, action="append", metavar=("ARM", "TOG_TREE"), required=True
    )
    parser.add_argument("--depth", type=int, required=True)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--out-biom", type=Path, required=True)
    parser.add_argument("--out-retained", type=Path, required=True)
    args = parser.parse_args()

    names = pd.read_csv(args.names, sep="\t")
    to_name = dict(zip(names["feature_id"], names["name"], strict=True))
    table = biom.load_table(str(args.biom))
    table = table.filter(to_name, axis="observation", inplace=False)
    table.update_ids(to_name, axis="observation", inplace=True)
    totals = dict(
        zip(table.ids("observation"), table.sum("observation").astype(int).tolist())
    )

    placed = {arm: placed_names(Path(tree).read_text()) for arm, tree in args.tree}
    rows = pd.DataFrame(retained_rows(totals, placed))
    shared = set.intersection(*placed.values())

    table = table.filter(shared & totals.keys(), axis="observation", inplace=False)
    n_samples = table.shape[1]
    table = table.subsample(args.depth, axis="sample", seed=args.seed)
    table.remove_empty(axis="observation", inplace=True)
    rows["samples"] = table.shape[1]
    rows["samples_total"] = n_samples
    rows["depth"] = args.depth

    args.out_biom.parent.mkdir(parents=True, exist_ok=True)
    with biom.util.biom_open(str(args.out_biom), "w") as f:
        table.to_hdf5(f, "phylobench qiita_rarefy")
    rows.to_csv(args.out_retained, sep="\t", index=False)
    print(rows.to_string(index=False))


if __name__ == "__main__":
    main()
