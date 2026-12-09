import argparse
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from phylobench.qiita import DIMENSIONS, PERMUTATIONS, procrustes, procrustes_p  # noqa: E402


def read_coords(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", index_col="sample_id").iloc[:, :DIMENSIONS]


def plot(x, y_fit, title: str, out: Path) -> None:
    fig, ax = plt.subplots(figsize=(6, 6))
    for (x1, x2), (y1, y2) in zip(x[:, :2], y_fit[:, :2], strict=True):
        ax.plot([x1, y1], [x2, y2], color="0.75", linewidth=0.5, zorder=1)
    ax.scatter(x[:, 0], x[:, 1], s=10, label="sepp-prod (reference)", zorder=2)
    ax.scatter(y_fit[:, 0], y_fit[:, 1], s=10, label="bscampp (fitted)", zorder=2)
    ax.set(xlabel="Axis 1", ylabel="Axis 2", title=title)
    ax.legend()
    fig.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(
        description="Procrustes of bscampp's PCoA onto sepp-prod's, per metric."
    )
    parser.add_argument("--dataset", required=True)
    parser.add_argument(
        "--pair", nargs=3, action="append", required=True,
        metavar=("METRIC", "REFERENCE_TSV", "OTHER_TSV"),
    )  # fmt: skip
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    rows = []
    for metric, reference, other in args.pair:
        x, y = read_coords(Path(reference)), read_coords(Path(other))
        if set(x.index) != set(y.index):
            raise SystemExit(f"{metric}: the two ordinations have different samples")
        y = y.loc[x.index]
        x_std, y_fit, m2 = procrustes(x.to_numpy(), y.to_numpy())
        p = procrustes_p(x.to_numpy(), y.to_numpy(), PERMUTATIONS, args.seed)
        plot(x_std, y_fit, f"{args.dataset} {metric}: M² = {m2:.4f}, p = {p:.3g}",
             args.out_dir / metric / "procrustes.png")  # fmt: skip
        rows.append(
            {
                "dataset": args.dataset,
                "metric": metric,
                "reference": "sepp-prod",
                "other": "bscampp",
                "n_samples": len(x),
                "dimensions": x.shape[1],
                "m2": m2,
                "p": p,
                "permutations": PERMUTATIONS,
                "seed": args.seed,
            }
        )
    table = pd.DataFrame(rows)
    table.to_csv(args.out, sep="\t", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
