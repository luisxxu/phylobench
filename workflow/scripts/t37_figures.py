"""T37 presentation figures: effect sizes, PCoA, distance agreement, habitat signal."""

import argparse
from pathlib import Path

import duckdb
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from plot_common import APPLES_CAVEAT, arm_color, footnote, save

from phylobench.t37 import ARMS, REFERENCE

# Reference categorical slots 1-3 pass all-pairs CVD checks; the fourth group is a
# neutral grey, so no hue pair falls below the colour-vision floors.
HABITAT_COLORS = {
    "Animal": "#257de0",
    "Plant": "#00b894",
    "Saline": "#f47230",
    "Non-saline": "#555555",
}
AGREEMENT = (
    "Agreement with production SEPP, not accuracy: EMP ASVs have no true position."
)
DIPPER_NOTE = (
    "dipper-m is DIPPER's own insertion tree, not a placement on the shared backbone."
)


def table(con, sql: str, *params):
    return con.execute(sql, [str(p) for p in params]).df()


def effect_sizes(con, results: Path):
    permanova = table(con, "SELECT * FROM read_csv(?)", results / "permanova.tsv")
    mantel = table(con, "SELECT * FROM read_csv(?)", results / "mantel.tsv")
    procrustes = table(con, "SELECT * FROM read_csv(?)", results / "procrustes.tsv")
    panels = [
        (permanova, "r2", "PERMANOVA R² (empo_3)\nhigher = stronger habitat signal"),
        (mantel, "r", "Mantel r vs SEPP\nhigher = more similar distances"),
        (procrustes, "m2", "Procrustes M² vs SEPP\nlower = more similar ordination"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.2), layout="constrained")
    for ax, (df, col, title) in zip(axes, panels, strict=True):
        df = df.set_index("arm").reindex([a for a in ARMS if a in set(df["arm"])])
        y = np.arange(len(df))[::-1]
        ax.barh(y, df[col], color=[arm_color(a) for a in df.index], height=0.6)
        for yi, v in zip(y, df[col], strict=True):
            ax.text(v, yi, f" {v:.3f}", va="center", fontsize=9)
        ax.set_yticks(y, df.index)
        ax.set_xlim(0, df[col].max() * 1.18)
        ax.set_title(title, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
    n = int(permanova["samples"].iat[0])
    p = max(t["p"].max() for t in (permanova, mantel, procrustes))
    fig.suptitle(f"EMP, {n:,} samples; every p ≤ {p:.3f}")
    footnote(fig, AGREEMENT, DIPPER_NOTE, APPLES_CAVEAT)
    return fig


def pcoa(con, results: Path, mapping: Path):
    # One row at 13.33 in wide: fills a 16:9 slide below its title.
    fig, axes = plt.subplots(1, 4, figsize=(13.33, 4.3), layout="constrained")
    reference = None
    for ax, arm in zip(axes.flat, ARMS, strict=True):
        df = table(
            con,
            "SELECT p.sample_id, m.empo_2, "
            "max(coordinate) FILTER (axis = 0) AS pc1, "
            "max(coordinate) FILTER (axis = 1) AS pc2, "
            "max(proportion_explained) FILTER (axis = 0) AS v1, "
            "max(proportion_explained) FILTER (axis = 1) AS v2 "
            "FROM read_parquet(?) p "
            "JOIN read_csv(?, delim='\t', all_varchar=true) m "
            'ON p.sample_id = m."#SampleID" GROUP BY ALL ORDER BY p.sample_id',
            results / f"{arm}.pcoa.parquet",
            mapping,
        )
        xy = df[["pc1", "pc2"]].to_numpy()
        # PCoA axes are defined only up to sign: flip each to agree with SEPP's.
        if reference is None:
            reference = xy
        xy = xy * np.sign((xy * reference).sum(axis=0))
        order = np.random.default_rng(0).permutation(len(df))
        ax.scatter(
            xy[order, 0], xy[order, 1], s=2, alpha=0.5, linewidths=0,
            c=df["empo_2"].iloc[order].map(HABITAT_COLORS),
        )  # fmt: skip
        ax.set_title(arm, color=arm_color(arm), weight="bold")
        ax.set_xlabel(f"PC1 ({df['v1'].iat[0]:.1%})")
        ax.set_ylabel(f"PC2 ({df['v2'].iat[0]:.1%})")
        ax.set_xticks([])
        ax.set_yticks([])
    handles = [
        plt.Line2D([], [], ls="", marker="o", markersize=9, color=c, label=h)
        for h, c in HABITAT_COLORS.items()
    ]
    fig.legend(
        handles=handles, loc="outside upper center", ncols=len(handles),
        frameon=False, fontsize=11,
    )  # fmt: skip
    footnote(
        fig,
        "Unweighted UniFrac PCoA; axis signs matched to SEPP. Colour is empo_2; "
        "PERMANOVA tests the finer empo_3.",
        AGREEMENT,
        DIPPER_NOTE,
    )
    return fig


def sampled_pairs(con, results: Path, pairs: int, seed: int):
    others = [a for a in ARMS if a != REFERENCE]
    con.execute(
        "CREATE TEMP TABLE pairs AS SELECT sample_a, sample_b, distance AS ref "
        f"FROM read_parquet(?) USING SAMPLE reservoir({pairs} ROWS) "
        f"REPEATABLE ({seed})",
        [str(results / f"{REFERENCE}.unifrac.parquet")],
    )
    (n,) = con.execute("SELECT count(*) FROM pairs").fetchone()
    for i, arm in enumerate(others):
        con.execute(
            f"CREATE TEMP TABLE a{i} AS SELECT p.*, d.distance AS arm "
            "FROM pairs p JOIN read_parquet(?) d USING (sample_a, sample_b)",
            [str(results / f"{arm}.unifrac.parquet")],
        )
        (matched,) = con.execute(f"SELECT count(*) FROM a{i}").fetchone()
        if matched != n:
            raise SystemExit(f"{arm}: {matched} of {n} sampled pairs matched")
    return others, n


def agreement(con, results: Path, others: list[str], pairs: int):
    mantel = table(con, "SELECT * FROM read_csv(?)", results / "mantel.tsv").set_index(
        "arm"
    )
    fig, axes = plt.subplots(1, len(others), figsize=(11, 3.9), layout="constrained")
    for i, (ax, arm) in enumerate(zip(axes, others, strict=True)):
        df = con.execute(f"SELECT ref, arm FROM a{i}").df()
        ax.hexbin(df["ref"], df["arm"], gridsize=60, bins="log", cmap="Blues", mincnt=1)
        lo = min(df["ref"].min(), df["arm"].min())
        ax.plot([lo, 1], [lo, 1], color="black", lw=1, ls="--")
        ax.set_title(
            f"{arm}: Mantel r = {mantel.loc[arm, 'r']:.3f}", color=arm_color(arm)
        )
        ax.set_xlabel(f"{REFERENCE} UniFrac")
        ax.set_ylabel(f"{arm} UniFrac")
        ax.set_aspect("equal")
    fig.suptitle(
        f"Pairwise unweighted UniFrac vs SEPP ({pairs:,} random sample pairs); "
        "dashed = 1:1"
    )
    footnote(fig, AGREEMENT, DIPPER_NOTE, "Mantel r is computed on all pairs.")
    return fig


def habitat_signal(con, mapping: Path, others: list[str]):
    con.execute(
        'CREATE TEMP TABLE habitat AS SELECT "#SampleID" AS sample_id, empo_3 '
        "FROM read_csv(?, delim='\t', all_varchar=true)",
        [str(mapping)],
    )
    columns = {
        REFERENCE: ("a0", "ref"),
        **{a: (f"a{i}", "arm") for i, a in enumerate(others)},
    }
    fig, ax = plt.subplots(figsize=(7, 3.8), layout="constrained")
    for x, (arm, (name, col)) in enumerate(columns.items()):
        df = con.execute(
            f"SELECT p.{col} AS d, ha.empo_3 = hb.empo_3 AS same FROM {name} p "
            "JOIN habitat ha ON ha.sample_id = p.sample_a "
            "JOIN habitat hb ON hb.sample_id = p.sample_b"
        ).df()
        groups = [df.loc[df["same"], "d"], df.loc[~df["same"], "d"]]
        parts = ax.boxplot(
            groups, positions=[x * 3, x * 3 + 1], widths=0.8, showfliers=False,
            patch_artist=True,
        )  # fmt: skip
        for box, median, alpha in zip(
            parts["boxes"], parts["medians"], (1.0, 0.35), strict=True
        ):
            box.set_facecolor(arm_color(arm))
            box.set_alpha(alpha)
            median.set_color("white" if alpha == 1.0 else "black")
        gap = groups[1].median() - groups[0].median()
        ax.text(x * 3 + 0.5, 1.0, f"Δ median {gap:.3f}", ha="center", fontsize=8)
    ax.set_xticks(
        [x * 3 + o for x in range(len(columns)) for o in (0, 1)],
        [f"{a}\nsame" if o == 0 else "\ndifferent" for a in columns for o in (0, 1)],
        fontsize=8,
    )
    ax.set_ylabel("Unweighted UniFrac")
    ax.set_ylim(top=1.05)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Samples from the same habitat (empo_3) are closer, under every tool")
    footnote(
        fig,
        AGREEMENT,
        "Boxes: median and quartiles over the sampled pairs; whiskers 1.5 IQR.",
    )
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--mapping", type=Path, required=True)
    parser.add_argument("--pairs", type=int, default=1_000_000)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()

    con = duckdb.connect()
    save(effect_sizes(con, args.results), args.outdir, "t37_effect_sizes.png")
    save(pcoa(con, args.results, args.mapping), args.outdir, "t37_pcoa.png")
    others, pairs = sampled_pairs(con, args.results, args.pairs, args.seed)
    save(
        agreement(con, args.results, others, pairs),
        args.outdir,
        "t37_agreement.png",
    )
    save(
        habitat_signal(con, args.mapping, others), args.outdir, "t37_habitat_signal.png"
    )


if __name__ == "__main__":
    main()
