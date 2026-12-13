"""Unweighted UniFrac, PCoA and PERMANOVA for one arm's insertion tree (miint)."""

import argparse
from pathlib import Path

import pandas as pd
from t37_common import connect

from phylobench.t37 import PCOA_DIMS, r_squared


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arm", required=True)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--tree", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--category", required=True)
    parser.add_argument("--permutations", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--miint-version", required=True)
    parser.add_argument("--memory-limit", required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--out-distances", type=Path, required=True)
    parser.add_argument("--out-pcoa", type=Path, required=True)
    parser.add_argument("--out-permanova", type=Path, required=True)
    args = parser.parse_args()

    con = connect(args.miint_version, args.memory_limit, args.threads)
    con.execute("CREATE TABLE ft AS SELECT * FROM read_parquet(?)", [str(args.table)])
    con.execute("CREATE TABLE tr AS SELECT * FROM read_parquet(?)", [str(args.tree)])
    con.execute(
        "CREATE TABLE md AS SELECT * FROM read_parquet(?)", [str(args.metadata)]
    )
    con.execute(
        "CREATE TABLE d AS SELECT sample_a, sample_b, distance FROM "
        "unifrac_distances('ft', 'tr', variant := 'unweighted', "
        f"threads := {args.threads})"
    )
    con.execute(
        "CREATE TABLE p AS SELECT sample_id, axis, coordinate, proportion_explained "
        f"FROM pcoa('d', n_dims := {PCOA_DIMS}, seed := {args.seed}, "
        f"threads := {args.threads})"
    )
    f_stat, groups, p_value, permutations = con.execute(
        "SELECT f_stat, n_groups, p_value, n_permutations FROM permanova('d', 'md', "
        f"n_permutations := {args.permutations}, variables := ['{args.category}'], "
        f"seed := {args.seed}, threads := {args.threads})"
    ).fetchone()
    (n,) = con.execute("SELECT count(DISTINCT sample_id) FROM ft").fetchone()

    for out in (args.out_distances, args.out_pcoa, args.out_permanova):
        out.parent.mkdir(parents=True, exist_ok=True)
    con.execute(f"COPY d TO '{args.out_distances}' (FORMAT parquet)")
    con.execute(f"COPY p TO '{args.out_pcoa}' (FORMAT parquet)")
    row = pd.DataFrame(
        [
            {
                "arm": args.arm,
                "variable": args.category,
                "samples": n,
                "groups": groups,
                "pseudo_f": f_stat,
                "r2": r_squared(f_stat, n, groups),
                "p": p_value,
                "permutations": permutations,
            }
        ]
    )
    row.to_csv(args.out_permanova, sep="\t", index=False)
    print(row.to_string(index=False))


if __name__ == "__main__":
    main()
