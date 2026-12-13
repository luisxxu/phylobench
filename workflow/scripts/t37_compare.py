"""Each arm against sepp-prod: Mantel on UniFrac, Procrustes on PCoA (miint)."""

import argparse
from pathlib import Path

import pandas as pd
from t37_common import connect

from phylobench.t37 import PCOA_DIMS, REFERENCE, mantel, square


def matrix(con, path: Path, n: int):
    # Names are joined to indices here: np.isin on object arrays is O(pairs x ids).
    pairs = con.execute(
        "SELECT coalesce(a.idx, -1) AS i, coalesce(b.idx, -1) AS j, p.distance "
        "FROM read_parquet(?) p "
        "LEFT JOIN ids a ON p.sample_a = a.sample_id "
        "LEFT JOIN ids b ON p.sample_b = b.sample_id",
        [str(path)],
    ).fetchnumpy()
    return square(n, pairs["i"], pairs["j"], pairs["distance"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--arm", nargs=4, action="append", required=True,
        metavar=("ARM", "DISTANCES", "PCOA", "PERMANOVA"),
    )  # fmt: skip
    parser.add_argument("--permutations", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--miint-version", required=True)
    parser.add_argument("--memory-limit", required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--out-permanova", type=Path, required=True)
    parser.add_argument("--out-mantel", type=Path, required=True)
    parser.add_argument("--out-procrustes", type=Path, required=True)
    args = parser.parse_args()

    arms = {arm: (Path(d), Path(p), Path(t)) for arm, d, p, t in args.arm}
    if REFERENCE not in arms:
        raise SystemExit(f"no {REFERENCE} arm")
    con = connect(args.miint_version, args.memory_limit, args.threads)
    ref_dist, ref_pcoa, _ = arms[REFERENCE]
    con.execute(
        "CREATE TABLE ids AS SELECT sample_id, "
        "(row_number() OVER (ORDER BY sample_id) - 1)::BIGINT AS idx "
        "FROM (SELECT DISTINCT sample_id FROM read_parquet(?))",
        [str(ref_pcoa)],
    )
    (n,) = con.execute("SELECT count(*) FROM ids").fetchone()
    reference = matrix(con, ref_dist, n)
    con.execute(
        "CREATE TABLE ref_pcoa AS "
        "SELECT sample_id, axis, coordinate FROM read_parquet(?)",
        [str(ref_pcoa)],
    )

    mantel_rows, procrustes_rows = [], []
    for arm, (dist, pcoa, _) in arms.items():
        if arm == REFERENCE:
            continue
        r, p = mantel(reference, matrix(con, dist, n), args.permutations, args.seed)
        mantel_rows.append(
            {"reference": REFERENCE, "arm": arm, "samples": n, "r": r, "p": p,
             "permutations": args.permutations}
        )  # fmt: skip
        con.execute(
            "CREATE OR REPLACE TABLE arm_pcoa AS "
            "SELECT sample_id, axis, coordinate FROM read_parquet(?)",
            [str(pcoa)],
        )
        m2, p = con.execute(
            "SELECT DISTINCT m2, pvalue FROM procrustes("
            f"'ref_pcoa', 'arm_pcoa', n_dims := {PCOA_DIMS}, "
            f"permutations := {args.permutations}, seed := {args.seed})"
        ).fetchone()
        procrustes_rows.append(
            {"reference": REFERENCE, "arm": arm, "samples": n, "dims": PCOA_DIMS,
             "m2": m2, "p": p, "permutations": args.permutations}
        )  # fmt: skip

    for out in (args.out_permanova, args.out_mantel, args.out_procrustes):
        out.parent.mkdir(parents=True, exist_ok=True)
    permanova = pd.concat([pd.read_csv(t, sep="\t") for _, _, t in arms.values()])
    permanova.to_csv(args.out_permanova, sep="\t", index=False)
    pd.DataFrame(mantel_rows).to_csv(args.out_mantel, sep="\t", index=False)
    pd.DataFrame(procrustes_rows).to_csv(args.out_procrustes, sep="\t", index=False)
    print(permanova.to_string(index=False))
    print(pd.DataFrame(mantel_rows).to_string(index=False))
    print(pd.DataFrame(procrustes_rows).to_string(index=False))


if __name__ == "__main__":
    main()
