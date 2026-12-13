"""Each arm against sepp-prod: Mantel on UniFrac, Procrustes on PCoA (miint)."""

import argparse
from pathlib import Path

import pandas as pd
from t37_common import connect

from phylobench.t37 import PCOA_DIMS, REFERENCE, mantel, square


def matrix(con, path: Path, ids: list[str]):
    pairs = con.execute(
        "SELECT sample_a, sample_b, distance FROM read_parquet(?)", [str(path)]
    ).fetchnumpy()
    return square(ids, pairs["sample_a"], pairs["sample_b"], pairs["distance"])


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
    ids = [
        s
        for (s,) in con.execute(
            "SELECT DISTINCT sample_id FROM read_parquet(?) ORDER BY 1", [str(ref_pcoa)]
        ).fetchall()
    ]
    reference = matrix(con, ref_dist, ids)
    con.execute(
        "CREATE TABLE ref_pcoa AS "
        "SELECT sample_id, axis, coordinate FROM read_parquet(?)",
        [str(ref_pcoa)],
    )

    mantel_rows, procrustes_rows = [], []
    for arm, (dist, pcoa, _) in arms.items():
        if arm == REFERENCE:
            continue
        r, p = mantel(reference, matrix(con, dist, ids), args.permutations, args.seed)
        mantel_rows.append(
            {"reference": REFERENCE, "arm": arm, "samples": len(ids), "r": r, "p": p,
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
            {"reference": REFERENCE, "arm": arm, "samples": len(ids), "dims": PCOA_DIMS,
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
