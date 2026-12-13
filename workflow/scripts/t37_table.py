"""One shared rarefied table: EMP ASVs every arm placed, rarefied once (miint)."""

import argparse
from pathlib import Path

import pandas as pd
from t37_common import check_sha256, connect

from phylobench.t37 import fasta_records, sample_subset


def stage(con, name: str, table: str) -> dict:
    features, samples, reads = con.execute(
        f"SELECT count(DISTINCT feature_id), count(DISTINCT sample_id), "
        f"coalesce(sum(value), 0) FROM {table}"
    ).fetchone()
    return {
        "stage": name,
        "features": features,
        "samples": samples,
        "reads": int(reads),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--biom", type=Path, required=True)
    parser.add_argument("--biom-sha256", required=True)
    parser.add_argument("--mapping", type=Path, required=True)
    parser.add_argument("--mapping-sha256", required=True)
    parser.add_argument("--queries", type=Path, required=True)
    parser.add_argument(
        "--tree", nargs=2, action="append", metavar=("ARM", "PARQUET"), required=True
    )
    parser.add_argument("--category", required=True)
    parser.add_argument("--depth", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--samples", type=int)
    parser.add_argument("--miint-version", required=True)
    parser.add_argument("--memory-limit", required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--out-table", type=Path, required=True)
    parser.add_argument("--out-metadata", type=Path, required=True)
    parser.add_argument("--out-retained", type=Path, required=True)
    args = parser.parse_args()

    check_sha256(args.biom, args.biom_sha256)
    check_sha256(args.mapping, args.mapping_sha256)
    names = fasta_records(args.queries.read_text())
    con = connect(args.miint_version, args.memory_limit, args.threads)
    con.register(
        "names_df",
        pd.DataFrame({"feature_id": list(names), "name": list(names.values())}),
    )
    con.execute("CREATE TABLE raw AS SELECT * FROM read_biom(?)", [str(args.biom)])
    con.execute(
        'CREATE TABLE meta AS SELECT "#SampleID" AS sample_id, '
        f"\"{args.category}\" FROM read_csv(?, delim = '\\t', header = true, "
        f'all_varchar = true) WHERE "{args.category}" IS NOT NULL',
        [str(args.mapping)],
    )
    rows = [stage(con, "biom", "raw")]

    con.execute(
        "CREATE TABLE queried AS SELECT r.sample_id, n.name AS feature_id, r.value "
        "FROM raw r JOIN names_df n USING (feature_id)"
    )
    rows.append(stage(con, "emp-100k", "queried"))

    placed = " INTERSECT ".join(
        f"SELECT name FROM read_parquet('{path}') WHERE is_tip" for _, path in args.tree
    )
    con.execute(
        "CREATE TABLE shared AS SELECT * FROM queried "
        f"WHERE feature_id IN ({placed}) AND sample_id IN (SELECT sample_id FROM meta)"
    )
    rows.append(stage(con, "placed-by-all-arms", "shared"))

    con.execute(
        "CREATE TABLE rarefied AS SELECT * FROM "
        f"rarefy_feature_table('shared', depth := {args.depth}, seed := {args.seed})"
    )
    rows.append(stage(con, f"rarefied-{args.depth}", "rarefied"))

    ids = [
        s for (s,) in con.execute("SELECT DISTINCT sample_id FROM rarefied").fetchall()
    ]
    con.register(
        "keep_df",
        pd.DataFrame({"sample_id": sample_subset(ids, args.samples, args.seed)}),
    )
    con.execute(
        "CREATE TABLE final AS SELECT * FROM rarefied "
        "WHERE sample_id IN (SELECT sample_id FROM keep_df)"
    )
    if args.samples is not None:
        rows.append(stage(con, f"subset-{args.samples}", "final"))

    for out in (args.out_table, args.out_metadata, args.out_retained):
        out.parent.mkdir(parents=True, exist_ok=True)
    con.execute(f"COPY final TO '{args.out_table}' (FORMAT parquet)")
    con.execute(
        "COPY (SELECT * FROM meta WHERE sample_id IN (SELECT sample_id FROM keep_df) "
        f"ORDER BY sample_id) TO '{args.out_metadata}' (FORMAT parquet)"
    )
    retained = pd.DataFrame(rows)
    retained.to_csv(args.out_retained, sep="\t", index=False)
    print(retained.to_string(index=False))


if __name__ == "__main__":
    main()
