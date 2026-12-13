"""One arm's insertion tree: top placements resolved into its jplace tree (miint)."""

import argparse
import json
import tempfile
from pathlib import Path

import pandas as pd
from t37_common import connect

from phylobench.jplace import parse_jplace
from phylobench.t37 import placement_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jplace", type=Path, required=True)
    parser.add_argument("--miint-version", required=True)
    parser.add_argument("--memory-limit", required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    doc = parse_jplace(args.jplace.read_text())
    placements = pd.DataFrame(placement_rows(doc))
    con = connect(args.miint_version, args.memory_limit, args.threads)
    with tempfile.TemporaryDirectory() as tmp:
        # read_jplace_newick parses the whole file as strict JSON; pplacer's bare
        # nan/inf rows would break it, so only the tree is handed over.
        tree_only = Path(tmp) / "tree.jplace"
        tree_only.write_text(json.dumps({"tree": doc["tree"], "placements": []}))
        con.execute(
            "CREATE TABLE backbone AS SELECT * FROM read_jplace_newick(?)",
            [str(tree_only)],
        )
    con.register("placements_df", placements)
    con.execute("CREATE TABLE placements AS SELECT * FROM placements_df")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    con.execute(
        "COPY (SELECT * FROM tree_resolve_placement('backbone', 'placements')) "
        f"TO '{args.out}' (FORMAT parquet)"
    )
    print(f"{args.jplace}: {len(placements)} placed queries")


if __name__ == "__main__":
    main()
