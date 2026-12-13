"""One arm's insertion tree (miint): a jplace's top placements resolved into its
tree, or a tool's own Newick insertion tree as is (see phylobench.t37.NEWICK_ARMS)."""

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
    parser.add_argument("--input", type=Path, required=True, help=".jplace or .nwk")
    parser.add_argument("--miint-version", required=True)
    parser.add_argument("--memory-limit", required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    con = connect(args.miint_version, args.memory_limit, args.threads)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    if args.input.suffix == ".nwk":
        con.execute(
            f"COPY (SELECT * FROM read_newick(?)) TO '{args.out}' (FORMAT parquet)",
            [str(args.input)],
        )
        print(f"{args.input}: tool's own insertion tree")
        return
    doc = parse_jplace(args.input.read_text())
    placements = pd.DataFrame(placement_rows(doc))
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
    con.execute(
        "COPY (SELECT * FROM tree_resolve_placement('backbone', 'placements')) "
        f"TO '{args.out}' (FORMAT parquet)"
    )
    print(f"{args.input}: {len(placements)} placed queries")


if __name__ == "__main__":
    main()
