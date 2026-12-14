"""One arm's insertion tree (miint): a jplace's top placements resolved into its
tree, or a tool's own Newick insertion tree as is (see phylobench.t37.NEWICK_ARMS).

With --midpoint-backbone, every arm is instead resolved onto that jplace's backbone,
each query at the midpoint of its top edge with pendant 0 (phylobench.t37.midpoint_doc);
a Newick arm is first mapped to edges by phylobench.dipper_adapter."""

import argparse
import json
import re
import tempfile
from pathlib import Path

import pandas as pd
from t37_common import connect

from phylobench.dipper_adapter import dipper_to_jplace
from phylobench.jplace import parse_jplace
from phylobench.t37 import fasta_records, midpoint_doc, placement_rows


def midpoint_input(path: Path, backbone_jplace: Path, queries: Path) -> dict:
    backbone = re.sub(r"\{\d+\}", "", parse_jplace(backbone_jplace.read_text())["tree"])
    if path.suffix == ".nwk":
        names = list(fasta_records(queries.read_text()).values())
        doc = dipper_to_jplace(path.read_text(), backbone, names)
    else:
        doc = parse_jplace(path.read_text())
    return midpoint_doc(doc, backbone)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help=".jplace or .nwk")
    parser.add_argument("--miint-version", required=True)
    parser.add_argument("--memory-limit", required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--midpoint-backbone", type=Path, help="jplace of the backbone")
    parser.add_argument(
        "--queries", type=Path, help="FASTA; needed for a .nwk midpoint"
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    con = connect(args.miint_version, args.memory_limit, args.threads)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    if args.midpoint_backbone:
        doc = midpoint_input(args.input, args.midpoint_backbone, args.queries)
    elif args.input.suffix == ".nwk":
        con.execute(
            f"COPY (SELECT * FROM read_newick(?)) TO '{args.out}' (FORMAT parquet)",
            [str(args.input)],
        )
        print(f"{args.input}: tool's own insertion tree")
        return
    else:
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
    # APPLES-2 writes its own least-squares backbone, with negative branch lengths;
    # UniFrac needs non-negative ones, so they are clamped to 0 and counted.
    (edges,) = con.execute(
        "SELECT count(*) FROM backbone WHERE branch_length < 0"
    ).fetchone()
    con.execute("UPDATE backbone SET branch_length = 0 WHERE branch_length < 0")
    (moved,) = con.execute(
        "SELECT count(*) FROM placements p JOIN backbone b USING (edge_id) "
        "WHERE p.distal_length < 0 OR p.pendant_length < 0 "
        "OR p.distal_length > b.branch_length"
    ).fetchone()
    con.execute(
        "UPDATE placements p SET "
        "distal_length = least(greatest(p.distal_length, 0), b.branch_length), "
        "pendant_length = greatest(p.pendant_length, 0) "
        "FROM backbone b WHERE p.edge_id = b.edge_id"
    )
    print(f"clamped: {edges} negative backbone edges, {moved} placements")
    con.execute(
        "COPY (SELECT * FROM tree_resolve_placement('backbone', 'placements')) "
        f"TO '{args.out}' (FORMAT parquet)"
    )
    print(f"{args.input}: {len(placements)} placed queries")


if __name__ == "__main__":
    main()
