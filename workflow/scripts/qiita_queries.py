import argparse
import hashlib
from pathlib import Path

import h5py
import numpy as np
import treeswift

from phylobench.qiita import asv_failures, asv_table, row_sums, top_ids

BIOM_FORMAT_VERSION = [2, 1]


def read_biom(biom: Path) -> tuple[list[str], np.ndarray]:
    """Observation IDs and their total counts."""
    with h5py.File(biom, "r") as f:
        version = f.attrs["format-version"].tolist()
        if version != BIOM_FORMAT_VERSION:
            raise SystemExit(f"{biom}: format-version {version}, expected 2.1")
        ids = [i.decode("ascii") for i in f["observation/ids"][:]]
        matrix = f["observation/matrix"]
        totals = row_sums(matrix["indptr"][:], matrix["data"][:])
    return ids, totals


def main():
    parser = argparse.ArgumentParser(
        description="Write a Qiita BIOM's ASVs as short-named FASTA plus the name map."
    )
    parser.add_argument("--biom", type=Path, required=True)
    parser.add_argument("--backbone-tree", type=Path, required=True)
    parser.add_argument("--top", type=int, help="keep only the n most abundant ASVs")
    parser.add_argument("--out-fasta", type=Path, required=True)
    parser.add_argument("--out-names", type=Path, required=True)
    args = parser.parse_args()

    print(f"{args.biom} sha256 {hashlib.sha256(args.biom.read_bytes()).hexdigest()}")
    ids, totals = read_biom(args.biom)
    bad = asv_failures(ids)
    if bad:
        raise SystemExit(f"{len(bad)} observation IDs are not unique ACGT: {bad[:3]}")
    if args.top:
        ids = top_ids(ids, totals, args.top)
    table = asv_table(ids)
    leaves = set(
        treeswift.read_tree_newick(str(args.backbone_tree)).labels(internal=False)
    )
    collisions = sorted(leaves.intersection(name for name, _ in table))
    if collisions:
        raise SystemExit(f"ASV names collide with backbone leaves: {collisions[:3]}")

    args.out_fasta.parent.mkdir(parents=True, exist_ok=True)
    args.out_fasta.write_text("".join(f">{name}\n{asv}\n" for name, asv in table))
    args.out_names.write_text(
        "name\tfeature_id\n" + "".join(f"{name}\t{asv}\n" for name, asv in table)
    )
    print(f"{len(table)} ASVs written")


if __name__ == "__main__":
    main()
