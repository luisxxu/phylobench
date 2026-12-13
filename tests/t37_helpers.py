import json

import h5py
import numpy as np

BACKBONE = "((G1:1{0},G2:1{1}):1{2},(G3:1{3},G4:2{4}):1{5}){6};"
SEQS = [s * 5 for s in ("ACGTAC", "AGGTAC", "ACCTAC", "ACGAAC", "TCGTAC", "ACGTTC")]
NAMES = [f"asv{i:06d}" for i in range(1, len(SEQS) + 1)]


def write_biom(path, samples, observations, counts):
    """BIOM 2.1 HDF5 with CSR on both axes; counts is samples x observations."""
    counts = np.asarray(counts, float)
    with h5py.File(path, "w") as f:
        f.attrs["id"] = "t37"
        f.attrs["type"] = "OTU table"
        f.attrs["format-url"] = "http://biom-format.org"
        f.attrs["format-version"] = np.array([2, 1])
        f.attrs["generated-by"] = "phylobench tests"
        f.attrs["creation-date"] = "2026-12-12T00:00:00"
        f.attrs["shape"] = np.array([len(observations), len(samples)])
        f.attrs["nnz"] = int((counts > 0).sum())
        for axis, ids, m in (
            ("observation", observations, counts.T),
            ("sample", samples, counts),
        ):
            g = f.create_group(axis)
            g.create_dataset("ids", data=np.array(ids, dtype=h5py.string_dtype()))
            g.create_group("metadata")
            g.create_group("group-metadata")
            rows, cols = np.nonzero(m)
            matrix = g.create_group("matrix")
            matrix.create_dataset("data", data=m[rows, cols])
            matrix.create_dataset("indices", data=cols.astype(np.int32))
            matrix.create_dataset(
                "indptr",
                data=np.concatenate(
                    [[0], np.cumsum(np.bincount(rows, minlength=m.shape[0]))]
                ).astype(np.int32),
            )


EPA_FIELDS = ("edge_num", "likelihood", "like_weight_ratio", "distal_length",
              "pendant_length")  # fmt: skip


def jplace(placements, fields=EPA_FIELDS, tree=BACKBONE):
    """placements: (name, edge, distal, pendant); pplacer-style field order if asked."""
    records = []
    for name, edge, distal, pendant in placements:
        values = {"edge_num": edge, "likelihood": -1.0, "like_weight_ratio": 1.0,
                  "distal_length": distal, "pendant_length": pendant}  # fmt: skip
        records.append({"p": [[values[k] for k in fields]], "n": [name]})
    return json.dumps(
        {
            "tree": tree,
            "placements": records,
            "fields": list(fields),
            "version": 3,
            "metadata": {},
        }  # fmt: skip
    )
