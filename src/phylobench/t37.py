"""EMP beta diversity across placement arms (T37, docs/runbook-t37.md)."""

import numpy as np
import pandas as pd

from phylobench.accuracy import jplace_edge_nodes, prepare_backbone
from phylobench.jplace import edge_numbered_tree, numbered_doc, top_placements

ARMS = ("sepp-prod", "bscampp", "apples2", "dipper-m")
REFERENCE = "sepp-prod"
PCOA_DIMS = 5
# The DIPPER adapter's jplace keeps only the edge (distal/pendant are null), so dipper-m
# uses DIPPER's own output tree, which already holds every query with branch lengths.
NEWICK_ARMS = ("dipper-m",)


def tree_input(inputs: str, arm: str) -> str:
    """The copied cluster file an arm's insertion tree is built from."""
    return f"{inputs}/{arm}.nwk" if arm in NEWICK_ARMS else f"{inputs}/{arm}.jplace"


def run_seed(t37: dict, run: str) -> int:
    """A run's rarefaction and permutation seed: its own, else the T37 default."""
    return t37["runs"][run].get("seed", t37["seed"])


def tree_dir(t37: dict, run: str) -> str:
    """Where a run's insertion trees are: as placed, or midpoint/pendant-0."""
    insertion = t37["runs"][run].get("insertion", "placed")
    return (
        "results/t37/trees" if insertion == "placed" else "results/t37/trees-midpoint"
    )


def replicate_runs(t37: dict) -> list[str]:
    """Full-size, as-placed runs: they differ only in seed."""
    return [
        name
        for name, run in t37["runs"].items()
        if "samples" not in run and run.get("insertion", "placed") == "placed"
    ]


def r2_replicates(permanova: pd.DataFrame) -> pd.DataFrame:
    """Per arm, PERMANOVA R² across seeds and its paired gap to the reference arm.

    `permanova` has one row per (seed, arm); a gap is arm minus reference at one seed.
    """
    r2 = permanova.pivot(index="seed", columns="arm", values="r2")
    gap = r2.sub(r2[REFERENCE], axis=0)
    return (
        pd.DataFrame(
            {
                "seeds": r2.count(),
                "r2_mean": r2.mean(),
                "r2_sd": r2.std(),
                "r2_min": r2.min(),
                "r2_max": r2.max(),
                "gap_mean": gap.mean(),
                "gap_min": gap.min(),
                "gap_max": gap.max(),
                "seeds_above_reference": (gap > 0).sum(),
            }
        )
        .reindex([a for a in ARMS if a in r2.columns])
        .rename_axis("arm")
        .reset_index()
    )


def midpoint_doc(doc: dict, backbone_newick: str) -> dict:
    """Each query's top edge, matched by split onto the backbone, at its midpoint.

    Pendant lengths are 0, so arms differ only in the edge they chose: no tool's own
    branch lengths (APPLES-2's re-estimated backbone, DIPPER's query branches) remain.
    """
    backbone = prepare_backbone(backbone_newick)
    out = numbered_doc(backbone_newick)
    _, edges = edge_numbered_tree(out["tree"])
    number_of: dict[int, int] = {}
    for number, node in sorted(jplace_edge_nodes(out["tree"], backbone).items()):
        number_of.setdefault(node, number)
    node_of = jplace_edge_nodes(doc["tree"], backbone)
    out["placements"] = []
    for p in top_placements(doc):
        edge = number_of[node_of[p.edge_num]]
        out["placements"].append(
            {
                "p": [[edge, 1.0, (edges[edge].edge_length or 0) / 2, 0.0]],
                "n": [p.query],
            }
        )
    return out


def placement_rows(doc: dict) -> list[dict]:
    """Top-LWR placement per query, as miint tree_resolve_placement rows.

    miint's read_jplace macro reads p[0] in a fixed field order and only the first
    `nm` name; pplacer/SEPP write fields alphabetically and epa-ng merges identical
    queries into one record, so placements are read here instead.
    """
    return [
        {
            "fragment_id": p.query,
            "edge_id": p.edge_num,
            "like_weight_ratio": p.like_weight_ratio,
            "distal_length": p.distal_length,
            "pendant_length": p.pendant_length,
        }
        for p in top_placements(doc)
    ]


def fasta_records(text: str) -> dict[str, str]:
    """Sequence -> name for a FASTA of single-line records."""
    lines = text.split()
    names, seqs = lines[0::2], lines[1::2]
    if any(not n.startswith(">") for n in names) or len(names) != len(seqs):
        raise ValueError("expected single-line FASTA records")
    return dict(zip(seqs, (n[1:] for n in names), strict=True))


def sample_subset(ids: list[str], n: int | None, seed: int) -> list[str]:
    """All IDs sorted, or the first n of a seeded permutation of them."""
    ordered = sorted(ids)
    if n is None:
        return ordered
    if n > len(ordered):
        raise ValueError(f"asked for {n} samples but only {len(ordered)} remain")
    order = np.random.default_rng(seed).permutation(len(ordered))
    return sorted(ordered[i] for i in order[:n].tolist())


def r_squared(f_stat: float, n: int, groups: int) -> float:
    """PERMANOVA R^2 (SS_between / SS_total) recovered from pseudo-F."""
    between = f_stat * (groups - 1)
    return between / (between + n - groups)


def square(n: int, i: np.ndarray, j: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Symmetric n x n matrix from (row, column, distance) pairs, zero diagonal."""
    if not (((i >= 0) & (i < n)).all() and ((j >= 0) & (j < n)).all()):
        raise ValueError("pair index outside the matrix")
    m = np.zeros((n, n))
    m[i, j] = d
    m[j, i] = d
    return m


def _standardized(m: np.ndarray) -> np.ndarray:
    upper = m[np.triu_indices_from(m, 1)]
    z = (m - upper.mean()) / (upper.std() * np.sqrt(upper.size))
    np.fill_diagonal(z, 0)
    return z


def mantel(
    x: np.ndarray, y: np.ndarray, permutations: int = 999, seed: int = 0
) -> tuple[float, float]:
    """Pearson Mantel r and two-sided permutation p, as scikit-bio's mantel.

    Standardized off-diagonal entries make r = sum over i<j of zx*zy, i.e. half the
    full-matrix sum, so each permutation needs one reindex and no triangle copy.
    """
    if x.shape != y.shape or x.shape[0] != x.shape[1]:
        raise ValueError(f"need equal square matrices: {x.shape} vs {y.shape}")
    zx, zy = _standardized(x), _standardized(y)
    r = float(np.einsum("ij,ij->", zx, zy) / 2)
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        p = rng.permutation(len(zy))
        hits += abs(np.einsum("ij,ij->", zx, zy[np.ix_(p, p)]) / 2) >= abs(r)
    return r, (hits + 1) / (permutations + 1)
