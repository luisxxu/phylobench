"""EMP beta diversity across placement arms (T37, docs/runbook-t37.md)."""

import numpy as np

from phylobench.jplace import top_placements

ARMS = ("sepp-prod", "bscampp", "apples2", "dipper-m")
REFERENCE = "sepp-prod"
PCOA_DIMS = 5
# The DIPPER adapter's jplace keeps only the edge (distal/pendant are null), so dipper-m
# uses DIPPER's own output tree, which already holds every query with branch lengths.
NEWICK_ARMS = ("dipper-m",)


def tree_input(inputs: str, arm: str) -> str:
    """The copied cluster file an arm's insertion tree is built from."""
    return f"{inputs}/{arm}.nwk" if arm in NEWICK_ARMS else f"{inputs}/{arm}.jplace"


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


def square(ids: list[str], a: np.ndarray, b: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Symmetric matrix over sorted ids from (a, b, distance) pairs, zero diagonal."""
    order = np.asarray(sorted(ids))
    if not (np.isin(a, order).all() and np.isin(b, order).all()):
        raise ValueError("pair names outside ids")
    i, j = np.searchsorted(order, a), np.searchsorted(order, b)
    m = np.zeros((len(order), len(order)))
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
