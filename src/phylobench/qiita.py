"""Qiita study ASVs, placed-ASV bookkeeping and Procrustes comparison (T35)."""

import re

import numpy as np

from phylobench.emp import asv_names

# Path label for ASVs placed as deposited (no primer trimming); never in REGIONS, so
# extract_regions never matches it.
REGION = "asv"
METRICS = ("unweighted_unifrac", "weighted_normalized_unifrac")
# Arm -> cell path under results/{dataset}/shipped/asv/; the first is the reference.
ARMS = {"sepp-prod": "raw/sepp-prod", "bscampp": "hmmalign/bscampp"}
# q2-diversity procrustes-analysis defaults.
DIMENSIONS = 5
PERMUTATIONS = 999

_ACGT = re.compile(r"[ACGT]+")
_LEAF = re.compile(r"(?<=[(,])(asv\d{6})(?=[:,)])")


def tog_tree(dataset: str, arm: str) -> str:
    """The insertion tree guppy_tog writes for an arm's cell."""
    return f"results/{dataset}/shipped/{REGION}/{ARMS[arm]}/placements.tog.tre"


def asv_failures(ids: list[str]) -> list[str]:
    """IDs that are not uppercase ACGT, or that occur more than once."""
    seen, bad = set(), []
    for i in ids:
        if (not _ACGT.fullmatch(i) or i in seen) and i not in bad:
            bad.append(i)
        seen.add(i)
    return bad


def row_sums(indptr: np.ndarray, data: np.ndarray) -> np.ndarray:
    """Per-row totals of a CSR matrix given its indptr and data."""
    cumulative = np.concatenate([[0], np.cumsum(data)])
    return cumulative[indptr[1:]] - cumulative[indptr[:-1]]


def top_ids(ids: list[str], totals: np.ndarray, n: int) -> list[str]:
    """The n most abundant IDs; ties broken by ID."""
    if n > len(ids):
        raise ValueError(f"asked for {n} ASVs but only {len(ids)} are available")
    ranked = sorted(zip(ids, totals.tolist(), strict=True), key=lambda t: (-t[1], t[0]))
    return [i for i, _ in ranked[:n]]


def asv_table(ids: list[str]) -> list[tuple[str, str]]:
    """(short name, ASV) pairs over sorted IDs: names do not depend on BIOM order."""
    ordered = sorted(ids)
    return list(zip(asv_names(len(ordered)), ordered, strict=True))


def placed_names(newick: str) -> set[str]:
    """Short ASV names that are leaves of a Newick string."""
    return set(_LEAF.findall(newick))


def retained_rows(
    totals: dict[str, int], placed: dict[str, set[str]]
) -> list[dict[str, object]]:
    """ASVs and reads kept per arm, and by every arm together, as table rows."""
    all_reads = sum(totals.values())
    sets = {**placed, "all-arms": set.intersection(*placed.values())}
    rows = []
    for arm, names in sets.items():
        kept = names & totals.keys()
        reads = sum(totals[n] for n in kept)
        rows.append(
            {
                "arm": arm,
                "asvs": len(kept),
                "asvs_total": len(totals),
                "reads": reads,
                "reads_total": all_reads,
                "reads_fraction": reads / all_reads,
            }
        )
    return rows


def _standardize(m: np.ndarray) -> np.ndarray:
    centred = m - m.mean(axis=0)
    norm = np.linalg.norm(centred)
    if norm == 0:
        raise ValueError("ordination has no spread")
    return centred / norm


def procrustes(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """scipy.spatial.procrustes: standardized x, y fitted onto it, and M^2."""
    if x.shape != y.shape or x.ndim != 2:
        raise ValueError(f"shapes differ or are not 2-D: {x.shape} vs {y.shape}")
    x_std, y_std = _standardize(x), _standardize(y)
    u, s, vt = np.linalg.svd(x_std.T @ y_std)
    y_fit = y_std @ (u @ vt).T * s.sum()
    return x_std, y_fit, float(((x_std - y_fit) ** 2).sum())


def procrustes_p(
    x: np.ndarray, y: np.ndarray, permutations: int = PERMUTATIONS, seed: int = 0
) -> float:
    """Permutation p of M^2 as q2-diversity computes it: shuffle y's rows."""
    m2 = procrustes(x, y)[2]
    rng = np.random.default_rng(seed)
    below = sum(
        procrustes(x, y[rng.permutation(len(y))])[2] <= m2 for _ in range(permutations)
    )
    return (below + 1) / (permutations + 1)
