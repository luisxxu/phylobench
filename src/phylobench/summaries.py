"""Per-bin accuracy summaries, paired differences vs sepp-prod, and end-to-end cost."""

import numpy as np
import pandas as pd

from phylobench.gg2 import QUERY_SOURCES, query_source

CELL_KEYS = ["dataset", "backbone", "region", "aln", "arm"]
BIN_ORDER = ["<75", "75-80", "80-85", "85-90", "90-95", "95-97", "97-99", "99-99.9"]
BIN_ORDER.append(">=99.9")
REFERENCE_ARM = "sepp-prod"
MARGIN = 0.25
SMALL_BIN_N = 100
N_BOOT = 10_000
PLACE_PHASES = ("place", "align+place", "align+place+convert")
BOOT_CHUNK = 1_000
WITHIN_K = 3
NON_INFERIORITY_MARGIN = 0.02
UNPAIRED = {"n_pairs": 0, "n_tool_unplaced": 0, "n_ref_unplaced": 0}
HEADLINE_REGIONS = ("full-length", "V4-150")
COST_ROLE = "COST (descriptive)"
GATE_025 = "undecidable"
NO_STATS = {"mean": np.nan, "ci_lo": np.nan, "ci_hi": np.nan}


def split_run_id(df: pd.DataFrame) -> pd.DataFrame:
    parts = df["run_id"].str.split("/", expand=True)
    if parts.shape[1] != len(CELL_KEYS) or parts.isna().any(axis=None):
        raise ValueError("run_id must be dataset/backbone/region/aln/arm")
    parts.columns = CELL_KEYS
    return df.join(parts)


def bin_summary(accuracy: pd.DataFrame) -> pd.DataFrame:
    df = split_run_id(accuracy)
    df["bin"] = pd.Categorical(df["bin"], BIN_ORDER, ordered=True)
    grouped = df.groupby([*CELL_KEYS, "bin"], observed=True)
    out = pd.DataFrame(
        {
            "n": grouped.size(),
            "n_unplaced": grouped["edge_dist"].apply(lambda s: s.isna().sum()),
            "mean_edge_dist": grouped["edge_dist"].mean(),
            "exact_frac": grouped["exact"].sum() / grouped.size(),
            "mean_delta_err": grouped["delta_err"].mean(),
        }
    )
    out["small"] = out["n"] < SMALL_BIN_N
    return out.reset_index()


def paired_difference(
    tool: pd.DataFrame, ref: pd.DataFrame, *, n_boot: int = N_BOOT, seed: int = 0
) -> dict:
    """tool minus ref edge_dist per query, with a bootstrap 95% CI of the mean.

    Queries unplaced on either side are left out of the mean and counted.
    """
    if set(tool["query"]) != set(ref["query"]):
        raise ValueError("tool and reference score different query sets")
    paired = tool.merge(ref, on="query", suffixes=("_tool", "_ref"))
    tool_nan = paired["edge_dist_tool"].isna()
    ref_nan = paired["edge_dist_ref"].isna()
    diffs = (paired["edge_dist_tool"] - paired["edge_dist_ref"]).dropna().to_numpy()
    counts = {
        "n_pairs": len(diffs),
        "n_tool_unplaced": int((tool_nan & ~ref_nan).sum()),
        "n_ref_unplaced": int(ref_nan.sum()),
    }
    if not len(diffs):
        return {**counts, **NO_STATS}
    rng = np.random.default_rng(seed)
    means = np.concatenate(
        [
            diffs[
                rng.integers(0, len(diffs), (min(BOOT_CHUNK, n_boot - i), len(diffs)))
            ].mean(axis=1)
            for i in range(0, n_boot, BOOT_CHUNK)
        ]
    )
    lo, hi = np.percentile(means, [2.5, 97.5])
    return {**counts, "mean": diffs.mean(), "ci_lo": lo, "ci_hi": hi}


def verdict_state(stats: dict | None, margin: float) -> str:
    if stats is None or stats["n_ref_unplaced"]:
        return "no-reference"
    if stats["n_tool_unplaced"]:
        return "unplaced"
    return "pass" if stats["ci_hi"] <= margin else "fail"


def scored_cells(accuracy: pd.DataFrame) -> dict[tuple, pd.DataFrame]:
    return dict(iter(split_run_id(accuracy).groupby(CELL_KEYS)))


def verdict(accuracy: pd.DataFrame, margin: float = MARGIN) -> pd.DataFrame:
    """Each hmmalign or raw arm against sepp-prod per region."""
    cells = scored_cells(accuracy)
    rows = []
    for (dataset, backbone, region, aln, arm), tool in cells.items():
        if arm == REFERENCE_ARM or aln == "oracle":
            continue
        ref = cells.get((dataset, backbone, region, "raw", REFERENCE_ARM))
        stats = None if ref is None else paired_difference(tool, ref)
        rows.append(
            {
                "dataset": dataset,
                "backbone": backbone,
                "region": region,
                "aln": aln,
                "arm": arm,
                "n": len(tool),
                **(stats or {**UNPAIRED, **NO_STATS}),
                "verdict": verdict_state(stats, margin),
            }
        )
    return pd.DataFrame(rows)


def within_k_difference(
    accuracy: pd.DataFrame,
    groups: pd.Series,
    *,
    k: int = WITHIN_K,
    n_boot: int = N_BOOT,
    seed: int = 0,
    planned_cells: list[tuple] | None = None,
    reference: tuple[str, str] = ("raw", REFERENCE_ARM),
    margin: float = NON_INFERIORITY_MARGIN,
) -> pd.DataFrame:
    """Each hmmalign or raw arm minus the reference in the fraction of queries within k.

    The reference is an (aln, arm) cell of the same region, sepp-prod by default;
    sepp-prod and the reference cell itself are never rows.

    `groups` maps query name to held-out group (a clade, or a singleton on its own) and
    is the bootstrap's resampling unit. An unplaced query, or a planned challenger cell
    with no rows (DNF), is a miss, as is an unplaced reference query; a DNF reference
    (no rows) makes the region undecidable. Non-inferior when the one-sided 95% lower
    bound is above the margin.
    """
    cells = scored_cells(accuracy)
    keys = planned_cells if planned_cells is not None else list(cells)
    rows = []
    for dataset, backbone, region, aln, arm in keys:
        if arm == REFERENCE_ARM or aln == "oracle" or (aln, arm) == reference:
            continue
        ref = cells.get((dataset, backbone, region, *reference))
        tool = cells.get((dataset, backbone, region, aln, arm))
        row = {
            "dataset": dataset,
            "backbone": backbone,
            "region": region,
            "aln": aln,
            "arm": arm,
            "n": len(ref) if ref is not None else 0,
            "n_clusters": 0,
            "diff": np.nan,
            "lower": np.nan,
            "verdict": "undecidable",
        }
        if ref is not None:
            row.update(_within_k_row(tool, ref, groups, k, n_boot, seed, margin))
        rows.append(row)
    return pd.DataFrame(rows)


def _within_k_row(tool, ref, groups, k, n_boot, seed, margin) -> dict:
    queries = ref["query"].tolist()
    if tool is not None and set(tool["query"]) != set(queries):
        raise ValueError("tool and reference score different query sets")
    if not set(queries) <= set(groups.index):
        raise ValueError("every scored query needs a held-out group")
    ref_hit = (ref["edge_dist"] <= k).to_numpy()
    tool_hit = (
        np.zeros(len(queries), bool)
        if tool is None
        else (tool.set_index("query")["edge_dist"].reindex(queries) <= k).to_numpy()
    )
    cluster = pd.factorize(groups.reindex(queries))[0]
    n_clusters = cluster.max() + 1
    size = np.bincount(cluster, minlength=n_clusters)
    gain = np.bincount(cluster, tool_hit.astype(int) - ref_hit, minlength=n_clusters)
    rng = np.random.default_rng(seed)
    diffs = np.concatenate(
        [
            gain[idx].sum(axis=1) / size[idx].sum(axis=1)
            for idx in (
                rng.integers(0, n_clusters, (min(BOOT_CHUNK, n_boot - i), n_clusters))
                for i in range(0, n_boot, BOOT_CHUNK)
            )
        ]
    )
    lower = np.percentile(diffs, 5)
    return {
        "n": len(queries),
        "n_clusters": int(n_clusters),
        "diff": gain.sum() / len(queries),
        "lower": lower,
        "verdict": "non-inferior" if lower > -margin else "not-shown",
    }


def decision_table(
    within: pd.DataFrame,
    mean_diff: pd.DataFrame,
    skeleton: pd.DataFrame,
    core: set[tuple[str, str]],
) -> pd.DataFrame:
    """One row per challenger cell: the primary within-k verdict and the secondaries.

    COST rows (not in `core`) carry no verdict. The skeleton columns are descriptive
    and never decide.
    """
    mean = mean_diff[[*CELL_KEYS, "mean", "ci_lo", "ci_hi"]].rename(
        columns={"mean": "mean_diff"}
    )
    skel = skeleton[[*CELL_KEYS, "diff", "lower"]].rename(
        columns={"diff": "skel_diff", "lower": "skel_lower"}
    )
    out = within.merge(mean, how="left", on=CELL_KEYS).merge(
        skel, how="left", on=CELL_KEYS
    )
    is_core = [(a, r) in core for a, r in zip(out["aln"], out["arm"], strict=True)]
    out["role"] = np.where(is_core, "core", COST_ROLE)
    out["verdict"] = np.where(is_core, out["verdict"], "descriptive")
    out["gate_025"] = GATE_025
    columns = [
        *CELL_KEYS,
        "role",
        "n",
        "diff",
        "lower",
        "verdict",
        "mean_diff",
        "ci_lo",
        "ci_hi",
        "gate_025",
        "skel_diff",
        "skel_lower",
    ]
    return out[columns]


def headline(
    decision: pd.DataFrame, regions: tuple[str, ...] = HEADLINE_REGIONS
) -> pd.DataFrame:
    """Per core challenger: "as accurate as production SEPP" iff non-inferior in every
    headline region; "not shown" if any region is not-shown; else "undecidable"."""
    core = decision[decision["role"] == "core"]
    rows = []
    for (dataset, backbone, aln, arm), group in core.groupby(
        ["dataset", "backbone", "aln", "arm"]
    ):
        by_region = group.set_index("region")["verdict"]
        states = [by_region.get(region, "undecidable") for region in regions]
        if all(s == "non-inferior" for s in states):
            text = "as accurate as production SEPP"
        elif "not-shown" in states:
            text = "not shown"
        else:
            text = "undecidable"
        rows.append(
            {
                "dataset": dataset,
                "backbone": backbone,
                "aln": aln,
                "arm": arm,
                **{f"verdict_{r}": s for r, s in zip(regions, states, strict=True)},
                "headline": text,
            }
        )
    return pd.DataFrame(rows)


def cell_distribution(accuracy: pd.DataFrame) -> pd.DataFrame:
    """Per cell: queries, unplaced, mean, median, fraction of placed queries at 0."""
    df = split_run_id(accuracy)
    df["at_zero"] = df["edge_dist"].eq(0)
    grouped = df.groupby(CELL_KEYS)
    out = pd.DataFrame(
        {
            "n": grouped.size(),
            "n_unplaced": grouped["edge_dist"].apply(lambda s: s.isna().sum()),
            "mean": grouped["edge_dist"].mean(),
            "median": grouped["edge_dist"].median(),
            "frac_zero": grouped["at_zero"].sum() / grouped["edge_dist"].count(),
        }
    )
    return out.reset_index()


def oracle_gap(accuracy: pd.DataFrame) -> pd.DataFrame:
    """Oracle minus hmmalign edge_dist, same arm; negative means oracle is closer."""
    cells = scored_cells(accuracy)
    rows = []
    for (dataset, backbone, region, aln, arm), oracle in cells.items():
        hmmalign = cells.get((dataset, backbone, region, "hmmalign", arm))
        if aln == "oracle" and hmmalign is not None:
            keys = {"dataset": dataset, "backbone": backbone, "region": region}
            rows.append({**keys, "arm": arm, **paired_difference(oracle, hmmalign)})
    return pd.DataFrame(rows)


def end_to_end(runs: pd.DataFrame) -> pd.DataFrame:
    """One row per placed cell: place-only wall vs the sum of align + place + convert.

    ref-prep and per-backbone hmmbuild are one-time costs and stay out. A failed convert
    marks e2e DNF while the placement and its accuracy rows stay valid.
    """
    cells = runs[runs["arm"].notna() & (runs["aln"] != "oracle")]
    out = cells[cells["phase"].isin(PLACE_PHASES)].rename(
        columns={"status": "place_status"}
    )
    align_keys = ["dataset", "backbone", "region", "aln"]
    align = runs[
        runs["arm"].isna() & runs["region"].notna() & (runs["phase"] == "align")
    ]
    align = align[[*align_keys, "wall_s", "status"]].rename(
        columns={"wall_s": "align_s", "status": "align_status"}
    )
    convert = cells[cells["phase"] == "convert"][[*CELL_KEYS, "wall_s", "status"]]
    convert = convert.rename(
        columns={"wall_s": "convert_s", "status": "convert_status"}
    )

    out = out.merge(align, how="left", on=align_keys).merge(
        convert, how="left", on=CELL_KEYS
    )
    needs_align = (out["phase"] == "place") & out["aln"].isin(("hmmalign", "upp"))
    out["align_s"] = out["align_s"].where(needs_align, 0.0)
    out["align_status"] = out["align_status"].where(needs_align, "ok")
    out["convert_s"] = out["convert_s"].fillna(0.0)
    out["convert_failed"] = out["convert_status"] == "DNF"
    out["place_s"] = out["wall_s"]
    out["e2e_s"] = out["align_s"] + out["wall_s"] + out["convert_s"]
    parts_ok = (
        (out["place_status"] == "ok")
        & (out["align_status"] == "ok")
        & ~out["convert_failed"]
    )
    out["e2e_status"] = np.where(parts_ok, "ok", "DNF")
    columns = [
        *CELL_KEYS,
        "query_n",
        "place_s",
        "e2e_s",
        "peak_mem_mb",
        "mem_source",
        "gpu_peak_mb",
        "cpu_model",
        "place_status",
        "convert_failed",
        "e2e_status",
    ]
    return out[columns].reset_index(drop=True)


def source_split(accuracy: pd.DataFrame, groups: pd.Series) -> pd.DataFrame:
    """Within-k and mean edge-distance differences against sepp-prod per query source.

    Exploratory (T33): the split was chosen after T22 and T30; no verdict.
    """
    keys = ["dataset", "backbone", "region", "aln", "arm"]
    source = accuracy["query"].map(query_source)
    rows = []
    for name in QUERY_SOURCES:
        part = accuracy[source == name]
        if part.empty:
            continue
        within = within_k_difference(part, groups)[
            [*keys, "n", "n_clusters", "diff", "lower"]
        ].rename(columns={"diff": "within_diff", "lower": "within_lower"})
        mean = verdict(part)[[*keys, "mean", "ci_lo", "ci_hi"]]
        rows.append(within.merge(mean, on=keys).assign(source=name))
    table = pd.concat(rows, ignore_index=True)
    return table[["source", *table.columns.drop("source")]]
