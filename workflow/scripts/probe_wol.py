import argparse
from pathlib import Path

import treeswift

from phylobench.gg2 import (
    MJ_MIN_ELIGIBLE,
    MJ_N_QUERIES,
    MJ_PER_CLADE,
    MJ_RANKS,
    MJ_SEED,
    WOL_N_QUERIES,
    mj_n_queries,
    parse_lineages,
    wol_n_queries,
)
from phylobench.regions import PRIMERS, read_fasta
from phylobench.wol import (
    clade_capacity,
    dry_run_capacity,
    genome_leaves,
    label_counts,
    length_quantiles,
    lineage_depths,
    mj_label_counts,
    mj_leaves,
    mj_verdicts,
    neighbour_leaves,
    region_report,
    verdicts,
)


def leaf_labels(path: Path) -> list[str]:
    return [
        leaf.label
        for leaf in treeswift.read_tree_newick(path.read_text()).traverse_leaves()
    ]


def main():
    parser = argparse.ArgumentParser(
        description="Read-only S0 probe of the WoL (T31) or MJ amplicon (T34) set."
    )
    parser.add_argument("--source", choices=["wol", "mj"], default="wol")
    parser.add_argument("--reference-dir", type=Path, required=True)
    parser.add_argument("--taxonomy", type=Path, required=True)
    parser.add_argument("--backbone-dirs", type=Path, nargs="*", default=[])
    parser.add_argument("--n-queries", type=int, default=None)
    parser.add_argument("--neighbour-sample", type=int, default=2000)
    args = parser.parse_args()
    mj = args.source == "mj"
    pick, n_for, default_n = (
        (mj_leaves, mj_n_queries, MJ_N_QUERIES)
        if mj
        else (genome_leaves, wol_n_queries, WOL_N_QUERIES)
    )
    name = "MJ" if mj else "G"

    tree = treeswift.read_tree_newick((args.reference_dir / "tree.nwk").read_text())
    labels = [leaf.label for leaf in tree.traverse_leaves()]
    eligible = pick(labels)
    lineages = parse_lineages(args.taxonomy.read_text())
    counts = mj_label_counts(labels, lineages) if mj else label_counts(labels)
    try:
        n_queries = args.n_queries or n_for(len(eligible))
    except ValueError:
        n_queries = default_n  # G1 prints STOP below
    print("P1-P3", counts)
    for directory in args.backbone_dirs:
        kept = pick(leaf_labels(directory / "tree.nwk"))
        print("P4", directory.name, f"{name} leaves", len(kept))
    print(f"P5 {name} lineage depth", lineage_depths(eligible, lineages))
    shape = (
        {"ranks": MJ_RANKS, "min_eligible": MJ_MIN_ELIGIBLE, "per_clade": MJ_PER_CLADE}
        if mj
        else {}
    )
    for rank, (n, capacity) in clade_capacity(
        tree, lineages, eligible, **shape
    ).items():
        print(f"P6 rank {rank}: {n} clades, query capacity {capacity}")

    seqs = dict(read_fasta(args.reference_dir / "aligned-dna-sequences.fasta"))
    rows = {leaf: seqs[leaf] for leaf in eligible}
    print(f"P7 {name} ungapped length", length_quantiles(rows))
    regions = {region: region_report(rows, region) for region in PRIMERS}
    for region, report in regions.items():
        print("P8", region, report)
    seed = {"seed": MJ_SEED} if mj else {}
    capacity = dry_run_capacity(tree, lineages, eligible, n_queries, **shape, **seed)
    print("P9", capacity)
    hit, sampled = neighbour_leaves(seqs, eligible, args.neighbour_sample)
    print(f"P10 {hit} of {sampled} sampled {name} leaves have a >=99.9 neighbour")
    verdict = mj_verdicts if mj else verdicts
    for rule, text in verdict(counts, capacity, regions, n_queries).items():
        print(rule, text)


if __name__ == "__main__":
    main()
