"""Runs in envs/qiime2.yaml: the unifrac and scikit-bio that q2-diversity calls."""

import argparse
from pathlib import Path

import unifrac
from skbio.stats.ordination import pcoa

METRIC_FUNCTIONS = {
    "unweighted_unifrac": unifrac.unweighted,
    "weighted_normalized_unifrac": unifrac.weighted_normalized,
}


def main():
    parser = argparse.ArgumentParser(description="UniFrac then PCoA coordinates.")
    parser.add_argument("--biom", type=Path, required=True)
    parser.add_argument("--tree", type=Path, required=True)
    parser.add_argument("--metric", choices=METRIC_FUNCTIONS, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    distances = METRIC_FUNCTIONS[args.metric](str(args.biom), str(args.tree))
    ordination = pcoa(distances)
    print(ordination.proportion_explained.head(5).to_string())
    args.out.parent.mkdir(parents=True, exist_ok=True)
    ordination.samples.to_csv(args.out, sep="\t", index_label="sample_id")


if __name__ == "__main__":
    main()
