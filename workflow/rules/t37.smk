from phylobench.t37 import (
    ARMS as T37_ARMS,
    replicate_runs,
    run_seed,
    tree_dir,
    tree_input,
)

# T37 (docs/runbook-t37.md): EMP beta diversity across placement arms. Inputs are the
# T22 emp-100k/Bfull*/V4-150 placements copied from the cluster into `inputs`; no rule
# here reaches back into the benchmark DAG. Every rule takes `threads` cores, so with
# `-c threads` jobs run one at a time and each holds at most `memory_limit` (16 GB laptop).
T37 = config["t37"]
T37_SRC = Path(workflow.basedir).parent / "src"
T37_ENGINE = (
    f"--miint-version {T37.get('miint_version')} --memory-limit {T37.get('memory_limit')} "
    f"--threads {T37.get('threads')}"
)


rule t37_tree:
    input:
        lambda w: tree_input(T37["inputs"], w.arm),
    output:
        "results/t37/trees/{arm}.parquet",
    wildcard_constraints:
        arm="|".join(T37_ARMS),
    params:
        python=sys.executable,
        src=T37_SRC,
        script=SCRIPTS / "t37_tree.py",
        engine=T37_ENGINE,
    threads: T37.get("threads", 1)
    log:
        "results/t37/trees/{arm}.log",
    conda:
        "../../envs/phylobench.yaml"
    shell:
        "PYTHONPATH={params.src} {params.python} {params.script} --input {input} "
        "{params.engine} --out {output} &> {log}"


rule t37_tree_midpoint:
    input:
        arm=lambda w: tree_input(T37["inputs"], w.arm),
        backbone=lambda w: f"{T37['inputs']}/sepp-prod.jplace",
        queries=lambda w: f"{T37['inputs']}/queries.fasta",
    output:
        "results/t37/trees-midpoint/{arm}.parquet",
    wildcard_constraints:
        arm="|".join(T37_ARMS),
    params:
        python=sys.executable,
        src=T37_SRC,
        script=SCRIPTS / "t37_tree.py",
        engine=T37_ENGINE,
    threads: T37.get("threads", 1)
    log:
        "results/t37/trees-midpoint/{arm}.log",
    conda:
        "../../envs/phylobench.yaml"
    shell:
        "PYTHONPATH={params.src} {params.python} {params.script} --input {input.arm} "
        "--midpoint-backbone {input.backbone} --queries {input.queries} "
        "{params.engine} --out {output} &> {log}"


rule t37_table:
    input:
        biom=lambda w: T37["biom"],
        mapping=lambda w: T37["mapping"],
        queries=lambda w: f"{T37['inputs']}/queries.fasta",
        trees=lambda w: [f"{tree_dir(T37, w.run)}/{a}.parquet" for a in T37_ARMS],
    output:
        table="results/t37/{run}/rarefied.parquet",
        metadata="results/t37/{run}/metadata.parquet",
        retained="results/t37/{run}/retained.tsv",
    params:
        python=sys.executable,
        src=T37_SRC,
        script=SCRIPTS / "t37_table.py",
        engine=T37_ENGINE,
        trees=lambda w: " ".join(
            f"--tree {a} {tree_dir(T37, w.run)}/{a}.parquet" for a in T37_ARMS
        ),
        sha=lambda w: (
            f"--biom-sha256 {T37['biom_sha256']} --mapping-sha256 {T37['mapping_sha256']}"
        ),
        stats=lambda w: (
            f"--category {T37['category']} --depth {T37['depth']} "
            f"--seed {run_seed(T37, w.run)}"
        ),
        samples=lambda w: (
            f"--samples {T37['runs'][w.run]['samples']}"
            if "samples" in T37["runs"][w.run]
            else ""
        ),
    threads: T37.get("threads", 1)
    log:
        "results/t37/{run}/table.log",
    conda:
        "../../envs/phylobench.yaml"
    shell:
        "PYTHONPATH={params.src} {params.python} {params.script} --biom {input.biom} "
        "--mapping {input.mapping} {params.sha} --queries {input.queries} {params.trees} "
        "{params.stats} {params.samples} {params.engine} --out-table {output.table} "
        "--out-metadata {output.metadata} --out-retained {output.retained} &> {log}"


rule t37_beta:
    input:
        table="results/t37/{run}/rarefied.parquet",
        metadata="results/t37/{run}/metadata.parquet",
        tree=lambda w: f"{tree_dir(T37, w.run)}/{w.arm}.parquet",
    output:
        # ~0.6 GB each at 12.4k samples; kept only until compare/figures have read it.
        distances=temp("results/t37/{run}/{arm}.unifrac.parquet"),
        pcoa="results/t37/{run}/{arm}.pcoa.parquet",
        permanova="results/t37/{run}/{arm}.permanova.tsv",
    wildcard_constraints:
        arm="|".join(T37_ARMS),
    params:
        python=sys.executable,
        src=T37_SRC,
        script=SCRIPTS / "t37_beta.py",
        engine=T37_ENGINE,
        stats=lambda w: (
            f"--category {T37['category']} --permutations {T37['permutations']} "
            f"--seed {run_seed(T37, w.run)}"
        ),
    threads: T37.get("threads", 1)
    log:
        "results/t37/{run}/{arm}.beta.log",
    conda:
        "../../envs/phylobench.yaml"
    shell:
        "PYTHONPATH={params.src} {params.python} {params.script} --arm {wildcards.arm} "
        "--table {input.table} --tree {input.tree} --metadata {input.metadata} "
        "{params.stats} {params.engine} --out-distances {output.distances} "
        "--out-pcoa {output.pcoa} --out-permanova {output.permanova} &> {log}"


rule t37_compare:
    input:
        expand(
            "results/t37/{{run}}/{arm}.{kind}",
            arm=T37_ARMS,
            kind=("unifrac.parquet", "pcoa.parquet", "permanova.tsv"),
        ),
    output:
        permanova="results/t37/{run}/permanova.tsv",
        mantel="results/t37/{run}/mantel.tsv",
        procrustes="results/t37/{run}/procrustes.tsv",
    params:
        python=sys.executable,
        src=T37_SRC,
        script=SCRIPTS / "t37_compare.py",
        engine=T37_ENGINE,
        arms=lambda w: " ".join(
            f"--arm {a} results/t37/{w.run}/{a}.unifrac.parquet "
            f"results/t37/{w.run}/{a}.pcoa.parquet results/t37/{w.run}/{a}.permanova.tsv"
            for a in T37_ARMS
        ),
        stats=lambda w: (
            f"--permutations {T37['permutations']} --seed {run_seed(T37, w.run)}"
        ),
    threads: T37.get("threads", 1)
    log:
        "results/t37/{run}/compare.log",
    conda:
        "../../envs/phylobench.yaml"
    shell:
        "PYTHONPATH={params.src} {params.python} {params.script} {params.arms} {params.stats} "
        "{params.engine} --out-permanova {output.permanova} --out-mantel {output.mantel} "
        "--out-procrustes {output.procrustes} &> {log}"


rule t37_figures:
    input:
        rules.t37_compare.output,
        expand("results/t37/{{run}}/{arm}.unifrac.parquet", arm=T37_ARMS),
        mapping=lambda w: T37["mapping"],
    output:
        expand(
            "results/t37/{{run}}/figures/t37_{name}.png",
            name=("effect_sizes", "pcoa", "agreement", "habitat_signal"),
        ),
    params:
        python=sys.executable,
        src=T37_SRC,
        script=SCRIPTS / "t37_figures.py",
        seed=lambda w: run_seed(T37, w.run),
    log:
        "results/t37/{run}/figures.log",
    conda:
        "../../envs/phylobench.yaml"
    shell:
        "PYTHONPATH={params.src} {params.python} {params.script} "
        "--results results/t37/{wildcards.run} --mapping {input.mapping} "
        "--seed {params.seed} --outdir results/t37/{wildcards.run}/figures &> {log}"


# Full-size runs (no `samples` subset) differ only in seed: their R² spread is the
# rarefaction and permutation noise around each arm's effect size.
rule t37_replicates:
    input:
        lambda w: [
            f"results/t37/{r}/{a}.permanova.tsv"
            for r in replicate_runs(T37)
            for a in T37_ARMS
        ],
    output:
        table="results/t37/replicates/r2.tsv",
        figure="results/t37/replicates/t37_r2_replicates.png",
    params:
        python=sys.executable,
        src=T37_SRC,
        script=SCRIPTS / "t37_replicates.py",
        runs=lambda w: " ".join(
            f"--run {run_seed(T37, r)} results/t37/{r}" for r in replicate_runs(T37)
        ),
    log:
        "results/t37/replicates/replicates.log",
    conda:
        "../../envs/phylobench.yaml"
    shell:
        "PYTHONPATH={params.src} {params.python} {params.script} {params.runs} "
        "--out-table {output.table} --out-figure {output.figure} &> {log}"
