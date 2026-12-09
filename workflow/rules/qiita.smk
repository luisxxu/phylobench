from phylobench.qiita import ARMS as QIITA_ARMS, METRICS, REGION as QIITA_REGION, tog_tree

# T35 (docs/runbook-t35.md, docs/datasets/qiita.md). Each config `qiita` entry is a
# dataset placed on the as-shipped GG2 reference (backbone `shipped`); its backbone
# files, epa-ng model and HMM are links made by the emp_* link rules.
QIITA = config["qiita"]
QIITA_SHIPPED = "tree.nwk|aligned-dna-sequences.fasta|raxml-info.txt"
QIITA_SRC = Path(workflow.basedir).parent / "src"


# Production reference as shipped (no held-out pruning), keyed like a backbone so the
# ref-prep and align rules run on it unchanged.
rule gg2_shipped_backbone:
    input:
        "data/gg2/shipped/sepp-reference/{name}",
    output:
        "data/gg2/shipped/{name}",
    wildcard_constraints:
        name=QIITA_SHIPPED,
    log:
        "logs/gg2/shipped/{name}.link.log",
    conda:
        "../../envs/phylobench.yaml"
    shell:
        "ln -sfr {input} {output} &> {log}"


rule qiita_queries:
    input:
        biom=lambda w: QIITA[w.dataset]["biom"],
        tree="data/gg2/shipped/tree.nwk",
    output:
        fasta=f"results/{{dataset}}/regions/{QIITA_REGION}/queries.fasta",
        names=f"results/{{dataset}}/regions/{QIITA_REGION}/names.tsv",
    wildcard_constraints:
        dataset="qiita-[^/]+",
    params:
        python=sys.executable,
        script=SCRIPTS / "qiita_queries.py",
        top=lambda w: f"--top {QIITA[w.dataset]['top']}" if "top" in QIITA[w.dataset] else "",
    resources:
        mem_mb=64000,
    log:
        f"results/{{dataset}}/regions/{QIITA_REGION}/qiita_queries.log",
    conda:
        "../../envs/phylobench.yaml"
    shell:
        "{params.python} {params.script} --biom {input.biom} --backbone-tree {input.tree} "
        "{params.top} --out-fasta {output.fasta} --out-names {output.names} &> {log}"


rule qiita_rarefy:
    input:
        biom=lambda w: QIITA[w.dataset]["biom"],
        names=f"results/{{dataset}}/regions/{QIITA_REGION}/names.tsv",
        trees=lambda w: [tog_tree(w.dataset, arm) for arm in QIITA_ARMS],
    output:
        biom="results/qiita/{dataset}/rarefied.biom",
        retained="results/qiita/{dataset}/retained.tsv",
    wildcard_constraints:
        dataset="qiita-[^/]+",
    params:
        src=QIITA_SRC,
        script=SCRIPTS / "qiita_rarefy.py",
        depth=lambda w: QIITA[w.dataset]["depth"],
        trees=lambda w: " ".join(
            f"--tree {arm} {tog_tree(w.dataset, arm)}" for arm in QIITA_ARMS
        ),
    resources:
        mem_mb=64000,
    log:
        "results/qiita/{dataset}/qiita_rarefy.log",
    conda:
        "../../envs/qiime2.yaml"
    shell:
        "PYTHONPATH={params.src} python {params.script} --biom {input.biom} "
        "--names {input.names} {params.trees} --depth {params.depth} --seed 0 "
        "--out-biom {output.biom} --out-retained {output.retained} &> {log}"


rule qiita_beta:
    input:
        biom="results/qiita/{dataset}/rarefied.biom",
        tree=lambda w: tog_tree(w.dataset, w.arm),
    output:
        "results/qiita/{dataset}/{metric}/{arm}.pcoa.tsv",
    wildcard_constraints:
        dataset="qiita-[^/]+",
        metric="|".join(METRICS),
        arm="|".join(QIITA_ARMS),
    params:
        script=SCRIPTS / "qiita_beta.py",
    resources:
        mem_mb=128000,
    log:
        "results/qiita/{dataset}/{metric}/{arm}.pcoa.log",
    conda:
        "../../envs/qiime2.yaml"
    shell:
        "python {params.script} --biom {input.biom} --tree {input.tree} "
        "--metric {wildcards.metric} --out {output} &> {log}"


rule qiita_procrustes:
    input:
        expand(
            "results/qiita/{{dataset}}/{metric}/{arm}.pcoa.tsv",
            metric=METRICS,
            arm=QIITA_ARMS,
        ),
    output:
        tsv="results/qiita/{dataset}/procrustes.tsv",
        plots=expand("results/qiita/{{dataset}}/{metric}/procrustes.png", metric=METRICS),
    wildcard_constraints:
        dataset="qiita-[^/]+",
    params:
        python=sys.executable,
        script=SCRIPTS / "qiita_procrustes.py",
        out_dir=lambda w, output: Path(output.tsv).parent,
        pairs=lambda w: " ".join(
            f"--pair {m} results/qiita/{w.dataset}/{m}/sepp-prod.pcoa.tsv "
            f"results/qiita/{w.dataset}/{m}/bscampp.pcoa.tsv"
            for m in METRICS
        ),
    log:
        "results/qiita/{dataset}/procrustes.log",
    conda:
        "../../envs/phylobench.yaml"
    shell:
        "{params.python} {params.script} --dataset {wildcards.dataset} {params.pairs} "
        "--seed 0 --out-dir {params.out_dir} --out {output.tsv} &> {log}"
