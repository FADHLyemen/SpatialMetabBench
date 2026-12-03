# SpatialMetabBench workflow: write baseline predictions, evaluate every prediction file, build a leaderboard.
#   snakemake -c 4                 # everything (config.yaml)
#   snakemake -c 1 -n              # dry run
import os, glob
configfile: "config.yaml"
B, PD, RD = config["bundle"], config["predictions"], config["results"]
USER = sorted({os.path.basename(f).split(".")[0] for f in glob.glob(f"{PD}/*.tsv") + glob.glob(f"{PD}/*.tsv.gz") + glob.glob(f"{PD}/*.parquet")})
TOOLS = ["Compass", "scFEA", "METAFlux", "scCellFie", "MEBOCOST", "MGFEA", "GAZE"] if config.get("include_example_tools", True) else []
BASE = list(config.get("baselines", []))
NAMES = USER + [f"tool_{t}" for t in TOOLS] + [f"baseline_{b}" for b in BASE]

def pred_file(wc):
    n = wc.name
    if n.startswith("tool_"): return f"{RD}/_inputs/{n}.tsv.gz"
    if n.startswith("baseline_"): return f"{RD}/_inputs/{n}.tsv.gz"
    return next(f for f in [f"{PD}/{n}.tsv", f"{PD}/{n}.tsv.gz", f"{PD}/{n}.parquet"] if os.path.exists(f))

rule all:
    input: f"{RD}/leaderboard.tsv"

rule example_tool:
    output: f"{RD}/_inputs/tool_{{tool}}.tsv.gz"
    run:
        import spatialmetabbench as smb
        smb.load_bundle(B).example_prediction(wildcards.tool).to_csv(output[0], sep="\t", index=False, float_format="%.17g")

rule baseline:
    output: f"{RD}/_inputs/baseline_{{b}}.tsv.gz"
    params: bundle=B, tmp=lambda wc: f"{RD}/_inputs/_b_{wc.b}"
    shell: "smb baselines --bundle {params.bundle} --out {params.tmp} --which {wildcards.b} && mv {params.tmp}/{wildcards.b}.tsv.gz {output} && rmdir {params.tmp}"

rule evaluate:
    input: pred_file
    output: f"{RD}/{{name}}/summary.tsv", f"{RD}/{{name}}/summary.png"
    threads: 1
    params: bundle=B, out=lambda wc: f"{RD}/{wc.name}"
    shell: "OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 smb evaluate --pred {input} --bundle {params.bundle} --out {params.out} --name {wildcards.name} --quiet"

rule leaderboard:
    input: expand(f"{RD}/{{name}}/summary.tsv", name=NAMES)
    output: f"{RD}/leaderboard.tsv"
    run:
        import pandas as pd
        rows = []
        for f, n in zip(input, NAMES):
            s = pd.read_csv(f, sep="\t"); s = s[s.subset == "primary"].set_index("statistic")
            g = lambda k, c="value": s.loc[k, c] if k in s.index else float("nan")
            rows.append(dict(name=n, median_prho=g("median_prho_pooled"), ci_low=g("median_prho_pooled", "ci_low"), ci_high=g("median_prho_pooled", "ci_high"),
                             P1=g("P1_median_prho_minus_best_simple"), P1_ci_low=g("P1_median_prho_minus_best_simple", "ci_low"),
                             P1_ci_high=g("P1_median_prho_minus_best_simple", "ci_high"), P2=g("P2_frac_beyond_anatomy_q10"),
                             mean_u=g("random_set_percentile_mean_u"), tost_vs_random50_d005=g("TOST_vs_B-random50_margin0.05", "detail")))
        pd.DataFrame(rows).sort_values("median_prho", ascending=False).to_csv(output[0], sep="\t", index=False)
