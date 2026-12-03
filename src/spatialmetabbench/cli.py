"""Command-line interface: smb evaluate | baselines | leaderboard | info | verify."""
import argparse, os, sys, json
import pandas as pd

def _bundle(p):
    from .bundle import load_bundle
    return load_bundle(p)

def cmd_evaluate(a):
    from .evaluate import evaluate
    res = evaluate(a.pred, _bundle(a.bundle), name=a.name or os.path.splitext(os.path.basename(a.pred))[0].replace(".tsv", ""),
                   id_type=a.id_type, verbose=not a.quiet, nonestimable_rule=a.nonestimable_rule,
                   sensitivity=a.sensitivity, grf_cache_dir=a.grf_cache)
    files = res.to_dir(a.out)
    s = res.summary()
    pri = s[(s.subset == "primary") & s.statistic.isin(["median_prho_pooled", "P1_median_prho_minus_best_simple", "P2_frac_beyond_anatomy_q10",
                                                         "random_set_percentile_mean_u", "TOST_vs_B-random50_margin0.05"])]
    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        print(pri.to_string(index=False))
    print(f"wrote {len(files)} files to {a.out}")

def cmd_baselines(a):
    from . import baselines as BL
    b = _bundle(a.bundle)
    os.makedirs(a.out, exist_ok=True)
    gen = {"producer_enzymes": BL.producer_enzymes, "coordinates_only": BL.coordinates_only,
           "random_set_0": lambda x: BL.random_set_prediction(x, 0)}
    for w in a.which.split(","):
        df = gen[w](b)
        p = os.path.join(a.out, f"{w}.tsv.gz"); df.to_csv(p, sep="\t", index=False, float_format="%.9g")
        print("wrote", p, df.shape)
    if a.sets:
        S = BL.matched_random_sets(b); p = os.path.join(a.out, "matched_random_sets.tsv.gz"); S.to_csv(p, sep="\t", index=False); print("wrote", p, S.shape)

def cmd_leaderboard(a):
    from .evaluate import leaderboard
    lb = leaderboard(_bundle(a.bundle), subset=a.subset)
    with pd.option_context("display.width", 200):
        print(lb[[c for c in ["method", "kind", "median_prho", "median_prho_ci_low", "median_prho_ci_high", "P1", "P1_ci_low", "P1_ci_high", "n_P1_paired", "P2", "mean_u", "n_metabolites"] if c in lb]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

def cmd_info(a):
    b = _bundle(a.bundle)
    print(b)
    print(json.dumps({k: b.meta[k] for k in ["dataset_id", "short_name", "benchmark_version", "bundle_version", "licence"] if k in b.meta}, indent=1))
    print(b.section_table().to_string(index=False))
    F = b.features
    print("features:", len(F), "| with producer gene set:", int(F.has_geneset.sum()), "| levels:", F.level.value_counts().to_dict())

def cmd_verify(a):
    bad = [(r, s) for r, s in _bundle(a.bundle).verify() if s != "ok"]
    print("bundle OK" if not bad else f"{len(bad)} problems: {bad[:10]}")
    sys.exit(1 if bad else 0)

def main(argv=None):
    ap = argparse.ArgumentParser(prog="smb", description="SpatialMetabBench: evaluate spatial metabolite predictions against MSI")
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("evaluate", help="evaluate a prediction matrix")
    e.add_argument("--pred", required=True); e.add_argument("--bundle", required=True); e.add_argument("--out", required=True)
    e.add_argument("--name", default=None); e.add_argument("--id-type", default="auto", choices=["auto", "feature", "human1", "hmdb"])
    e.add_argument("--nonestimable-rule", default="conditional", choices=["conditional", "worst_case"],
                   help="treatment of non-estimable bootstrap replicates in the headline TOST columns (both are always reported)")
    e.add_argument("--sensitivity", default=None, choices=["grf"], help="POST-HOC sensitivity: variance-corrected GRF null")
    e.add_argument("--grf-cache", default=None, help="directory to cache the GRF comparator maps")
    e.add_argument("--quiet", action="store_true"); e.set_defaults(f=cmd_evaluate)
    b = sub.add_parser("baselines", help="write baseline prediction matrices")
    b.add_argument("--bundle", required=True); b.add_argument("--out", required=True)
    b.add_argument("--which", default="producer_enzymes,coordinates_only"); b.add_argument("--sets", action="store_true")
    b.set_defaults(f=cmd_baselines)
    l = sub.add_parser("leaderboard", help="canonical benchmark-v2.0 results of the bundle dataset")
    l.add_argument("--bundle", required=True); l.add_argument("--subset", default="primary"); l.set_defaults(f=cmd_leaderboard)
    i = sub.add_parser("info", help="describe a bundle"); i.add_argument("--bundle", required=True); i.set_defaults(f=cmd_info)
    v = sub.add_parser("verify", help="check bundle checksums"); v.add_argument("--bundle", required=True); v.set_defaults(f=cmd_verify)
    a = ap.parse_args(argv)
    a.f(a)

if __name__ == "__main__":
    main()
