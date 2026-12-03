"""Report: TSV tables + one summary figure for an EvaluationResult."""
import os, json
import numpy as np, pandas as pd

def write_report(res, out):
    os.makedirs(out, exist_ok=True)
    files = {}
    def tsv(df, name):
        p = os.path.join(out, name); df.to_csv(p, sep="\t", index=False, float_format="%.10g"); files[name] = p
    tsv(res.summary(), "summary.tsv")
    tsv(res.sections, "section_scores.tsv")
    tsv(res.metabolites, "metabolite_scores.tsv")
    tsv(res.dataset, "dataset_scores.tsv")
    tsv(res.endpoints, "endpoints.tsv")
    tsv(res.percentiles, "random_set_percentiles.tsv")
    tsv(res.tost, "tost_equivalence.tsv")
    tsv(res.coverage, "coverage.tsv")
    tsv(res.reference, "reference_methods.tsv")
    tsv(res.leaderboard, "leaderboard.tsv")
    G = getattr(res, "sensitivity", {}).get("grf")
    if G is not None:
        tsv(G["endpoints"], "sensitivity_grf_endpoints.tsv")
        tsv(G["tost"], "sensitivity_grf_tost.tsv")
        tsv(G["coverage"], "sensitivity_grf_coverage.tsv")
        tsv(G["maps"], "sensitivity_grf_maps.tsv")
    from . import __version__
    info = dict(name=res.name, dataset_id=res.bundle.dataset_id, id_type=res.id_type, spatialmetabbench_version=__version__,
                benchmark_version=res.bundle.meta.get("benchmark_version"), bundle_version=res.bundle.meta.get("bundle_version"),
                n_sections=int(res.sections.section_id.nunique()), n_features=int(res.sections.feature_id.nunique()),
                runtime_s=round(res.runtime_s, 1), percentile_summary=res.percentile_summary,
                nonestimable_rule=getattr(res, "nonestimable_rule", "conditional"),
                sensitivity=sorted(getattr(res, "sensitivity", {}) or []))
    p = os.path.join(out, "run_info.json"); json.dump(info, open(p, "w"), indent=1, default=float); files["run_info.json"] = p
    files["summary.png"] = figure(res, os.path.join(out, "summary.png"))
    return files

def figure(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), gridspec_kw=dict(width_ratios=[1.35, 1, 1]))
    # A: median pooled partial rho (primary) with 95% CI: submission, canonical tools, reference methods
    lb = res.leaderboard.dropna(subset=["median_prho"]).copy()
    lb = lb.sort_values("median_prho")
    col = {"submission": "#d62728", "tool": "#4c72b0", "baseline": "#7f7f7f", "ceiling": "#2ca02c"}
    ax = axes[0]
    y = np.arange(len(lb))
    ax.errorbar(lb.median_prho, y, xerr=[lb.median_prho - lb.median_prho_ci_low, lb.median_prho_ci_high - lb.median_prho],
                fmt="none", ecolor="#bbbbbb", lw=1.2)
    ax.scatter(lb.median_prho, y, c=[col.get(k, "k") for k in lb.kind], s=28, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels(lb.method, fontsize=8)
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel("median pooled partial ρ (primary sections), 95% CI")
    ax.set_title("A  Submission vs benchmark-v2.0 methods", fontsize=10, loc="left")
    # B: per-metabolite pooled partial rho: submission vs B-random95 threshold
    ax = axes[1]
    M = res.metabolites[(res.metabolites.subset == "primary") & (res.metabolites.metric == "prho_pooled")].set_index("metabolite").value
    from .evaluate import baseline_tables
    PB = baseline_tables(res.bundle)["PB"]
    r95 = PB[(PB.subset == "primary") & (PB.metric == "prho_pooled") & (PB.method == "B-random95")].set_index("metabolite").value
    r50 = PB[(PB.subset == "primary") & (PB.metric == "prho_pooled") & (PB.method == "B-random50")].set_index("metabolite").value
    common = M.index.intersection(r95.index)
    if len(common):
        o = np.argsort(r50.reindex(common).values)
        xs = np.arange(len(common))
        ax.fill_between(xs, r50.reindex(common).values[o], r95.reindex(common).values[o], color="#cccccc", step="mid", label="random sets: median-95th pct")
        ax.scatter(xs, M.reindex(common).values[o], s=8, color="#d62728", label=res.name, zorder=3)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_xlabel("metabolites (ordered by random-set median)"); ax.set_ylabel("pooled partial ρ (primary)")
        ax.legend(fontsize=7, frameon=False, loc="upper left")
    ax.set_title("B  Per metabolite vs matched random sets", fontsize=10, loc="left")
    # C: percentile u histogram
    ax = axes[2]
    if len(res.percentiles):
        ax.hist(res.percentiles.u, bins=np.linspace(0, 1, 11), color="#d62728", alpha=0.8, edgecolor="white")
        ax.axhline(len(res.percentiles) / 10, color="k", ls="--", lw=0.8, label="uniform (chance)")
        ps = res.percentile_summary
        ax.set_title(f"C  Percentile within own random sets\nmean u = {ps['mean_u']:.3f} [{ps['mean_u_ci_low']:.3f}, {ps['mean_u_ci_high']:.3f}]",
                     fontsize=10, loc="left")
        ax.legend(fontsize=7, frameon=False)
    ax.set_xlabel("percentile u of pooled partial ρ"); ax.set_ylabel("metabolites")
    fig.suptitle(f"SpatialMetabBench · {res.bundle.dataset_id} · {res.name}", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
