"""Pooling, multiplicity and endpoints from canonical code/benchmark/summarise.py (benchmark-v2.0), the per-set random pooling of
code/benchmark/step7_report.py (random_pooled) and the A1 percentile of code/posthoc/ph_baseline.py. Bodies unchanged; inputs
are in-memory frames instead of files under results/benchmark/."""
import numpy as np, pandas as pd
from scipy import stats
from . import common as C
from . import metrics as M

SIMPLE = ["B-enzyme_producers", "B-random95"]
RANDOM_POOLED = ["B-random95", "B-random50"]          # pooled-level random-set thresholds (not predictors; no p/q)
MIN_RANDOM_SETS = 50

def subset_masks(S):
    base = ~S.excluded.astype(bool)
    return {"primary": base & S.reg_pass.astype(bool),
            "all_sections": base,
            "high_confidence": base & S.reg_pass.astype(bool) & S.high_confidence.fillna(False).astype(bool)}

def pool_random_sets(R):
    """Per (subset, dataset, metabolite): DL-pool every random set over sections (as tools), then 95th pct / median over sets."""
    base = ~R.excluded.astype(bool)
    masks = {"primary": base & R.reg_pass.astype(bool), "all_sections": base,
             "high_confidence": base & R.reg_pass.astype(bool) & R.high_confidence.fillna(False).astype(bool)}
    out = []
    for sub, msk in masks.items():
        D = R[msk]
        for (ds, met), g in D.groupby(["dataset", "metabolite"], sort=False):
            for stat, var in [("rho", "var_null"), ("prho", "pvar_null")]:
                vals, ks = [], []
                for j, gj in g.groupby("set_j", sort=False):
                    r = gj[stat].astype(float).values; v = gj[var].astype(float).values
                    ok = np.isfinite(r) & np.isfinite(v) & (v > 0)
                    if not ok.any(): continue
                    m = M.re_meta(M.fisher_z(r[ok]), v[ok])
                    if np.isfinite(m["est"]):
                        vals.append(np.tanh(m["est"])); ks.append(m["k"])
                vals = np.asarray(vals, float)
                n_sets = int(len(vals))
                for meth, q in [("B-random95", 0.95), ("B-random50", 0.50)]:
                    est = float(np.quantile(vals, q)) if n_sets >= MIN_RANDOM_SETS else np.nan
                    out.append(dict(subset=sub, dataset=ds, method=meth, metabolite=met, metric=f"{stat}_pooled", value=est,
                                    ci_low=np.nan, ci_high=np.nan, p=np.nan, p_two_sided=np.nan,
                                    n=int(np.max(ks)) if ks else 0, tau2=np.nan, n_random_sets=n_sets))
    return pd.DataFrame(out)

def pool_metabolites(S, R=None, have=None):
    """Per (subset, dataset, method, metabolite): RE-pooled rho and prho (random sets: pool_random_sets on R).
    have: (dataset, metabolite) pairs covered by the v1.2-style B-random95 section rows (canonical: read from S)."""
    out = []
    for sub, msk in subset_masks(S).items():
        D = S[msk]
        for (ds, meth, met), g in D.groupby(["dataset", "method", "metabolite"], sort=False):
            if meth in RANDOM_POOLED:                    # replaced by pool_random_sets (identical DL pooling per set)
                continue
            for stat, var in [("rho", "var_null"), ("prho", "pvar_null")]:
                r = g[stat].astype(float).values
                v = g[var].astype(float).values
                ok = np.isfinite(r) & np.isfinite(v) & (v > 0)
                if not ok.any(): continue
                m = M.re_meta(M.fisher_z(r[ok]), v[ok])
                out.append(dict(subset=sub, dataset=ds, method=meth, metabolite=met, metric=f"{stat}_pooled", value=np.tanh(m["est"]),
                                ci_low=np.tanh(m["ci_low"]), ci_high=np.tanh(m["ci_high"]), p=m["p_one"], p_two_sided=m["p_two"],
                                n=m["k"], tau2=m["tau2"]))
    P = pd.DataFrame(out)
    P["q"] = np.nan
    for _, idx in P.groupby(["subset", "dataset", "method", "metric"]).groups.items():
        P.loc[idx, "q"] = M.bh(P.loc[idx, "p"].values)
    if R is not None:
        RP = pool_random_sets(R)
        if have is None:
            have = S[S.method == "B-random95"][["dataset", "metabolite"]].drop_duplicates()
        RP = RP.merge(have, on=["dataset", "metabolite"], how="inner")
        RP["q"] = np.nan
        P = pd.concat([P, RP], ignore_index=True)
    return P

def dataset_summaries(P):
    """Median over metabolites (2,000-bootstrap CI) and fraction with BH q < 0.10 (canonical; class summaries omitted)."""
    out = []
    for (sub, ds, meth, metric), g in P.groupby(["subset", "dataset", "method", "metric"]):
        est, lo, hi = M.boot_ci(g.value.values, np.median, C.N_BOOT, C.SEED)
        out.append(dict(subset=sub, dataset=ds, method=meth, metabolite="__all__", metric=f"median_{metric}", value=est, ci_low=lo, ci_high=hi, n=int(g.value.notna().sum()), level="dataset"))
        if meth not in RANDOM_POOLED:
            out.append(dict(subset=sub, dataset=ds, method=meth, metabolite="__all__", metric=f"frac_q10_{metric}",
                            value=float((g.q < 0.10).mean()) if len(g) else np.nan, n=len(g), level="dataset"))
    return pd.DataFrame(out)

def endpoints(P):
    out = []
    for (sub, ds), G in P[P.metric == "prho_pooled"].groupby(["subset", "dataset"]):
        W = G.pivot_table(index="metabolite", columns="method", values="value")
        Q = G.pivot_table(index="metabolite", columns="method", values="q")
        for meth in W.columns:
            if meth in SIMPLE or meth.startswith("B-enzyme") or meth in RANDOM_POOLED:
                continue
            cand = [b for b in SIMPLE if b in W.columns]
            if not cand: continue
            common = W[[meth] + cand].dropna()
            if len(common) < 3: continue
            best = max(cand, key=lambda b: common[b].median())
            d, lo, hi, n = M.boot_ci_paired_diff(common[meth].values, common[best].values, np.median, C.N_BOOT, C.SEED)
            out.append(dict(subset=sub, dataset=ds, method=meth, metabolite="__all__", metric="P1_median_prho_minus_best_simple",
                            value=d, ci_low=lo, ci_high=hi, n=n, level="dataset", unit=best))
            if meth != "B-anatomy":
                q = Q[meth].dropna(); v = W[meth].reindex(q.index)
                out.append(dict(subset=sub, dataset=ds, method=meth, metabolite="__all__", metric="P2_frac_beyond_anatomy_q10",
                                value=float(((q < 0.10) & (v > 0)).mean()) if len(q) else np.nan, n=len(q), level="dataset", unit="vs B-anatomy (prho>0, BH q<0.10)"))
    return pd.DataFrame(out)

# --------------------------------------------------------------------------- step7_report.random_pooled (primary sections only)
def random_pooled(R):
    """Per (dataset, metabolite, set_j): RE-pooled partial rho over primary sections with its MSR variance; one-sided p.
    R: random_msr rows of ONE dataset with a 'metabolite' column."""
    out = []
    if "reg_pass" in R:
        R = R[R.reg_pass.astype(bool)]
    R = R[np.isfinite(R.prho) & np.isfinite(R.pvar_null) & (R.pvar_null > 0)]
    for (met, j), gg in R.groupby(["metabolite", "set_j"], sort=False):
        m = M.re_meta(M.fisher_z(gg.prho.values), gg.pvar_null.values)
        out.append((R.dataset.iloc[0], met, int(j), float(np.tanh(m["est"])), float(m["p_one"]), int(m["k"])))
    return pd.DataFrame(out, columns=["dataset", "metabolite", "set_j", "prho_pooled", "p", "k"])

# --------------------------------------------------------------------------- posthoc A1 percentile (ph_baseline.py), one method x dataset
def ci(reps, level=0.95):
    if len(reps) == 0: return np.nan, np.nan
    al = (1 - level) / 2
    return float(np.quantile(reps, al)), float(np.quantile(reps, 1 - al))

def a1_percentiles(x, rlists):
    """x: Series metabolite -> pooled prho (primary), iterated in pivot (sorted) order; rlists: metabolite -> per-set pooled prho.
    Returns long table (as A1_percentiles_long) and summary dict (as A1_percentile_summary, before the BH step)."""
    rows = []
    for met, T in x.items():
        Rv = rlists.get(met)
        if Rv is None or len(Rv) < 50: continue
        u = ((Rv < T).sum() + 0.5 * (Rv == T).sum()) / len(Rv)
        rows.append(dict(metabolite=met, prho_pooled=T, n_random=len(Rv), random_median=float(np.median(Rv)), u=u))
    U = pd.DataFrame(rows)
    if not len(U):
        return U, {}
    u = U.u.values
    e, reps = (float(np.mean(u)), np.random.default_rng(C.SEED).choice(u, size=(C.N_BOOT, len(u))).mean(1))
    lo, hi = ci(reps)
    ks = stats.kstest(u, "uniform")
    nlo, nhi = int((u < 0.05).sum()), int((u > 0.95).sum())
    summ = dict(n=len(u), mean_u=e, mean_u_ci_low=lo, mean_u_ci_high=hi, median_u=float(np.median(u)),
                frac_u_lt_0_05=nlo / len(u), frac_u_gt_0_95=nhi / len(u), ks_D=float(ks.statistic), ks_p=float(ks.pvalue),
                binom_low_p=float(stats.binomtest(nlo, len(u), 0.05, "greater").pvalue),
                binom_high_p=float(stats.binomtest(nhi, len(u), 0.05, "greater").pvalue))
    return U, summ
