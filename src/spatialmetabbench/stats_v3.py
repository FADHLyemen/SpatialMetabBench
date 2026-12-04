"""Round-2 statistics fixes (v0.2.0; POST-HOC, benchmark statistics v3: docs/statistics_v3.md of the benchmark).

The canonical stats_v2 TOST engine (``_harness/stats_v2.py``, unchanged) reported ``n_metabolites`` = the size of the fixed
metabolite universe of the dataset cube (416 for Godfrey) for every method. That number is not a sample size. This module
re-runs the identical bootstrap (same RNG stream, same replicates, so every v2 number is reproduced bit for bit) and records
for every cell

* ``n_paired_metabolites``: metabolites with a finite pooled value for both the method and the comparator (the true denominator);
* ``n_attempted`` / ``n_valid`` / ``pct_valid``: attempted and estimable bootstrap replicates (a replicate is non-estimable when
  it contains < 3 distinct-or-repeated paired metabolites, the stats_v2 rule);
* conditional CIs (v2: non-estimable replicates dropped) and unconditional *worst-case* CIs (a non-estimable replicate counts
  against the claim: -inf for a lower percentile, +inf for an upper percentile). Under the worst-case rule a cell with more
  than 5% non-estimable replicates can never be declared equivalent.

Helpers ``qbound``, ``cond_q`` and ``tost_call`` are copied from the benchmark's code/stats_v3/sv3_common.py; ``paired_n`` is
adapted from it (only the delta-vs-comparator branch is kept, verbatim; the median_prho and P1 branches are not needed here).
"""
import numpy as np, pandas as pd
from ._harness import stats_v2 as SV

COMPARATORS = ["B-random50", "B-enzyme_producers"]
RULES = ("conditional", "worst_case")
BIG = 1e6


def paired_n(pv, idx, methods, best):
    """Number of DISTINCT paired metabolites entering each delta statistic of stats_v2.rep_stats (same keys)."""
    out = {}
    for m in methods:
        if m not in pv or best.get(m) is None:
            continue
        a = pv[m][idx]
        for comp in COMPARATORS:
            ok2 = np.isfinite(a) & np.isfinite(pv[comp][idx])
            out[(f"delta_vs_{comp}", m)] = len(np.unique(idx[ok2]))
    return out


def qbound(v, q, ne_to):
    """Percentile of replicate vector v with non-estimable (NaN) replicates set to -inf (ne_to='low') or +inf ('high').
    Returns +/-inf when the percentile is determined by non-estimable replicates."""
    v = np.asarray(v, float).copy(); ne = ~np.isfinite(v)
    v[ne] = -BIG if ne_to == "low" else BIG
    x = float(np.quantile(v, q))
    if x <= -10: return -np.inf
    if x >= 10: return np.inf
    return x


def cond_q(v, q):
    """v2 rule: percentile over finite replicates, defined only with > 20 finite replicates."""
    v = np.asarray(v, float); fin = np.isfinite(v)
    return float(np.quantile(v[fin], q)) if fin.sum() > 20 else np.nan


def tost_call(lo, hi, delta, n_valid):
    if n_valid == 0 or np.isnan(lo) or np.isnan(hi): return "not_estimable"
    if lo > -delta and hi < delta: return "equivalent"
    if hi < -delta: return "worse_beyond_margin"
    if lo > delta: return "better_beyond_margin"
    return "inconclusive"


def tost(cube, methods, margins=(0.05, 0.025), rule="conditional"):
    """Metabolite-bootstrap TOST (stats_v2 scheme 'metabolite') with true denominators, replicate counts and both rules.

    ``rule`` selects which interval fills the headline columns ``ci90_low/ci90_high/ci95_low/ci95_high/call``:
    'conditional' (= benchmark-v2.0, the default, reproduces the canonical table) or 'worst_case' (statistics v3 primary rule).
    Both sets of intervals and calls are always reported (suffixes ``_conditional`` / ``_worst_case``)."""
    if rule not in RULES:
        raise ValueError(f"rule must be one of {RULES}, got {rule!r}")
    pv = SV.pooled_values(cube)
    n = len(cube.mets)
    best = SV.best_simple(pv, methods)
    idx0 = np.arange(n)
    point = SV.rep_stats(pv, idx0, best, methods)
    npoint = paired_n(pv, idx0, methods, best)
    g = SV.rng("stats_v2_boot", "metabolite", cube.ds)                  # identical stream to stats_v2.tost
    reps, repn = [], []
    for _ in range(SV.N_BOOT):
        idx = g.integers(0, n, n)
        reps.append(SV.rep_stats(pv, idx, best, methods)); repn.append(paired_n(pv, idx, methods, best))
    Rb = pd.DataFrame(reps); Rn = pd.DataFrame(repn)
    rows = []
    for key in Rb.columns:
        v = Rb[key].values.astype(float); fin = np.isfinite(v); nv = int(fin.sum())
        nn = Rn[key].values[fin] if key in Rn else np.array([])
        ci = dict(conditional=(cond_q(v, 0.05), cond_q(v, 0.95), cond_q(v, 0.025), cond_q(v, 0.975)),
                  worst_case=(qbound(v, 0.05, "low"), qbound(v, 0.95, "high"), qbound(v, 0.025, "low"), qbound(v, 0.975, "high")))
        for delta in margins:
            calls = {r: tost_call(ci[r][0], ci[r][1], delta, nv) for r in RULES}
            lo90, hi90, lo95, hi95 = ci[rule]
            row = dict(dataset=cube.ds, method=key[1], comparator=key[0].replace("delta_vs_", ""), bootstrap="metabolite",
                       margin=delta, rule=rule, delta_median=point.get(key, np.nan),
                       ci90_low=lo90, ci90_high=hi90, ci95_low=lo95, ci95_high=hi95,
                       ci95_excludes_0=bool(np.isfinite(lo95) and np.isfinite(hi95) and (lo95 > 0 or hi95 < 0)) if rule == "conditional"
                       else bool(lo95 > 0 or hi95 < 0),
                       call=calls[rule],
                       n_paired_metabolites=int(npoint.get(key, 0)),
                       n_attempted=SV.N_BOOT, n_valid=nv, pct_valid=100.0 * nv / SV.N_BOOT, n_nonestimable=SV.N_BOOT - nv,
                       rep_n_paired_median=float(np.median(nn)) if len(nn) else np.nan,
                       rep_n_paired_min=float(nn.min()) if len(nn) else np.nan,
                       n_metabolites_universe=n)
            for r in RULES:
                row[f"ci90_low_{r}"], row[f"ci90_high_{r}"], row[f"ci95_low_{r}"], row[f"ci95_high_{r}"] = ci[r]
                row[f"call_{r}"] = calls[r]
            rows.append(row)
    return pd.DataFrame(rows), pv
