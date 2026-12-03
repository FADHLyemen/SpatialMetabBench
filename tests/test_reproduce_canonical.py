"""EXACT reproduction of the canonical benchmark-v2.0 numbers (Godfrey 2025 bundle) for all 7 benchmarked tools.

The bundle's example_predictions/<tool>.parquet are the feature-level prediction matrices the canonical harness evaluated
(export verified against the canonical section rows with max |diff| = 0). evaluate() must reproduce
  - every section-level statistic (rho, partial rho, MSR p-values, null variances),
  - every pooled metabolite-level row (3 subsets x rho/prho: value, CI, p, q, n),
  - dataset medians with bootstrap CIs, fraction q < 0.10, P1 (vs best simple baseline) and P2,
  - the post-hoc A1 random-set percentile summary and the stats_v2 TOST equivalence (metabolite bootstrap).
Tolerances: counts, n and MSR p-values (multiples of 1/1001) must be identical; continuous values within 1e-10 (floating-point
round-off across BLAS/LAPACK builds; on the canonical MKL build the differences are 0)."""
import numpy as np, pandas as pd, pytest
from conftest import record
import spatialmetabbench as smb

TOOLS = ["Compass", "scFEA", "METAFlux", "scCellFie", "MEBOCOST", "MGFEA", "GAZE"]
TOL = 1e-10
_CACHE = {}

def run(bundle, tool):
    if tool not in _CACHE:
        _CACHE[tool] = smb.evaluate(bundle.example_prediction(tool), bundle, name=tool)
    return _CACHE[tool]

def cmp(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    nan_mismatch = int((np.isfinite(a) != np.isfinite(b)).sum())
    fin = np.isfinite(a) & np.isfinite(b)
    return (float(np.max(np.abs(a[fin] - b[fin]))) if fin.any() else 0.0), nan_mismatch

@pytest.mark.parametrize("tool", TOOLS)
def test_section_level(bundle, tool, results_dir):
    res = run(bundle, tool)
    can = bundle.reference("canonical_section_tools")
    can = can[can.method == tool].assign(feature_id=lambda d: d.feature_id.astype(str)).set_index(["section_id", "feature_id"])
    S = res.sections.set_index(["section_id", "feature_id"])
    assert set(S.index) == set(can.index), "evaluated metabolite x section maps differ"
    rows = []
    for c in ["n_spots", "signal_frac", "excluded", "rho", "p_one", "p_two", "var_null", "prho", "pp_one", "pp_two", "pvar_null"]:
        d, nm = cmp(S.loc[can.index, c], can[c])
        rows.append(dict(tool=tool, level="section", column=c, n=len(can), max_abs_diff=d, nan_mismatch=nm))
        assert nm == 0, (c, nm)
        if c in ("n_spots", "excluded", "p_one", "p_two", "pp_one", "pp_two"):
            assert d == 0.0, (c, d)
        else:
            assert d <= TOL, (c, d)
    record(results_dir, "reproduction_detail.tsv", rows)

@pytest.mark.parametrize("tool", TOOLS)
def test_metabolite_level(bundle, tool, results_dir):
    res = run(bundle, tool)
    L = bundle.reference("canonical_scores_long")
    L = L[(L.dataset == bundle.dataset_id) & (L.method == tool) & (L.test == "within_tissue") & (L.level == "metabolite")]
    can = L.set_index(["subset", "metabolite", "metric"])
    P = res.metabolites.set_index(["subset", "metabolite", "metric"])
    assert set(P.index) == set(can.index)
    rows = []
    for c in ["value", "ci_low", "ci_high", "p", "p_two_sided", "q", "n"]:
        d, nm = cmp(P.loc[can.index, c], can[c])
        rows.append(dict(tool=tool, level="metabolite", column=c, n=len(can), max_abs_diff=d, nan_mismatch=nm))
        assert nm == 0 and (d == 0.0 if c == "n" else d <= TOL), (c, d, nm)
    record(results_dir, "reproduction_detail.tsv", rows)

@pytest.mark.parametrize("tool", TOOLS)
def test_dataset_level_and_endpoints(bundle, tool, results_dir):
    res = run(bundle, tool)
    L = bundle.reference("canonical_scores_long")
    L = L[(L.dataset == bundle.dataset_id) & (L.method == tool) & (L.test == "within_tissue") & (L.level == "dataset")]
    L = L[L.metric.str.match(r"^(median_|frac_q10_|P1_|P2_)")]
    can = L.set_index(["subset", "metric"])
    mine = pd.concat([res.dataset, res.endpoints], ignore_index=True).set_index(["subset", "metric"])
    assert set(mine.index) == set(can.index)
    rows = []
    for (sub, metric), r in can.iterrows():
        m = mine.loc[(sub, metric)]
        for c in ["value", "ci_low", "ci_high", "n"]:
            d, nm = cmp([m.get(c, np.nan)], [r[c]])
            rows.append(dict(tool=tool, level="dataset", column=f"{sub}|{metric}|{c}", n=1, max_abs_diff=d, nan_mismatch=nm))
            assert nm == 0 and d <= TOL, (sub, metric, c, d)
        if metric.startswith("P1"):
            assert m["unit"] == r["unit"]                         # same best simple baseline
    record(results_dir, "reproduction_detail.tsv", rows)

@pytest.mark.parametrize("tool", TOOLS)
def test_random_set_percentile(bundle, tool, results_dir):
    res = run(bundle, tool)
    A = bundle.reference("canonical_A1_percentile_summary")
    A = A[(A.method == tool) & (A.dataset == bundle.dataset_id)]
    if not len(A):
        assert not res.percentile_summary
        return
    r = A.iloc[0]; ps = res.percentile_summary
    rows = []
    for c in ["n", "mean_u", "mean_u_ci_low", "mean_u_ci_high", "median_u", "ks_D", "ks_p", "binom_low_p", "binom_high_p"]:
        d = abs(float(ps[c]) - float(r[c]))
        rows.append(dict(tool=tool, level="A1_percentile", column=c, n=1, max_abs_diff=d, nan_mismatch=0))
        assert d <= 5e-6, (c, d)                                  # canonical TSV written with %.6g
    Ul = bundle.reference("canonical_A1_percentiles_long")
    Ul = Ul[(Ul.method == tool) & (Ul.dataset == bundle.dataset_id)].set_index("metabolite")
    d = float(np.max(np.abs(res.percentiles.set_index("metabolite").u.reindex(Ul.index).values - Ul.u.values)))
    assert d <= 5e-6
    record(results_dir, "reproduction_detail.tsv", rows)

@pytest.mark.parametrize("tool", TOOLS)
def test_tost(bundle, tool, results_dir):
    res = run(bundle, tool)
    T = bundle.reference("canonical_tost_equivalence")
    T = T[(T.tool == tool) & (T.bootstrap == "metabolite") & (T.dataset == bundle.dataset_id)].set_index(["comparator", "margin"])
    M = res.tost.set_index(["comparator", "margin"])
    assert set(M.index) == set(T.index)
    rows = []
    for k, r in T.iterrows():
        # v0.2.0: the canonical column n_metabolites (= size of the fixed metabolite universe, not a sample size) is reported
        # as n_metabolites_universe; the true paired denominator is tested in test_stats_v3.py
        for c, cm in [("delta_median",) * 2, ("ci90_low",) * 2, ("ci90_high",) * 2, ("ci95_low",) * 2, ("ci95_high",) * 2,
                      ("n_metabolites_universe", "n_metabolites")]:
            d, nm = cmp([M.loc[k, c]], [r[cm]])
            rows.append(dict(tool=tool, level="TOST", column=f"{k[0]}|{k[1]}|{c}", n=1, max_abs_diff=d, nan_mismatch=nm))
            assert nm == 0 and d <= TOL, (k, c, d)
        assert M.loc[k, "call"] == r["call"] == M.loc[k, "call_conditional"]
        assert bool(M.loc[k, "ci95_excludes_0"]) == bool(r["ci95_excludes_0"])
    record(results_dir, "reproduction_detail.tsv", rows)

def test_reference_baselines_pooled(bundle, results_dir):
    """B-enzyme_producers, B-random95 and B-random50 pooled values recomputed from the shipped section rows = canonical."""
    from spatialmetabbench.evaluate import baseline_tables
    PB = baseline_tables(bundle)["PB"]
    L = bundle.reference("canonical_scores_long")
    rows = []
    for meth in ["B-enzyme_producers", "B-random95", "B-random50", "B-anatomy", "ceiling_ridge", "ceiling_lgbm"]:
        can = L[(L.dataset == bundle.dataset_id) & (L.method == meth) & (L.level == "metabolite") & (L.test == "within_tissue")].set_index(["subset", "metabolite", "metric"])
        mine = PB[PB.method == meth].set_index(["subset", "metabolite", "metric"])
        assert set(mine.index) == set(can.index), meth
        for c in ["value", "q", "n"]:
            d, nm = cmp(mine.loc[can.index, c], can[c])
            rows.append(dict(tool=meth, level="metabolite", column=c, n=len(can), max_abs_diff=d, nan_mismatch=nm))
            assert nm == 0 and d <= TOL, (meth, c, d)
    record(results_dir, "reproduction_detail.tsv", rows)
