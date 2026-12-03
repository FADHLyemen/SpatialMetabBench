"""v0.2.0 (POST-HOC, round-2 review): true paired denominators, valid / attempted bootstrap replicates and the worst-case rule
for non-estimable replicates, against the benchmark's statistics-v3 tables (tests/data, Godfrey, metabolite bootstrap)."""
import os, numpy as np, pandas as pd, pytest
from conftest import record
import spatialmetabbench as smb

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = ["Compass", "scFEA", "METAFlux", "scCellFie", "MEBOCOST", "MGFEA", "GAZE"]
_CACHE = {}

def run(bundle, tool, rule="conditional"):
    if (tool, rule) not in _CACHE:
        _CACHE[(tool, rule)] = smb.evaluate(bundle.example_prediction(tool), bundle, name=tool, nonestimable_rule=rule)
    return _CACHE[(tool, rule)]

def ref():
    return pd.read_csv(os.path.join(HERE, "data", "stats_v3_godfrey_metabolite_bootstrap.tsv"), sep="\t")

def same(a, b, tol=1e-10):
    a, b = float(a), float(b)
    if np.isinf(a) or np.isinf(b): return a == b
    if np.isnan(a) or np.isnan(b): return np.isnan(a) and np.isnan(b)
    return abs(a - b) <= tol

@pytest.mark.parametrize("tool", TOOLS)
def test_paired_denominators_and_valid_replicates(bundle, tool, results_dir):
    T = run(bundle, tool).tost
    R = ref(); R = R[R.method == tool]
    rows = []
    for _, r in R.iterrows():
        comp = r.statistic.replace("delta_vs_", "")
        m = T[(T.comparator == comp) & (T.margin == 0.05)].iloc[0]
        assert int(m.n_paired_metabolites) == int(r.n_paired_metabolites), (comp, m.n_paired_metabolites, r.n_paired_metabolites)
        assert int(m.n_valid) == int(r.n_valid) and int(m.n_attempted) == int(r.n_attempted) == 2000
        assert int(m.n_metabolites_universe) == int(r.n_metabolites_cube_v2)
        assert same(m.rep_n_paired_median, r.rep_n_paired_median) and same(m.rep_n_paired_min, r.rep_n_paired_min)
        for mine, theirs in [("ci90_low_conditional", "ci90_low_cond"), ("ci90_high_conditional", "ci90_high_cond"),
                             ("ci95_low_conditional", "ci95_low_cond"), ("ci95_high_conditional", "ci95_high_cond"),
                             ("ci90_low_worst_case", "ci90_low_uncond"), ("ci90_high_worst_case", "ci90_high_uncond"),
                             ("ci95_low_worst_case", "ci95_low_uncond"), ("ci95_high_worst_case", "ci95_high_uncond")]:
            assert same(m[mine], r[theirs]), (comp, mine, m[mine], r[theirs])
        rows.append(dict(tool=tool, level="stats_v3", column=f"{comp}|n_paired={int(m.n_paired_metabolites)}|valid={int(m.n_valid)}/2000",
                         n=1, max_abs_diff=0.0, nan_mismatch=0))
    record(results_dir, "reproduction_detail.tsv", rows)

@pytest.mark.parametrize("tool", TOOLS)
def test_tost_calls_both_rules(bundle, tool):
    T = run(bundle, tool).tost
    V = pd.read_csv(os.path.join(HERE, "data", "stats_v3_godfrey_tost.tsv"), sep="\t")
    V = V[V.tool == tool]
    for _, r in V.iterrows():
        m = T[(T.comparator == r.comparator) & (T.margin == r.margin)].iloc[0]
        col = "call_conditional" if r.rule == "conditional" else "call_worst_case"
        assert m[col] == r.call, (r.comparator, r.margin, r.rule, m[col], r.call)
        assert int(m.n_paired_metabolites) == int(r.n_paired_metabolites) and int(m.n_valid) == int(r.n_valid)

def test_worst_case_rule_headline(bundle):
    """With nonestimable_rule='worst_case' the headline columns are the unconditional ones (scFEA: 1733/2000 valid -> -inf)."""
    W = run(bundle, "scFEA", "worst_case").tost
    assert (W.rule == "worst_case").all()
    assert (W.ci90_low == W.ci90_low_worst_case).all() and (W.call == W.call_worst_case).all()
    assert np.isneginf(W.ci90_low).all() and np.isposinf(W.ci90_high).all() and (W.call != "equivalent").all()
    C = run(bundle, "scFEA").tost
    assert (C.n_valid == 1733).all()
    # conditional headline unchanged (= benchmark-v2.0)
    assert (C.ci90_low == C.ci90_low_conditional).all()

def test_summary_reports_paired_n(bundle):
    s = run(bundle, "Compass").summary()
    t = s[s.statistic.str.startswith("TOST_vs_")]
    assert (t.n == 25).all() and (t.n_boot_valid == 2000).all() and (t.n_boot_attempted == 2000).all()
    p1 = s[(s.subset == "primary") & (s.statistic == "P1_median_prho_minus_best_simple")].iloc[0]
    assert p1.n_boot_attempted == 2000 and p1.n_boot_valid == 2000

def test_leaderboard_paired_n(bundle):
    lb = smb.leaderboard(bundle)
    assert "n_P1_paired" in lb
    x = lb.set_index("method")
    for t in TOOLS:
        assert x.loc[t, "n_P1_paired"] <= x.loc[t, "n_metabolites"]
