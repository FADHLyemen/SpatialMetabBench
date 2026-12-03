"""v0.2.0 (POST-HOC): variance-corrected (variogram-matched GRF) null as a sensitivity mode, against the benchmark's null-v3
outputs for Godfrey (variant c_grf, metabolite bootstrap). Set SMB_SKIP_SLOW=1 to skip (first run builds the comparator maps,
a few minutes on 4 cores; cached under tests/_results/grf_cache)."""
import os, numpy as np, pandas as pd, pytest
from conftest import record
import spatialmetabbench as smb
from spatialmetabbench import sensitivity_grf as SG

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = ["Compass", "scFEA", "METAFlux", "scCellFie", "MEBOCOST", "MGFEA", "GAZE"]
pytestmark = pytest.mark.skipif(os.environ.get("SMB_SKIP_SLOW") == "1", reason="SMB_SKIP_SLOW=1")
_CACHE = {}

def run(bundle, tool, results_dir):
    if tool not in _CACHE:
        _CACHE[tool] = smb.evaluate(bundle.example_prediction(tool), bundle, name=tool, sensitivity="grf",
                                    grf_cache_dir=os.path.join(results_dir, "grf_cache"))
    return _CACHE[tool]

def _maps_cmp(mine, ref, method, results_dir, tag):
    k = ["section_id", "feature_id", "set_j"]
    ref = ref.assign(feature_id=ref.feature_id.astype(str)); mine = mine.assign(feature_id=mine.feature_id.astype(str))
    m = ref.merge(mine, on=k, suffixes=("_ref", ""), how="left")
    assert m.v_c.notna().all(), f"{method}: {int(m.v_c.isna().sum())} reference maps not recomputed"
    rel = np.abs(m.v_c - m.v_c_ref) / m.v_c_ref
    dp = np.abs(m.prho_re - m.prho_re_ref)
    # ell/nu are grid values; the reference TSV stores them in decimal, so compare with a relative tolerance
    fit_same = float((np.isclose(m.ell_hat, m.ell_hat_ref, rtol=1e-9, atol=0) & np.isclose(m.nu_hat, m.nu_hat_ref, rtol=0, atol=1e-9)).mean())
    record(results_dir, "reproduction_detail.tsv", [dict(tool=method, level=f"grf_maps_{tag}", column="v_c_rel", n=len(m),
                                                         max_abs_diff=float(rel.max()), nan_mismatch=0),
                                                    dict(tool=method, level=f"grf_maps_{tag}", column="fit_identical_frac", n=len(m),
                                                         max_abs_diff=1 - fit_same, nan_mismatch=0)])
    return rel, dp, fit_same

@pytest.mark.parametrize("tool", TOOLS)
def test_tool_maps_v_c(bundle, tool, results_dir):
    res = run(bundle, tool, results_dir)
    ref = pd.read_csv(os.path.join(HERE, "data", "null_v3_godfrey_maps_tools.tsv.gz"), sep="\t")
    ref = ref[ref.method == tool]
    # maps that can enter a statistic: evaluated section rows with a defined partial rho. The null-v3 map table also holds 3 GAZE
    # maps of mz_197.00218 that are constant within tissue domains (partial rho undefined, never pooled); they are excluded here.
    ev = set(zip(res.sections.section_id, res.sections.feature_id.astype(str)))
    ref = ref[[(s, str(f)) in ev for s, f in zip(ref.section_id, ref.feature_id)] & np.isfinite(ref.prho_re.values)]
    assert len(ref) > 0
    rel, dp, fit_same = _maps_cmp(res.sensitivity["grf"]["maps"], ref, tool, results_dir, "tool")
    assert dp.max() <= 1e-10 and fit_same == 1.0 and rel.max() <= 1e-8

def test_comparator_maps_v_c(bundle, results_dir):
    Mc = SG.comparator_maps(bundle, cache_dir=os.path.join(results_dir, "grf_cache"))
    ref = pd.read_csv(os.path.join(HERE, "data", "null_v3_godfrey_maps_tools.tsv.gz"), sep="\t")
    rel, dp, fit_same = _maps_cmp(Mc[Mc.method == "B-enzyme_producers"], ref[ref.method == "B-enzyme_producers"], "B-enzyme_producers",
                                  results_dir, "producer_enzymes")
    # canonical producer-enzyme maps were stored as float32 (|d prho| up to ~5e-6 in the benchmark's own validation)
    assert dp.max() <= 1e-5 and fit_same >= 0.98 and np.median(rel) <= 1e-6
    refr = pd.read_csv(os.path.join(HERE, "data", "null_v3_godfrey_maps_random_sets0-4.tsv.gz"), sep="\t")
    rel, dp, fit_same = _maps_cmp(Mc[(Mc.method == "B-random") & (Mc.set_j < 5)], refr, "B-random(0-4)", results_dir, "random_sets")
    assert dp.max() <= 1e-10 and fit_same == 1.0 and rel.max() <= 1e-8

@pytest.mark.parametrize("tool", TOOLS)
def test_grf_endpoints(bundle, tool, results_dir):
    res = run(bundle, tool, results_dir)
    E = res.sensitivity["grf"]["endpoints"]
    ref = pd.read_csv(os.path.join(HERE, "data", "null_v3_godfrey_endpoints.tsv"), sep="\t")
    ref = ref[ref.method == tool]
    rows = []
    for _, r in ref.iterrows():
        null = "canonical_msr" if r.variant == "canonical" else "grf"
        m = E[(E.null == null) & (E.statistic == r.statistic)]
        assert len(m) == 1, (null, r.statistic)
        m = m.iloc[0]
        tol = 1e-10 if null == "canonical_msr" else 2e-4          # GRF comparator maps regenerated from the bundle (see test above)
        for c_m, c_r in [("estimate", "estimate"), ("ci95_low", "ci_low"), ("ci95_high", "ci_high"), ("ci90_low", "ci90_low"), ("ci90_high", "ci90_high")]:
            a, b = float(m[c_m]), float(r[c_r])
            d = 0.0 if (np.isnan(a) and np.isnan(b)) else abs(a - b)
            rows.append(dict(tool=tool, level=f"grf_endpoints_{null}", column=f"{r.statistic}|{c_m}", n=1, max_abs_diff=d, nan_mismatch=0))
            assert d <= tol, (null, r.statistic, c_m, a, b)
        assert int(m.n_paired_metabolites) == int(r.n_paired) and int(m.n_valid) == int(r.n_valid_reps)
    record(results_dir, "reproduction_detail.tsv", rows)
    # TOST calls and P2
    T = res.sensitivity["grf"]["tost"]
    TR = pd.read_csv(os.path.join(HERE, "data", "null_v3_godfrey_tost.tsv"), sep="\t"); TR = TR[TR.tool == tool]
    for _, r in TR.iterrows():
        null = "canonical_msr" if r.variant == "canonical" else "grf"
        m = T[(T.null == null) & (T.comparator == r.comparator) & (T.margin == r.margin)].iloc[0]
        assert m.call_conditional == r.call, (null, r.comparator, r.margin, m.call_conditional, r.call)
    P2 = pd.read_csv(os.path.join(HERE, "data", "null_v3_godfrey_p2.tsv"), sep="\t"); P2 = P2[P2.method == tool]
    for _, r in P2.iterrows():
        null = "canonical_msr" if r.variant == "canonical" else "grf"
        m = E[(E.null == null) & (E.statistic == "P2_normal_theory")].iloc[0]
        assert int(m.n_significant) == int(r.n_sig) and int(m.n_paired_metabolites) == int(r.n_metabolites), (null, m.n_significant, r.n_sig)
