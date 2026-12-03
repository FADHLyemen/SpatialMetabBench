"""Unit tests of the vendored harness (synthetic data) and the byte-identity of the vendored metrics module."""
import hashlib, os
import numpy as np
import spatialmetabbench._harness.metrics as M
from spatialmetabbench._harness import common as C

CANONICAL_BM_METRICS_SHA256 = "7527861d058764405330be08568dc7bf78501868422d1f6d262a9772f0e06182"   # code/benchmark/bm_metrics.py @ benchmark-v2.0

def test_vendored_metrics_identical_to_canonical():
    h = hashlib.sha256(open(M.__file__, "rb").read()).hexdigest()
    assert h == CANONICAL_BM_METRICS_SHA256

def test_re_meta_fixed_effect_limit():
    z = np.array([0.1, 0.1, 0.1]); v = np.array([0.01, 0.02, 0.04])
    m = M.re_meta(z, v)
    assert abs(m["est"] - 0.1) < 1e-12 and m["tau2"] == 0.0 and m["k"] == 3

def test_bh_monotone_and_bounded():
    p = np.array([0.001, 0.04, 0.03, 0.5, np.nan])
    q = M.bh(p)
    assert np.isnan(q[-1]) and (q[:4] >= p[:4]).all() and (q[:4] <= 1).all()
    assert q[1] == q[2]           # BH step-up: 0.03 and 0.04 share the adjusted value 0.0533

def test_msr_surrogates_preserve_variance_and_spectrum():
    g = np.random.default_rng(1)
    xy = np.column_stack([np.repeat(np.arange(15), 15), np.tile(np.arange(15), 15)]).astype(float) * 100
    dom = np.where(xy[:, 0] < 700, "a", "b")
    S = M.MSRSection(xy, dom, n_surr=200, seed=C.stable_seed("test"))
    x = xy[:, 0] / 100 + g.normal(size=len(xy))
    sur = S.surrogates(x, 50)
    assert np.allclose(sur.var(1), x.var(), rtol=1e-10)
    c = S.V.T @ (x - x.mean()); cs = S.V.T @ (sur[0] - sur[0].mean())
    assert np.allclose(np.abs(c), np.abs(cs))

def test_msr_null_centred_for_independent_maps():
    g = np.random.default_rng(2)
    xy = g.uniform(0, 3000, size=(400, 2)); dom = np.where(xy[:, 0] < 1500, "a", "b")
    S = M.MSRSection(xy, dom, n_surr=1000, seed=C.stable_seed("test2"))
    st = S.stats(g.normal(size=(400, 5)), g.normal(size=(400, 5)))
    assert np.all((st["p_one"] > 0) & (st["p_one"] <= 1)) and np.all(np.abs(st["rho"]) < 0.3)

def test_stable_seed_is_canonical():
    assert C.stable_seed("msr", "desi_visium_godfrey2025", "BC_525")[0] == 20261122
