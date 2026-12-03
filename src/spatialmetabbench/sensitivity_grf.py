"""Variance-corrected spatial null (variogram-matched Gaussian random field, GRF) as a SENSITIVITY mode (v0.2.0; POST-HOC).

Source: benchmark-v3.0-null, variant (c) "c_grf" (docs/calibrated_null_v3.md of the benchmark; code/null_v3/nv_common.py,
nv_maps.py, nv_eval.py). Status in the benchmark: *best available, NOT calibrated* (it holds section-level type-I near 0.05 on
held-out maps and covers 0 under the null, but under-covers in a long-range signal scenario). Use it as a sensitivity analysis,
never as the headline result; the canonical numbers remain those of the MSR null (benchmark-v2.0).

Why: the canonical MSR null variance treats V'SigmaV as diagonal in the Moran eigenbasis and underestimates the sampling
variance of a correlation between two *smooth* maps. The size of the bias depends on the smoothness of the prediction, so it
does not cancel between methods.

What is computed (per primary section, i.e. registration-QC-passing with >= 200 spots):
* Partial-Spearman space: centred average ranks with the tissue-domain design regressed out (as the canonical partial rho).
* An exponential + nugget covariance S = (1 - nu) K_ell + nu I is fitted to each prediction map by matching six distance-band
  Moran statistics (0-150, 150-250, 250-400, 400-600, 600-900, 900-1300 um) to their exact expectations after residualisation,
  on a fixed grid (ell: 24 values 20-20,000 um; nu: 0-0.95 by 0.05).
* v_c = y'Sy / (tr(PS) y'y), the variance of the partial correlation under the fitted field, replaces the MSR null variance
  as the within-section variance in DerSimonian-Laird pooling (cells without a finite v_c keep the MSR variance). No MSR quantity
  is used by v_c.
The same variance is computed for the comparators (producer enzymes and the 100 matched random gene sets, all regenerated from
the bundle), and P1, the deltas vs B-random50 / producer enzymes (metabolite bootstrap, the stats_v2 RNG stream), TOST under
both replicate rules and P2 (normal-theory one-sided p of the pooled estimate, BH q < 0.10) are recomputed.

Cost: the geometry of one section needs 24 dense n x n kernels (n <= ~3,500 spots here); the comparator maps (~15,000 per
section) are computed once per bundle and cached (in memory, and on disk when ``cache_dir`` is given). On 4 cores the example
bundle takes a few minutes the first time.
"""
import os, time
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from ._harness import metrics as M, common as C, stats_v2 as SV
from . import stats_v3 as S3

LABEL = "POST-HOC sensitivity (GRF variance-corrected null; benchmark-v3.0-null variant c; best available, not calibrated)"
BANDS = [(0, 150), (150, 250), (250, 400), (400, 600), (600, 900), (900, 1300)]
ELL_GRID = np.geomspace(20.0, 20000.0, 24)
NU_GRID = np.round(np.arange(0.0, 0.951, 0.05), 2)
CHUNK = 400
CACHE_VERSION = "grf-v1"
_MEM = {}


# ----------------------------------------------------------------------------------------- geometry (nv_common, unchanged)
def knn_sparse(xy, k=6):
    """Sparse version of metrics.knn_weights (same graph: kNN k=6, symmetrised by max, binary)."""
    xy = np.asarray(xy, float); n = len(xy); k = min(k, n - 1)
    _, idx = cKDTree(xy).query(xy, k + 1)
    rows = np.repeat(np.arange(n), k); cols = idx[:, 1:].ravel()
    W = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    W = W.maximum(W.T).tocsr(); W.data[:] = 1.0
    return W


def rank_resid(X, Dq):
    """Centred average ranks of each column, domain design regressed out (the space of the partial Spearman)."""
    X = np.asarray(X, float)
    if X.ndim == 1: X = X[:, None]
    return M.residualise(M.centre(M.ranks(X)), Dq)


class Geom:
    """Per-section geometry; Yr (n x m) = residualised centred rank targets for which y'K y is tabulated on the grid."""
    def __init__(self, xy, domains, Yr=None):
        self.xy = np.asarray(xy, float); n = self.n = len(self.xy)
        self.Dq = M.orth_design(domains); self.q = self.Dq.shape[1]
        self.W = knn_sparse(self.xy); self.Wsum = float(self.W.sum())
        self.D = cdist(self.xy, self.xy)
        tree = cKDTree(self.xy)
        pairs = tree.query_pairs(BANDS[-1][1] + 1e-9, output_type="ndarray")
        d = np.linalg.norm(self.xy[pairs[:, 0]] - self.xy[pairs[:, 1]], axis=1)
        self.bpairs, self.Wb = [], []
        for lo, hi in BANDS:
            m = (d > lo) & (d <= hi)
            i, j = pairs[m, 0], pairs[m, 1]
            self.bpairs.append((i, j))
            self.Wb.append(sp.csr_matrix((np.ones(2 * len(i)), (np.r_[i, j], np.r_[j, i])), shape=(n, n)))
        self.npairs = np.array([len(i) for i, _ in self.bpairs])
        self.t0 = np.array([-2.0 * np.sum(np.einsum("ij,ij->i", self.Dq[i], self.Dq[j])) for i, j in self.bpairs])
        self.T0 = float(n - self.q)
        L = len(ELL_GRID)
        self.tb = np.zeros((L, len(BANDS))); self.trPK = np.zeros(L)
        self.Yr = None if Yr is None else np.asarray(Yr, float)
        self.a = None if Yr is None else np.zeros((L, self.Yr.shape[1]))
        for li, ell in enumerate(ELL_GRID):
            K = np.exp(-self.D / ell)
            A = K @ self.Dq
            B = self.Dq.T @ A
            self.trPK[li] = n - np.trace(B)
            for bi, (i, j) in enumerate(self.bpairs):
                v = K[i, j] - np.einsum("ij,ij->i", A[i], self.Dq[j]) - np.einsum("ij,ij->i", self.Dq[i], A[j]) \
                    + np.einsum("ij,ij->i", self.Dq[i] @ B, self.Dq[j])
                self.tb[li, bi] = 2.0 * v.sum()
            if self.Yr is not None:
                self.a[li] = np.einsum("ij,ij->j", self.Yr, K @ self.Yr)
            del K
        if self.Yr is not None:
            self.yy = (self.Yr ** 2).sum(0)
        nu = NU_GRID[None, :, None]
        num = (1 - nu) * self.tb[:, None, :] + nu * self.t0[None, None, :]
        den = (1 - nu) * self.trPK[:, None, None] + nu * self.T0
        self.G = num / den
        del self.D

    def moran(self, Xr):
        Xr = np.asarray(Xr, float)
        num = np.einsum("ij,ij->j", Xr, self.W @ Xr); den = (Xr ** 2).sum(0)
        with np.errstate(invalid="ignore", divide="ignore"):
            return self.n / self.Wsum * num / den

    def band_stats(self, Xr):
        den = (Xr ** 2).sum(0)
        out = np.empty((Xr.shape[1], len(BANDS)))
        for bi, Wb in enumerate(self.Wb):
            with np.errstate(invalid="ignore", divide="ignore"):
                out[:, bi] = np.einsum("ij,ij->j", Xr, Wb @ Xr) / den
        return out

    def fit(self, Xr):
        g = self.band_stats(Xr)
        Gf = self.G.reshape(-1, len(BANDS))
        sse = ((g[:, None, :] - Gf[None, :, :]) ** 2).sum(-1)
        k = np.nanargmin(np.where(np.isfinite(sse), sse, np.inf), axis=1)
        li, ni = np.unravel_index(k, (len(ELL_GRID), len(NU_GRID)))
        return li, ni, sse[np.arange(len(k)), k]

    def v_grf(self, li, ni, yidx):
        nu = NU_GRID[ni]
        num = (1 - nu) * self.a[li, yidx] + nu * self.yy[yidx]
        den = ((1 - nu) * self.trPK[li] + nu * self.T0) * self.yy[yidx]
        return num / den


# ----------------------------------------------------------------------------------------- per-section maps (nv_maps.run_task)
class SectionGRF:
    """Geometry + targets of one primary section, and v_c of prediction maps against those targets."""
    def __init__(self, bundle, block, section_id):
        Ob, Y, fids = bundle.target_matrix(block)
        Y = Y.astype(np.float64)
        m = (Ob.section_id == section_id).values
        self.Os = Os = Ob[m].reset_index(drop=True); Ys = Y[m]
        self.fids = [str(f) for f in fids]; self.block, self.section_id = block, section_id
        with np.errstate(invalid="ignore"):
            tgt_ok = np.isfinite(Ys).all(0) & (np.nanstd(Ys, 0) > 0) & ((Ys > 0).mean(0) >= C.MIN_SIGNAL_FRAC)
        self.tcols = np.where(tgt_ok)[0]; self.tpos = {j: i for i, j in enumerate(self.tcols)}
        self.Dq = M.orth_design(Os.domain.values)
        Yr = rank_resid(Ys[:, self.tcols], self.Dq)
        self.G = Geom(Os[["x_um", "y_um"]].values, Os.domain.values, Yr)
        self.IY = self.G.moran(Yr); self.nyr = np.sqrt((Yr ** 2).sum(0)); self.Yr = Yr

    def score(self, P, cols, method, set_j=None):
        """P: n x len(cols) predictions (rows in section obs order) for block feature indices cols. Returns a DataFrame."""
        P = np.asarray(P, float); rows = []
        keep = [i for i, j in enumerate(cols) if j in self.tpos and np.isfinite(P[:, i]).all() and np.std(P[:, i]) > 0]
        for a in range(0, len(keep), CHUNK):
            kk = keep[a:a + CHUNK]
            Xr = rank_resid(P[:, kk], self.Dq)
            yi = np.array([self.tpos[cols[i]] for i in kk])
            nx = np.sqrt((Xr ** 2).sum(0)); okx = nx > 1e-9
            with np.errstate(invalid="ignore", divide="ignore"):
                rp = (Xr * self.Yr[:, yi]).sum(0) / (nx * self.nyr[yi])
            IX = self.G.moran(Xr); li, ni, sse = self.G.fit(np.where(okx, Xr, 1e-12))
            vc = self.G.v_grf(li, ni, yi)
            rows.append(pd.DataFrame(dict(block=self.block, section_id=self.section_id, feature_id=[self.fids[cols[i]] for i in kk],
                                          method=method, set_j=(-1 if set_j is None else np.asarray(set_j)[kk]),
                                          prho_re=np.where(okx, rp, np.nan), IX=np.where(okx, IX, np.nan), IY=self.IY[yi],
                                          ell_hat=np.where(okx, ELL_GRID[li], np.nan), nu_hat=np.where(okx, NU_GRID[ni], np.nan),
                                          v_c=np.where(okx, vc, np.nan))))
        return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()

    def score_frame(self, Pf, method):
        """Pf: feature-level prediction frame (section_id, obs_id, feature columns)."""
        g = Pf[Pf.section_id == self.section_id]
        if not len(g): return pd.DataFrame()
        P = g.set_index(g.obs_id.astype(str)).drop(columns=["section_id", "obs_id"])
        P.columns = P.columns.astype(str)
        P = P.reindex(self.Os.obs_id.astype(str).values)
        ev = [j for j, f in enumerate(self.fids) if f in P.columns]
        if not ev: return pd.DataFrame()
        return self.score(P[[self.fids[j] for j in ev]].values.astype(np.float64), ev, method)


def primary_sections(bundle):
    T = bundle.section_table()
    return [(r.block, r.section_id) for r in T.itertuples() if bool(r.reg_pass) and r.n_spots >= C.MIN_SPOTS]


def _geoms(bundle, log):
    key = (bundle.path, "geom")
    if key not in _MEM:
        out = {}
        for block, s in primary_sections(bundle):
            t0 = time.time(); out[s] = SectionGRF(bundle, block, s)
            log(f"GRF geometry {s}: n={out[s].G.n}, targets={len(out[s].tcols)} ({time.time() - t0:.0f}s)")
        _MEM[key] = out
    return _MEM[key]


def comparator_maps(bundle, cache_dir=None, verbose=False):
    """v_c of the comparator maps (B-enzyme_producers, the 100 matched random sets) on the primary sections, from the bundle."""
    from . import baselines as BL
    log = (lambda *a: print(time.strftime("%H:%M:%S"), *a, flush=True)) if verbose else (lambda *a: None)
    key = (bundle.path, "comparators")
    if key in _MEM: return _MEM[key]
    cf = os.path.join(cache_dir, f"{bundle.dataset_id}.{bundle.meta.get('bundle_version', 'x')}.{CACHE_VERSION}.comparators.parquet") if cache_dir else None
    if cf and os.path.exists(cf):
        _MEM[key] = pd.read_parquet(cf); log("GRF comparator maps from cache", cf); return _MEM[key]
    geo = _geoms(bundle, log)
    PE = BL.producer_enzymes(bundle)
    sets = BL.matched_random_sets(bundle)
    rows = []
    for block in bundle.blocks:
        Ob, Y, fids = bundle.target_matrix(block)
        E, genes = bundle.expression(block)
        gi = pd.Series(np.arange(len(genes)), index=genes)
        fl = [str(f) for f in fids]
        sb = sets[sets.block == block]
        lists = {f: [sorted(gi[x] for x in s.split("|") if x) for s in g.sort_values("set_j").genes] for f, g in sb.groupby("feature_id", sort=False)}
        for s, SG in geo.items():
            if SG.block != block: continue
            t0 = time.time()
            rows.append(SG.score_frame(PE, "B-enzyme_producers"))
            m = (Ob.section_id == s).values; Es = E[m]
            for f, lst in lists.items():
                j = fl.index(f)
                if j not in SG.tpos: continue
                Wm = sp.csr_matrix((np.concatenate([[1.0 / len(q)] * len(q) for q in lst]),
                                    (np.concatenate(lst), np.repeat(np.arange(len(lst)), [len(q) for q in lst]))), shape=(Es.shape[1], len(lst)))
                P = np.asarray((Es @ Wm).todense())
                rows.append(SG.score(P, [j] * P.shape[1], "B-random", set_j=np.arange(P.shape[1])))
            log(f"GRF comparator maps {s} ({time.time() - t0:.0f}s)")
    X = pd.concat([r for r in rows if len(r)], ignore_index=True)
    if cf:
        os.makedirs(cache_dir, exist_ok=True); X.to_parquet(cf + ".tmp"); os.replace(cf + ".tmp", cf)
    _MEM[key] = X
    return X


def submission_maps(Pf, bundle, name, verbose=False):
    log = (lambda *a: print(time.strftime("%H:%M:%S"), *a, flush=True)) if verbose else (lambda *a: None)
    geo = _geoms(bundle, log)
    X = [SG.score_frame(Pf, name) for SG in geo.values()]
    X = [x for x in X if len(x)]
    return pd.concat(X, ignore_index=True) if X else pd.DataFrame(columns=["block", "section_id", "feature_id", "method", "set_j", "v_c"])


# ----------------------------------------------------------------------------------------- re-evaluation (nv_eval, variant c_grf)
def _fill(cube, Mp):
    mi = {m: i for i, m in enumerate(cube.mets)}; si = {s: i for i, s in enumerate(cube.sections)}
    Mp = Mp[Mp.metabolite.isin(mi) & Mp.section_id.isin(si)]
    a = Mp.metabolite.map(mi).values; b = Mp.section_id.map(si).values; vals = Mp.v_c.values
    out = {}
    for meth in cube.z:
        A = np.full(cube.z[meth].shape, np.nan); sel = (Mp.method == meth).values
        A[a[sel], b[sel]] = vals[sel]; out[meth] = A
    Ar = np.full(cube.zr.shape, np.nan); sel = (Mp.method == "B-random").values & (Mp.set_j.values >= 0)
    if sel.any():
        Ar[Mp.set_j.values[sel].astype(int), a[sel], b[sel]] = vals[sel]
    return out, Ar


def grf_cube(cube, Mp):
    """Copy of the stats_v2 cube with the within-section variance replaced by v_c where finite and > 0."""
    import copy
    VC, VCr = _fill(cube, Mp)
    cb = copy.copy(cube); cb.v = {}; cov = {}
    for meth in cube.z:
        V0 = cube.v[meth]; fin = np.isfinite(V0)
        cb.v[meth] = np.where(np.isfinite(VC[meth]) & (VC[meth] > 0), VC[meth], V0)
        cov[meth] = (int(fin.sum()), int((fin & np.isfinite(VC[meth])).sum()))
    fin = np.isfinite(cube.vr)
    cb.vr = np.where(np.isfinite(VCr) & (VCr > 0), VCr, cube.vr)
    cov["B-random"] = (int(fin.sum()), int((fin & np.isfinite(VCr)).sum()))
    return cb, cov


def _best(pv, m):
    ok = np.isfinite(pv[m]) & np.isfinite(pv["B-random95"]) & np.isfinite(pv["B-enzyme_producers"])
    return max(["B-enzyme_producers", "B-random95"], key=lambda b: np.median(pv[b][ok])) if ok.sum() >= 3 else None


def _rep(pv, idx, m, best):
    out = {}
    x = pv[m][idx]; xf = x[np.isfinite(x)]
    out["median_prho"] = np.median(xf) if len(xf) else np.nan
    if best is not None:
        b = pv[best][idx]
        ok = np.isfinite(x) & np.isfinite(b) & np.isfinite(pv["B-random95"][idx]) & np.isfinite(pv["B-enzyme_producers"][idx])
        out["P1"] = np.median(x[ok]) - np.median(b[ok]) if ok.sum() >= 3 else np.nan
        for comp in S3.COMPARATORS:
            c_ = pv[comp][idx]; ok2 = np.isfinite(x) & np.isfinite(c_)
            out[f"delta_vs_{comp}"] = np.median(x[ok2]) - np.median(c_[ok2]) if ok2.sum() >= 3 else np.nan
    return out


def _paired(pv, m, st):
    if st == "median_prho": return int(np.isfinite(pv[m]).sum())
    if st == "P1": return int((np.isfinite(pv[m]) & np.isfinite(pv["B-random95"]) & np.isfinite(pv["B-enzyme_producers"])).sum())
    return int((np.isfinite(pv[m]) & np.isfinite(pv[st.replace("delta_vs_", "")])).sum())


def _p2(Z, V):
    est, se, t2, k = SV.dl_pool(Z, V)
    with np.errstate(all="ignore"):
        p = np.where(k > 0, stats.norm.sf(est / se), np.nan)
    val = np.tanh(est)
    fin = np.isfinite(val); q = M.bh(p[fin]) if fin.any() else np.array([]); v = val[fin]
    sig = (q < 0.10) & (v > 0)
    return dict(P2=float(sig.sum() / len(v)) if len(v) else np.nan, n_sig=int(sig.sum()), n_metabolites=int(len(v)))


def evaluate_cube(cube, Mp, name, margins=(0.05, 0.025)):
    """Endpoints of `name` in the canonical (MSR) and GRF-corrected cube. Returns (endpoint rows, tost rows, coverage)."""
    rows, trows = [], []
    cbg, cov = grf_cube(cube, Mp)
    for variant, cb in [("canonical_msr", cube), ("grf", cbg)]:
        pv = SV.pooled_values(cb)
        if name not in pv: continue
        best = _best(pv, name); n = len(cube.mets)
        point = _rep(pv, np.arange(n), name, best)
        g = SV.rng("stats_v2_boot", "metabolite", cube.ds)               # same stream as stats_v2 / null_v3
        Rb = pd.DataFrame([_rep(pv, g.integers(0, n, n), name, best) for _ in range(SV.N_BOOT)])
        for st in Rb.columns:
            v = Rb[st].values.astype(float); nv = int(np.isfinite(v).sum())
            r = dict(label=LABEL, null=variant, dataset=cube.ds, statistic=st, method=name, estimate=point.get(st, np.nan),
                     ci95_low=S3.cond_q(v, 0.025), ci95_high=S3.cond_q(v, 0.975), ci90_low=S3.cond_q(v, 0.05), ci90_high=S3.cond_q(v, 0.95),
                     ci95_low_worst_case=S3.qbound(v, 0.025, "low"), ci95_high_worst_case=S3.qbound(v, 0.975, "high"),
                     ci90_low_worst_case=S3.qbound(v, 0.05, "low"), ci90_high_worst_case=S3.qbound(v, 0.95, "high"),
                     n_paired_metabolites=_paired(pv, name, st), n_attempted=SV.N_BOOT, n_valid=nv, pct_valid=100.0 * nv / SV.N_BOOT,
                     n_metabolites_universe=n, bootstrap="metabolite", best_simple=best if st == "P1" else "")
            rows.append(r)
            if st.startswith("delta_vs_"):
                for delta in margins:
                    trows.append(dict(label=LABEL, null=variant, dataset=cube.ds, method=name, comparator=st.replace("delta_vs_", ""),
                                      bootstrap="metabolite", margin=delta, delta_median=r["estimate"],
                                      ci90_low=r["ci90_low"], ci90_high=r["ci90_high"],
                                      call_conditional=S3.tost_call(r["ci90_low"], r["ci90_high"], delta, nv),
                                      ci90_low_worst_case=r["ci90_low_worst_case"], ci90_high_worst_case=r["ci90_high_worst_case"],
                                      call_worst_case=S3.tost_call(r["ci90_low_worst_case"], r["ci90_high_worst_case"], delta, nv),
                                      n_paired_metabolites=r["n_paired_metabolites"], n_valid=nv, n_attempted=SV.N_BOOT))
        p2 = _p2(cb.z[name], cb.v[name])
        rows.append(dict(label=LABEL, null=variant, dataset=cube.ds, statistic="P2_normal_theory", method=name, estimate=p2["P2"],
                         n_paired_metabolites=p2["n_metabolites"], n_significant=p2["n_sig"], bootstrap="none"))
    cv = pd.DataFrame([dict(method=k, n_cells=a, n_cells_with_v_c=b) for k, (a, b) in cov.items()])
    return pd.DataFrame(rows), pd.DataFrame(trows), cv


def grf_sensitivity(Pf, S, bundle, name, cube_fn, cache_dir=None, verbose=False):
    """Run the GRF sensitivity for a submission. Pf: feature-level predictions; S: its section rows; cube_fn(S) -> stats_v2 cube."""
    F = bundle.features[["block", "feature_id", "metabolite"]]
    Mc = comparator_maps(bundle, cache_dir=cache_dir, verbose=verbose)
    Ms = submission_maps(Pf, bundle, name, verbose=verbose)
    Mp = pd.concat([Mc, Ms], ignore_index=True)
    Mp["feature_id"] = Mp.feature_id.astype(str)
    Mp = Mp.merge(F, on=["block", "feature_id"], how="left")
    cube = cube_fn(S)
    E, T, cov = evaluate_cube(cube, Mp, name)
    return dict(endpoints=E, tost=T, coverage=cov, maps=Ms)
