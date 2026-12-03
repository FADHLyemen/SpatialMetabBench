"""TOST equivalence engine from canonical code/stats_v2/sv_common.py (Cube, dl_pool, pooled_values) and
code/stats_v2/sv_robustness.py (rep_stats, point_and_best, metabolite bootstrap) and sv_confidence.part_tost (call rule).
Bodies unchanged; restricted to the 'metabolite' bootstrap scheme of one dataset."""
import zlib
import numpy as np, pandas as pd

SEED = 20261122
N_BOOT = 2000
MIN_SPOTS, MIN_SIGNAL_FRAC = 200, 0.10
P1_BASE = ["B-enzyme_producers", "B-random95"]

def rng(*parts): return np.random.default_rng([SEED, zlib.crc32("\x1f".join(map(str, parts)).encode())])

def fisher_z(r):
    return np.arctanh(np.clip(np.asarray(r, float), -0.999999, 0.999999))

def subset_mask(D, subset):
    base = ~D.excluded.astype(bool)
    if subset == "primary": return base & D.reg_pass.astype(bool)
    if subset == "all_sections": return base
    if subset == "high_confidence": return base & D.reg_pass.astype(bool) & D.high_confidence.fillna(False).astype(bool)
    raise ValueError(subset)

class Cube:
    """One dataset x subset x stat: section-level effects as arrays (canonical sv_common.Cube).
    mets: optional fixed metabolite universe (canonical: sorted union over ALL canonical methods)."""
    def __init__(self, S, R, ds, subset="primary", stat="prho", cover=None, mets=None):
        var = "pvar_null" if stat == "prho" else "var_null"
        D = S[(S.dataset == ds) & subset_mask(S, subset)]
        D = D[np.isfinite(D[stat]) & np.isfinite(D[var]) & (D[var] > 0)]
        Rr = R[(R.dataset == ds) & subset_mask(R, subset)]
        Rr = Rr[np.isfinite(Rr[stat]) & np.isfinite(Rr[var]) & (Rr[var] > 0)]
        if cover is not None:
            cm = set(cover[cover.dataset == ds].metabolite)
            Rr = Rr[Rr.metabolite.isin(cm)]
        self.sections = sorted(set(D.section_id) | set(Rr.section_id))
        self.mets = sorted(set(D.metabolite) | set(Rr.metabolite)) if mets is None else list(mets)
        missing = (set(D.metabolite) | set(Rr.metabolite)) - set(self.mets)
        if missing:
            raise ValueError(f"{len(missing)} metabolites outside the fixed metabolite universe, e.g. {sorted(missing)[:3]}")
        si = {s: i for i, s in enumerate(self.sections)}; mi = {m: i for i, m in enumerate(self.mets)}
        nm, ns = len(self.mets), len(self.sections)
        self.z, self.v = {}, {}
        for meth, g in D.groupby("method"):
            Z = np.full((nm, ns), np.nan); V = np.full((nm, ns), np.nan)
            Z[g.metabolite.map(mi).values, g.section_id.map(si).values] = fisher_z(g[stat].values)
            V[g.metabolite.map(mi).values, g.section_id.map(si).values] = g[var].values
            self.z[meth], self.v[meth] = Z, V
        nj = int(Rr.set_j.max()) + 1 if len(Rr) else 0
        self.zr = np.full((nj, nm, ns), np.nan); self.vr = np.full((nj, nm, ns), np.nan)
        if len(Rr):
            a, b, c_ = Rr.set_j.values.astype(int), Rr.metabolite.map(mi).values, Rr.section_id.map(si).values
            self.zr[a, b, c_] = fisher_z(Rr[stat].values); self.vr[a, b, c_] = Rr[var].values
        self.ds, self.subset, self.stat = ds, subset, stat

def dl_pool(Z, V, cnt=None):
    """DerSimonian-Laird pooling along the last axis (canonical sv_common.dl_pool, method='DL')."""
    Z = np.asarray(Z, float); V = np.asarray(V, float)
    ok = np.isfinite(Z) & np.isfinite(V) & (V > 0)
    c = np.ones(Z.shape[-1]) if cnt is None else np.asarray(cnt, float)
    c = np.broadcast_to(c, Z.shape) * ok
    Zs = np.where(ok, Z, 0.0); Vs = np.where(ok, V, 1.0)
    w = c / Vs
    k = c.sum(-1)
    W = w.sum(-1)
    with np.errstate(invalid="ignore", divide="ignore"):
        zbar = (w * Zs).sum(-1) / W
        Q = (w * (Zs - zbar[..., None]) ** 2).sum(-1)
        Cc = W - (w ** 2).sum(-1) / W
        tau2 = np.where((k > 1) & (Cc > 0), np.maximum(0.0, (Q - (k - 1)) / Cc), 0.0)
        ws = c / (Vs + tau2[..., None])
        est = (ws * Zs).sum(-1) / ws.sum(-1)
        se = np.sqrt(1.0 / ws.sum(-1))
    est = np.where(k > 0, est, np.nan); se = np.where(k > 0, se, np.nan)
    return est, se, tau2, k

def pooled_values(cube, method_names=None, cnt=None):
    out = {}
    for meth in (method_names or cube.z.keys()):
        est, se, t2, k = dl_pool(cube.z[meth], cube.v[meth], cnt)
        out[meth] = np.tanh(est)
    if cube.zr.shape[0]:
        est, se, t2, k = dl_pool(cube.zr, cube.vr, cnt)          # (sets, m)
        vals = np.tanh(est)
        nfin = np.isfinite(vals).sum(0)
        with np.errstate(all="ignore"):
            q95 = np.nanquantile(vals, 0.95, axis=0) if vals.size else np.full(len(cube.mets), np.nan)
            q50 = np.nanquantile(vals, 0.50, axis=0) if vals.size else np.full(len(cube.mets), np.nan)
        out["B-random95"] = np.where(nfin >= 50, q95, np.nan)
        out["B-random50"] = np.where(nfin >= 50, q50, np.nan)
    return out

def rep_stats(pv, idx, best, methods):
    """delta_vs_<comparator> on resampled metabolite indices (canonical sv_robustness.rep_stats, delta part)."""
    out = {}
    for m in methods:
        if m not in pv or best.get(m) is None: continue
        a = pv[m][idx]
        for comp in ["B-random50", "B-enzyme_producers"]:
            c_ = pv[comp][idx]; ok2 = np.isfinite(a) & np.isfinite(c_)
            out[(f"delta_vs_{comp}", m)] = np.median(a[ok2]) - np.median(c_[ok2]) if ok2.sum() >= 3 else np.nan
    return out

def best_simple(pv, methods):
    best = {}
    for m in methods:
        if m not in pv: continue
        ok = np.isfinite(pv[m]) & np.isfinite(pv["B-random95"]) & np.isfinite(pv["B-enzyme_producers"])
        if ok.sum() < 3: best[m] = None; continue
        best[m] = max(P1_BASE, key=lambda b: np.median(pv[b][ok]))
    return best

def tost(cube, methods, margins=(0.05, 0.025)):
    """Metabolite-bootstrap TOST of median pooled partial rho (method - comparator), 90% CI, as stats_v2 (scheme 'metabolite')."""
    pv = pooled_values(cube)
    n = len(cube.mets)
    best = best_simple(pv, methods)
    point = rep_stats(pv, np.arange(n), best, methods)
    g = rng("stats_v2_boot", "metabolite", cube.ds)
    Rb = pd.DataFrame([rep_stats(pv, g.integers(0, n, n), best, methods) for _ in range(N_BOOT)])
    rows = []
    for key in Rb.columns:
        v = Rb[key].values.astype(float); fin = np.isfinite(v)
        lo90 = np.quantile(v[fin], 0.05) if fin.sum() > 20 else np.nan; hi90 = np.quantile(v[fin], 0.95) if fin.sum() > 20 else np.nan
        lo95 = np.quantile(v[fin], 0.025) if fin.sum() > 20 else np.nan; hi95 = np.quantile(v[fin], 0.975) if fin.sum() > 20 else np.nan
        for delta in margins:
            lo, hi = lo90, hi90
            if not (np.isfinite(lo) and np.isfinite(hi)): call = "not_estimable"
            elif lo > -delta and hi < delta: call = "equivalent"
            elif hi < -delta: call = "worse_beyond_margin"
            elif lo > delta: call = "better_beyond_margin"
            else: call = "inconclusive"
            rows.append(dict(dataset=cube.ds, method=key[1], comparator=key[0].replace("delta_vs_", ""), bootstrap="metabolite",
                             margin=delta, delta_median=point.get(key, np.nan), ci90_low=lo, ci90_high=hi, ci95_low=lo95, ci95_high=hi95,
                             ci95_excludes_0=bool(np.isfinite(lo95) and (lo95 > 0 or hi95 < 0)), call=call, n_metabolites=n))
    return pd.DataFrame(rows), pv
