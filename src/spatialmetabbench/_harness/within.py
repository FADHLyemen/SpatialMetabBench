"""Section-level evaluation, folds, ridge and gene-set baselines from canonical code/benchmark/run_within.py
(benchmark-v2.0), bodies unchanged except that the MSR object is passed in (canonical: module-level cache msr_for)."""
import numpy as np, pandas as pd, scipy.sparse as sp
from . import common as C
from . import metrics as M

ALPHAS = 10.0 ** np.arange(-3, 4.01, 0.5)
BUFFER_UM = 200.0                                   # v2.0 primary buffer for single-donor spatial-block CV (spec sec 4)

# --------------------------------------------------------------------------- folds
def _buffer_drop(xy_tr, xy_te, buffer_um):
    """Boolean mask over training rows: True = within buffer_um of any test spot (removed from training)."""
    if buffer_um <= 0 or not len(xy_te) or not len(xy_tr):
        return np.zeros(len(xy_tr), bool)
    from scipy.spatial import cKDTree
    d, _ = cKDTree(xy_te).query(xy_tr, k=1, distance_upper_bound=buffer_um)
    return np.isfinite(d) & (d <= buffer_um)

def make_folds(O, block, buffer_um=0.0):
    """List of (test_mask, train_mask, inner_groups_for_train, flag) for one block (O rows of the block).
    v2.0 (spec sec 4): donors from O.donor (if absent, every section is its own donor). >= 2 donors: leave-one-donor-out,
    training = QC-passing sections of the other donors; inner CV groups = training donors (label = the donor's first training
    section) if >= 3, else 3 spatial folds per training section. 1 donor: per-section 5-fold spatial-block CV (500-um blocks,
    v1.2 seeds), training = the section's own other blocks minus spots within buffer_um of the test spots.
    With no donor column and buffer_um = 0 this reproduces the v1.2 folds whenever no donor has > 1 section."""
    secs = O.section_id.values
    don = O.donor.values if "donor" in O else secs
    us = list(dict.fromkeys(secs))
    sec_donor = {s: don[secs == s][0] for s in us}
    ud = list(dict.fromkeys(sec_donor[s] for s in us))
    passing = [s for s in us if O.loc[O.section_id == s, "reg_pass"].iloc[0]]
    folds = []
    if len(ud) == 1:                                             # single donor: within-section spatial-block CV + buffer
        xy_all = O[["x_um", "y_um"]].values.astype(float)
        for s in us:
            ms = secs == s
            idx = np.where(ms)[0]
            f = C.spatial_blocks(xy_all[ms], 500.0, 5, ("cv", block, s))
            for k in range(5):
                te = np.zeros(len(O), bool); te[idx[f == k]] = True
                trl = f != k
                drop = _buffer_drop(xy_all[idx[trl]], xy_all[idx[f == k]], buffer_um)
                keep = idx[trl][~drop]
                tr = np.zeros(len(O), bool); tr[keep] = True
                inner = f[np.isin(idx, keep)]
                flag = "spatial_block_cv" + (f"|single_donor|buffer{buffer_um:g}um" if (len(us) > 1 or buffer_um > 0) else "") + \
                       ("" if s in passing else "|section_fails_regQC")
                folds.append((te, tr, inner, flag))
        return folds
    pool = passing if passing else us
    for s in us:                                                 # per test section (v1.2 order), training excludes its donor
        te = secs == s
        trs = [t for t in pool if sec_donor[t] != sec_donor[s]]
        if not trs:
            trs = [t for t in us if sec_donor[t] != sec_donor[s]]
        tr = np.isin(secs, trs)
        tr_donors = list(dict.fromkeys(sec_donor[t] for t in trs))
        if len(tr_donors) >= 3:
            first = {d: next(t for t in trs if sec_donor[t] == d) for d in tr_donors}
            inner = np.array([first[sec_donor[t]] for t in secs[tr]], dtype=object)
        else:                                                    # 1-2 training donors: 3 spatial folds inside each training section
            inner = np.empty(tr.sum(), dtype=object)
            for t in trs:
                mt = secs[tr] == t
                inner[mt] = [f"{t}|{k}" for k in C.spatial_blocks(O.loc[tr].loc[mt][["x_um", "y_um"]].values, 500.0, 3, ("inner", block, t))]
        flag = ("leave_donor_out" if len(us) != len(ud) else "leave_section_out") + ("" if passing else "|trained_on_failing")
        folds.append((te, tr, np.asarray(inner), flag))
    # merge folds with an identical training set (e.g. QC-failing sections predicted from all passing sections; sections of one donor)
    merged = {}
    for te, tr, inner, flag in folds:
        k = tr.tobytes()
        if k in merged:
            merged[k] = (merged[k][0] | te, tr, inner, merged[k][3])
        else:
            merged[k] = (te.copy(), tr, inner, flag)
    return list(merged.values())

# --------------------------------------------------------------------------- ridge (eigen form; all alphas at once)
class EigRidge:
    def __init__(self, X, Y):
        """X: n x p (already centred/scaled), Y: n x F centred."""
        self.n, self.p = X.shape
        dt = np.float32 if max(self.n, self.p) > 6000 else np.float64
        from scipy.linalg import eigh
        if self.n <= self.p:
            K = (X @ X.T).astype(dt)
            lam, U = eigh(K, overwrite_a=True, check_finite=False, driver='evd')
            self.dual = True; self.lam = np.maximum(lam.astype(np.float64), 0); self.U = U
            self.Z = U.T.astype(np.float64) @ Y
            self.X = X
        else:
            Cm = (X.T @ X).astype(dt)
            lam, V = eigh(Cm, overwrite_a=True, check_finite=False, driver='evd')
            self.dual = False; self.lam = np.maximum(lam.astype(np.float64), 0); self.V = V
            self.Z = V.T.astype(np.float64) @ (X.T @ Y)

    def basis(self, Xte):
        return (Xte @ self.X.T) @ self.U if self.dual else Xte @ self.V

    def predict(self, B, a_abs):
        """B from basis(); a_abs: scalar or per-column array of absolute penalties. Returns n_te x F."""
        a_abs = np.atleast_1d(a_abs)
        if a_abs.size == 1:
            return B @ (self.Z / (self.lam[:, None] + a_abs[0]))
        out = np.empty((B.shape[0], self.Z.shape[1]))
        for a in np.unique(a_abs):
            j = np.where(a_abs == a)[0]
            out[:, j] = B @ (self.Z[:, j] / (self.lam[:, None] + a))
        return out

def standardise(Xtr, Xte):
    mu = Xtr.mean(0, dtype=np.float64); sd = Xtr.std(0, dtype=np.float64); sd[sd < 1e-8] = 1.0
    mu = mu.astype(np.float32); sd = sd.astype(np.float32)
    return ((Xtr - mu) / sd).astype(np.float32), ((Xte - mu) / sd).astype(np.float32)

def ridge_fold(Xtr, Ytr, Xte, inner):
    """Ridge with per-metabolite alpha chosen by grouped inner CV (pooled SSE). Returns (pred_te, alpha_rel).
    (canonical ridge_fold minus the unused LightGBM principal-component branch)"""
    n = len(Xtr)
    Xs, Xt = standardise(Xtr, Xte)
    groups = np.unique(inner)
    if len(groups) > 3:                                  # cap inner CV at 3 grouped folds (compute budget)
        gmap = {g: i % 3 for i, g in enumerate(groups)}
        inner = np.array([gmap[g] for g in inner]); groups = np.arange(3)
    sse = np.zeros((len(ALPHAS), Ytr.shape[1]))
    for g in groups:
        v = inner == g; t = ~v
        Xi = Xs[t]; mu = Xi.mean(0, dtype=np.float64).astype(np.float32)
        yi = Ytr[t]; ym = yi.mean(0)
        R = EigRidge(Xi - mu, yi - ym)
        B = R.basis(Xs[v] - mu)
        for ai, a in enumerate(ALPHAS):
            P = R.predict(B, a * t.sum()) + ym
            sse[ai] += ((Ytr[v] - P) ** 2).sum(0)
    best = ALPHAS[np.argmin(sse, 0)]
    ym = Ytr.mean(0)
    R = EigRidge(Xs, Ytr - ym)
    B = R.basis(Xt)
    pred = R.predict(B, best * n) + ym
    return pred, best

# --------------------------------------------------------------------------- unsupervised baselines
def set_scores(E, genes, sets):
    """Mean log CP10k over each gene set (genes absent from the matrix ignored). sets: list of iterables.
    Returns n x len(sets) (NaN where no gene present)."""
    gi = pd.Series(np.arange(len(genes)), index=genes)
    gi = gi[~gi.index.duplicated()]
    rows, cols, vals = [], [], []
    for k, s in enumerate(sets):
        idx = gi.reindex(list(s)).dropna().astype(int).values
        if len(idx):
            rows += list(idx); cols += [k] * len(idx); vals += [1.0 / len(idx)] * len(idx)
    W = sp.csr_matrix((vals, (rows, cols)), shape=(len(genes), len(sets)))
    out = np.asarray((E @ W).todense())
    empty = np.asarray(W.sum(0)).ravel() == 0
    out[:, empty] = np.nan
    return out

def random_sets(prod_idx, bins, universe_by_bin, n_sets, g):
    """n_sets random gene index sets matched gene-by-gene on mean-expression decile; excludes the set's own genes."""
    own = set(prod_idx)
    out = []
    for _ in range(n_sets):
        chosen = set()
        for gidx in prod_idx:
            cand = universe_by_bin[bins[gidx]]
            for _try in range(20):
                c = cand[g.integers(len(cand))]
                if c not in own and c not in chosen:
                    chosen.add(c); break
        out.append(sorted(chosen))
    return out

# --------------------------------------------------------------------------- evaluation (shared with tools)
def evaluate_section_maps(msr, ds, block, sec, O_sec, Ysec, Psec, feat_ids, method, extra=None):
    """Ysec, Psec: n_sec x F (measured, predicted). Returns DataFrame of section-level metrics.
    msr: callable returning the section's MSRSection (canonical: run_within.msr_for(ds, block, sec, O_sec))."""
    n = len(O_sec)
    sig = (Ysec > 0).mean(0)
    ok_cols = np.where(np.isfinite(Psec).all(0) & (np.nanstd(Psec, 0) > 0))[0]
    res = pd.DataFrame({"dataset": ds, "block": block, "section_id": sec, "feature_id": feat_ids, "method": method,
                        "n_spots": n, "signal_frac": sig, "reg_error_um": O_sec.reg_error_um.iloc[0],
                        "reg_pass": bool(O_sec.reg_pass.iloc[0])})
    for k in ["rho", "p_one", "p_two", "var_null", "prho", "pp_one", "pp_two", "pvar_null"]:
        res[k] = np.nan
    if len(ok_cols) and n >= 10:
        S = msr()
        st = S.stats(Psec[:, ok_cols], Ysec[:, ok_cols])
        for k, v in st.items():
            res.loc[ok_cols, k] = v
        res["n_domains"] = S.n_domains
    res["excluded"] = (res.n_spots < C.MIN_SPOTS) | (res.signal_frac < C.MIN_SIGNAL_FRAC)
    if extra is not None:
        for k, v in extra.items():
            res[k] = v
    return res
