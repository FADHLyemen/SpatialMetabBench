"""Benchmark metrics (plan v0.2 sec 4-6). Pure functions, validated on synthetic data in tests/test_metrics.py.

Within-tissue (sec 4.1-4.2): Spearman rho per metabolite x section = Pearson correlation of average ranks.
Null = Moran spectral randomisation (MSR), 'singleton' sign randomisation: the centred rank map x of the PREDICTION
is expanded in the eigenvectors V of the doubly-centred spatial weight matrix (kNN k=6, symmetric, binary; basis
restricted to the orthogonal complement of the constant vector), x = V c; a surrogate is V (c * s) with s a vector
of independent random signs. Surrogates have exactly the Moran spectrum (and variance) of x. For each surrogate the
statistic is the Pearson correlation with the centred measured rank map y; because the surrogate norm is preserved,
r*_b = sum_k c_k d_k s_bk / (|c||d|) with d = V'y, computed without forming the surrogates. One sign matrix (1,000 x
(n-1)) per section is shared by all methods (paired null).
Beyond anatomy (sec 4.2): partial Spearman = Pearson correlation of rank maps after regressing domain indicators
(one-hot incl. intercept) out of both. Its null uses MSR surrogates of the residualised prediction, residualised again.
The within-section sampling variance used for random-effects pooling is the variance of the MSR null distribution
(this accounts for spatial autocorrelation; for |r| -> 0 it equals the Fisher-z variance).
"""
import numpy as np, pandas as pd
from scipy import stats
from scipy.spatial import cKDTree
from scipy.linalg import eigh

# ------------------------------------------------------------------------------ basic helpers
def ranks(X):
    X = np.asarray(X, float)
    if X.ndim == 1:
        return stats.rankdata(X)
    return np.column_stack([stats.rankdata(X[:, j]) for j in range(X.shape[1])])

def centre(X):
    X = np.asarray(X, float)
    return X - X.mean(0)

def corr_cols(A, B):
    """Pearson correlation of matching columns of A and B (n x m each, or B n,)."""
    A = centre(A); B = centre(B)
    if B.ndim == 1:
        B = np.repeat(B[:, None], A.shape[1], 1)
    na = np.sqrt((A * A).sum(0)); nb = np.sqrt((B * B).sum(0))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = (A * B).sum(0) / (na * nb)
    r[(na < 1e-12) | (nb < 1e-12)] = np.nan
    return r

def spearman_cols(A, B):
    return corr_cols(ranks(A), ranks(B) if np.ndim(B) > 1 else ranks(B))

def onehot(labels):
    c = pd.Categorical(np.asarray(labels, dtype=str))
    D = np.zeros((len(c), len(c.categories)))
    D[np.arange(len(c)), c.codes] = 1.0
    return D

def orth_design(labels):
    """Orthonormal basis of span(intercept, domain one-hot)."""
    D = np.column_stack([np.ones(len(labels)), onehot(labels)])
    Q, R = np.linalg.qr(D)
    keep = np.abs(np.diag(R)) > 1e-8 * np.abs(R).max()
    return Q[:, keep]

def residualise(X, Dq):
    X = np.asarray(X, float)
    return X - Dq @ (Dq.T @ X)

# ------------------------------------------------------------------------------ MSR
def knn_weights(xy, k=6):
    xy = np.asarray(xy, float)
    n = len(xy)
    k = min(k, n - 1)
    _, idx = cKDTree(xy).query(xy, k + 1)
    W = np.zeros((n, n))
    rows = np.repeat(np.arange(n), k)
    W[rows, idx[:, 1:].ravel()] = 1.0
    W = np.maximum(W, W.T)
    return W

def moran_basis(xy, k=6):
    """Eigen-decomposition of the doubly-centred kNN weight matrix restricted to 1-perp.
    Returns V (n x n-1, orthonormal, V'1 = 0) and eigenvalues (descending)."""
    W = knn_weights(xy, k)
    n = W.shape[0]
    u = np.ones(n) / np.sqrt(n)
    e1 = np.zeros(n); e1[0] = 1.0
    v = u - e1; v /= np.linalg.norm(v)
    # H = I - 2 v v' (Householder; H e1 = u); Q = H[:, 1:] spans 1-perp
    Wv = W @ v
    HWH = W - 2 * np.outer(v, Wv) - 2 * np.outer(Wv, v) + 4 * (v @ Wv) * np.outer(v, v)
    A = HWH[1:, 1:]
    lam, E = eigh(A)
    o = np.argsort(lam)[::-1]
    lam, E = lam[o], E[:, o]
    # V = H[:,1:] @ E = E_padded - 2 v (v[1:] @ E)
    Ep = np.vstack([np.zeros((1, E.shape[1])), E])
    V = Ep - 2 * np.outer(v, v[1:] @ E)
    return V, lam

def moran_I(x, W):
    x = centre(x)
    return len(x) / W.sum() * (x @ W @ x) / (x @ x)

class MSRSection:
    """MSR null machinery for one section (fixed coordinates and domain labels)."""

    def __init__(self, xy, domains, n_surr=1000, seed=None, k=6):
        self.n = len(xy)
        self.V, self.lam = moran_basis(xy, k)
        g = np.random.default_rng(seed)
        self.S = (g.integers(0, 2, size=(n_surr, self.V.shape[1])) * 2 - 1).astype(np.float64)
        self.Dq = orth_design(domains)
        self.DqV = self.Dq.T @ self.V
        self.n_domains = len(np.unique(np.asarray(domains, dtype=str)))

    def surrogates(self, x, n=None):
        """Explicit surrogates of map x (for testing): mean(x) + V (c * s)."""
        xc = centre(x); c = self.V.T @ xc
        S = self.S if n is None else self.S[:n]
        return x.mean() + (S * c) @ self.V.T

    def stats(self, P, Y):
        """P, Y: n x m (predicted, measured; matched columns). Returns dict of arrays (length m):
        rho, p_one (H1: rho>0), p_two, var_null, prho, pp_one, pp_two, pvar_null."""
        P = np.asarray(P, float); Y = np.asarray(Y, float)
        if P.ndim == 1: P = P[:, None]
        if Y.ndim == 1: Y = Y[:, None]
        m = P.shape[1]
        rx = centre(ranks(P)); ry = centre(ranks(Y))
        out = {k: np.full(m, np.nan) for k in ["rho", "p_one", "p_two", "var_null", "prho", "pp_one", "pp_two", "pvar_null"]}
        nx = np.sqrt((rx ** 2).sum(0)); ny = np.sqrt((ry ** 2).sum(0))
        ok = (nx > 1e-9) & (ny > 1e-9)
        if not ok.any():
            return out
        c = self.V.T @ rx[:, ok]; d = self.V.T @ ry[:, ok]
        r = (rx[:, ok] * ry[:, ok]).sum(0) / (nx[ok] * ny[ok])
        null = self.S @ (c * d) / (nx[ok] * ny[ok])
        B = null.shape[0]
        out["rho"][ok] = r
        out["p_one"][ok] = (1 + (null >= r - 1e-12).sum(0)) / (B + 1)
        out["p_two"][ok] = (1 + (np.abs(null) >= np.abs(r) - 1e-12).sum(0)) / (B + 1)
        out["var_null"][ok] = null.var(0)
        # partial (beyond anatomy)
        xr = residualise(rx[:, ok], self.Dq); yr = residualise(ry[:, ok], self.Dq)
        nxr = np.sqrt((xr ** 2).sum(0)); nyr = np.sqrt((yr ** 2).sum(0))
        okp = (nxr > 1e-6 * np.maximum(nx[ok], 1)) & (nyr > 1e-6 * np.maximum(ny[ok], 1))
        idx_ok = np.where(ok)[0]
        if okp.any():
            cr = self.V.T @ xr[:, okp]; dr = self.V.T @ yr[:, okp]
            rp = (xr[:, okp] * yr[:, okp]).sum(0) / (nxr[okp] * nyr[okp])
            num = self.S @ (cr * dr)                         # z'yr for each surrogate
            z2 = (cr ** 2).sum(0)                              # |z|^2 (norm preserved)
            nullp = np.empty_like(num)
            for j in range(cr.shape[1]):
                Pz = (self.DqV * cr[:, j]) @ self.S.T          # q x B
                mz = np.sqrt(np.maximum(z2[j] - (Pz ** 2).sum(0), 1e-300))
                nullp[:, j] = num[:, j] / (mz * nyr[okp][j])
            ii = idx_ok[okp]
            out["prho"][ii] = rp
            out["pp_one"][ii] = (1 + (nullp >= rp - 1e-12).sum(0)) / (B + 1)
            out["pp_two"][ii] = (1 + (np.abs(nullp) >= np.abs(rp) - 1e-12).sum(0)) / (B + 1)
            out["pvar_null"][ii] = nullp.var(0)
        return out

def partial_spearman(P, Y, domains):
    """Partial Spearman without null (used for B-random sets)."""
    Dq = orth_design(domains)
    rx = residualise(centre(ranks(P)), Dq)
    ry = residualise(centre(ranks(Y)), Dq)
    return corr_cols(rx, ry)

# ------------------------------------------------------------------------------ pooling, multiplicity, bootstrap
def fisher_z(r):
    return np.arctanh(np.clip(np.asarray(r, float), -0.999999, 0.999999))

def re_meta(z, v):
    """DerSimonian-Laird random-effects pooled estimate. z: effects, v: within variances.
    Returns dict(est, se, tau2, k, ci_low, ci_high, p_two, p_one) on the input (Fisher-z) scale."""
    z = np.asarray(z, float); v = np.asarray(v, float)
    m = np.isfinite(z) & np.isfinite(v) & (v > 0)
    z, v = z[m], v[m]
    k = len(z)
    if k == 0:
        return dict(est=np.nan, se=np.nan, tau2=np.nan, k=0, ci_low=np.nan, ci_high=np.nan, p_two=np.nan, p_one=np.nan)
    w = 1 / v
    zbar = (w * z).sum() / w.sum()
    if k > 1:
        Q = (w * (z - zbar) ** 2).sum()
        C = w.sum() - (w ** 2).sum() / w.sum()
        tau2 = max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0
    else:
        tau2 = 0.0
    ws = 1 / (v + tau2)
    est = (ws * z).sum() / ws.sum()
    se = np.sqrt(1 / ws.sum())
    zz = est / se
    return dict(est=est, se=se, tau2=tau2, k=k, ci_low=est - 1.959964 * se, ci_high=est + 1.959964 * se,
                p_two=2 * stats.norm.sf(abs(zz)), p_one=stats.norm.sf(zz))

def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    m = np.isfinite(p)
    if not m.any():
        return q
    pv = p[m]
    o = np.argsort(pv)
    n = len(pv)
    adj = pv[o] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(adj, 1)
    q[m] = out
    return q

def boot_ci(x, fun=np.median, n_boot=2000, seed=None, alpha=0.05):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan, np.nan, np.nan
    g = np.random.default_rng(seed)
    idx = g.integers(0, len(x), size=(n_boot, len(x)))
    b = np.apply_along_axis(fun, 1, x[idx])
    return fun(x), np.quantile(b, alpha / 2), np.quantile(b, 1 - alpha / 2)

def boot_ci_paired_diff(a, b, fun=np.median, n_boot=2000, seed=None):
    """CI of fun(a) - fun(b) resampling items jointly (paired)."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    a, b = a[m], b[m]
    if len(a) == 0:
        return np.nan, np.nan, np.nan, 0
    g = np.random.default_rng(seed)
    idx = g.integers(0, len(a), size=(n_boot, len(a)))
    d = np.array([fun(a[i]) - fun(b[i]) for i in idx])
    return fun(a) - fun(b), np.quantile(d, 0.025), np.quantile(d, 0.975), len(a)

# ------------------------------------------------------------------------------ unit-level agreement
def sign_agreement(pred, meas, seed=None, n_boot=2000):
    """Proportion of items with sign(pred) == sign(meas) (zeros excluded), bootstrap CI, exact binomial p (H1 > 0.5)."""
    pred = np.asarray(pred, float); meas = np.asarray(meas, float)
    m = np.isfinite(pred) & np.isfinite(meas) & (pred != 0) & (meas != 0)
    agree = (np.sign(pred[m]) == np.sign(meas[m])).astype(float)
    n = len(agree)
    if n == 0:
        return dict(value=np.nan, ci_low=np.nan, ci_high=np.nan, p=np.nan, n=0)
    est, lo, hi = boot_ci(agree, np.mean, n_boot, seed)
    p = stats.binomtest(int(agree.sum()), n, 0.5, alternative="greater").pvalue
    return dict(value=est, ci_low=lo, ci_high=hi, p=p, n=n)

def rank_agreement(pred, meas, seed=None, n_boot=2000):
    """Spearman across items with bootstrap CI and one-sided p (H1 rho > 0, t approximation)."""
    pred = np.asarray(pred, float); meas = np.asarray(meas, float)
    m = np.isfinite(pred) & np.isfinite(meas)
    n = int(m.sum())
    if n < 4:
        return dict(value=np.nan, ci_low=np.nan, ci_high=np.nan, p=np.nan, n=n)
    a, b = pred[m], meas[m]
    r = stats.spearmanr(a, b).statistic
    g = np.random.default_rng(seed)
    bs = []
    for _ in range(n_boot):
        i = g.integers(0, n, n)
        if np.ptp(a[i]) > 0 and np.ptp(b[i]) > 0:
            bs.append(stats.spearmanr(a[i], b[i]).statistic)
    p = stats.spearmanr(a, b, alternative="greater").pvalue
    return dict(value=r, ci_low=np.nanquantile(bs, 0.025) if bs else np.nan, ci_high=np.nanquantile(bs, 0.975) if bs else np.nan, p=p, n=n)

def kendall_order(pred_by_region, meas_by_region):
    """Kendall tau-b between predicted and measured region means (dict-like region -> value, common regions)."""
    regs = [r for r in pred_by_region.index if r in meas_by_region.index and np.isfinite(pred_by_region[r]) and np.isfinite(meas_by_region[r])]
    if len(regs) < 3:
        return np.nan, len(regs)
    t = stats.kendalltau(pred_by_region[regs].values, meas_by_region[regs].values).statistic
    return t, len(regs)

def group_effects(values, groups, reference):
    """Per-metabolite OLS of values (units x metabolites) on group dummies vs reference.
    Returns DataFrame (group x metabolite) of coefficients (= group mean - reference mean, units as observations)."""
    V = pd.DataFrame(values)
    g = pd.Series(np.asarray(groups), index=V.index)
    ref = V[g == reference].mean(0)
    out = {}
    for grp in sorted(set(g) - {reference}):
        out[grp] = V[g == grp].mean(0) - ref
    return pd.DataFrame(out).T
