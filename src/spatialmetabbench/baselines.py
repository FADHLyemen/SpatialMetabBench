"""Baseline generators (benchmark-v2.0 definitions), each returning a feature-level prediction matrix that evaluate() accepts.

* producer_enzymes - B-enzyme_producers: mean log1p CP10k of the feature's producer genes (canonical run_within.set_scores).
* matched_random_sets - the 100 random gene sets per feature, matched gene-by-gene on block-level mean-expression decile
  (canonical run_within.random_sets with the canonical seeds); random_set_prediction(j) scores set j like producer_enzymes;
  random_set_section_stats() regenerates the per-set MSR statistics (canonical step7_random_msr.py) from which
  B-random95 / B-random50 are pooled.
* coordinates_only - POST-HOC baseline (baselines_v2): ridge on section-centred x, y, quadratic terms and 0.5-mm Gaussian
  RBFs, trained with the canonical v2.0 folds (leave-one-donor-out; single-donor blocks: 5-fold spatial blocks, 200-um buffer).
"""
import numpy as np, pandas as pd, scipy.sparse as sp
from ._harness import common as C, within as W
from .bundle import load_bundle

RBF_SIGMA_MM = 0.5
RBF_STEP_MM = 0.5

def _frame(Ob, fids, P):
    df = pd.DataFrame(P, columns=fids)
    df.insert(0, "obs_id", Ob.obs_id.values); df.insert(0, "section_id", Ob.section_id.values)
    return df

def _evaluable(Y, secs):
    ev = np.zeros(Y.shape[1], bool)
    for s in np.unique(secs):
        m = secs == s
        if m.sum() >= C.MIN_SPOTS:
            ev |= (Y[m] > 0).mean(0) >= C.MIN_SIGNAL_FRAC
    return ev

def producer_enzymes(bundle):
    b = load_bundle(bundle); out = []
    for block in b.blocks:
        Ob, Y, fids = b.target_matrix(block)
        Fb = b.features[b.features.block == block].reset_index(drop=True)
        E, genes = b.expression(block)
        P = W.set_scores(E, genes, [set(C.split_ids(x)) for x in Fb.producers])
        out.append(_frame(Ob, fids, P))
    return pd.concat(out, ignore_index=True)

def matched_random_sets(bundle):
    """Regenerate the canonical random gene sets. Returns DataFrame block, feature_id, set_j, genes ('|'-joined symbols)."""
    b = load_bundle(bundle); rows = []
    for block in b.blocks:
        Ob, Y, fids = b.target_matrix(block)
        Fb = b.features[b.features.block == block].reset_index(drop=True)
        E, genes = b.expression(block)
        ev = _evaluable(Y.astype(np.float64), Ob.section_id.values)
        gi = pd.Series(np.arange(len(genes)), index=genes); gi = gi[~gi.index.duplicated()]
        uni = gi.reindex(sorted(genes)).dropna().astype(int).values       # = sorted gene-set universe present in the data
        mean = np.asarray(E[:, uni].mean(0)).ravel()
        dec = pd.qcut(pd.Series(mean).rank(method="first"), 10, labels=False).values
        bins = {u: d for u, d in zip(uni, dec)}; by_bin = {d: uni[dec == d] for d in range(10)}
        for j, f in enumerate(Fb.feature_id):
            if not ev[j]: continue
            p = gi.reindex(C.split_ids(Fb.producers.iloc[j])).dropna().astype(int).values
            p = [x for x in p if x in bins]
            if len(p):
                for k, s_ in enumerate(W.random_sets(p, bins, by_bin, C.N_RANDOM_SETS, C.rng("random", b.dataset_id, block, f))):
                    rows.append(dict(block=block, feature_id=str(f), set_j=k, genes="|".join(genes[i] for i in s_)))
    return pd.DataFrame(rows)

def random_set_prediction(bundle, set_j=0, sets=None):
    """Feature-level prediction of random set j (mean log1p CP10k of its genes) for every feature with random sets."""
    b = load_bundle(bundle)
    sets = matched_random_sets(b) if sets is None else sets
    sj = sets[sets.set_j == set_j]
    out = []
    for block in b.blocks:
        Ob, Y, fids = b.target_matrix(block)
        E, genes = b.expression(block)
        s = sj[sj.block == block]
        P = W.set_scores(E, genes, [set(g.split("|")) for g in s.genes])
        out.append(_frame(Ob, s.feature_id.values, P))
    return pd.concat(out, ignore_index=True)

def random_set_section_stats(bundle, features=None, sections=None, sets=None):
    """Per-set section MSR statistics of the random sets (canonical step7_random_msr.run), optionally restricted."""
    b = load_bundle(bundle)
    sets = matched_random_sets(b) if sets is None else sets
    rows = []
    for block in b.blocks:
        Ob, Y, fids = b.target_matrix(block)
        Y = Y.astype(np.float64)
        E, genes = b.expression(block)
        gi = pd.Series(np.arange(len(genes)), index=genes)
        fid = list(fids); secs = Ob.section_id.values
        sb = sets[sets.block == block]
        lists = {f: [sorted(gi[x] for x in s.split("|") if x) for s in g.sort_values("set_j").genes] for f, g in sb.groupby("feature_id", sort=False)}
        for s in dict.fromkeys(secs):
            if sections is not None and s not in sections: continue
            m = secs == s
            Os = Ob[m].reset_index(drop=True)
            if len(Os) < C.MIN_SPOTS: continue
            MS = b.msr_section(s)
            Es = E[m]; Ys = Y[m]
            for f, lst in lists.items():
                if features is not None and f not in features: continue
                j = fid.index(f)
                y = Ys[:, j]
                if (y > 0).mean() < C.MIN_SIGNAL_FRAC or np.std(y) == 0:
                    continue
                Wm = sp.csr_matrix((np.concatenate([[1.0 / len(q)] * len(q) for q in lst]),
                                    (np.concatenate(lst), np.repeat(np.arange(len(lst)), [len(q) for q in lst]))),
                                   shape=(Es.shape[1], len(lst)))
                P = np.asarray((Es @ Wm).todense())
                okc = np.where(P.std(0) > 0)[0]
                if not len(okc): continue
                st = MS.stats(P[:, okc], np.repeat(y[:, None], len(okc), 1))
                rows.append(pd.DataFrame({"dataset": b.dataset_id, "block": block, "section_id": s, "feature_id": str(f),
                                          "set_j": okc, "n_spots": len(Os), "signal_frac": (y > 0).mean(),
                                          "reg_pass": bool(Os.reg_pass.iloc[0]),
                                          **{k: st[k] for k in ["rho", "var_null", "prho", "pp_one", "pvar_null"]}}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()

def coord_basis(Ob):
    """Section-centred coordinates (mm), quadratic terms and Gaussian RBFs on a 0.5-mm grid (canonical bl_score.coord_basis)."""
    xy = Ob[["x_um", "y_um"]].values.astype(float) / 1000.0
    c = np.zeros_like(xy)
    for s in Ob.section_id.unique():
        m = (Ob.section_id == s).values
        c[m] = xy[m] - np.median(xy[m], 0)
    lo, hi = c.min(0), c.max(0)
    gx = np.arange(lo[0], hi[0] + RBF_STEP_MM, RBF_STEP_MM); gy = np.arange(lo[1], hi[1] + RBF_STEP_MM, RBF_STEP_MM)
    G = np.array([(a, b) for a in gx for b in gy])
    d2 = ((c[:, None, :] - G[None, :, :]) ** 2).sum(2)
    R = np.exp(-d2 / (2 * RBF_SIGMA_MM ** 2))
    R = R[:, R.max(0) >= 1e-3]
    X = np.column_stack([c[:, 0], c[:, 1], c[:, 0] ** 2, c[:, 0] * c[:, 1], c[:, 1] ** 2, R])
    return X.astype(np.float32)

def coordinates_only(bundle, buffer_um=W.BUFFER_UM):
    """Supervised coordinates-only ridge with the canonical v2.0 folds (needs the measured targets for training)."""
    b = load_bundle(bundle); out = []
    for block in b.blocks:
        Ob, Y, fids = b.target_matrix(block)
        Y = Y.astype(np.float64)
        ev = _evaluable(Y, Ob.section_id.values)
        folds = W.make_folds(Ob, block, buffer_um)
        evc = np.where(ev)[0]
        X = coord_basis(Ob)
        P = np.full(Y.shape, np.nan)
        for te, tr, inner, flag in folds:
            pr, best = W.ridge_fold(X[tr], Y[tr][:, evc], X[te], inner)
            P[np.ix_(te, evc)] = pr
        out.append(_frame(Ob, fids, P))
    return pd.concat(out, ignore_index=True)

def folds_table(bundle, buffer_um=W.BUFFER_UM):
    """The canonical v2.0 cross-validation folds of each block (for supervised submissions)."""
    b = load_bundle(bundle); rows = []
    for block in b.blocks:
        Ob = b.obs[b.obs.block == block].reset_index(drop=True)
        for fi, (te, tr, inner, flag) in enumerate(W.make_folds(Ob, block, buffer_um)):
            rows.append(dict(block=block, fold=fi, flag=flag, n_test=int(te.sum()), n_train=int(tr.sum()),
                             test_sections="|".join(dict.fromkeys(Ob.section_id.values[te])),
                             train_sections="|".join(dict.fromkeys(Ob.section_id.values[tr])),
                             test_donors="|".join(dict.fromkeys(Ob.donor.values[te])), train_donors="|".join(dict.fromkeys(Ob.donor.values[tr]))))
    return pd.DataFrame(rows)
