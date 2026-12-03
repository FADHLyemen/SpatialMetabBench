"""evaluate(prediction_matrix, bundle): the benchmark-v2.0 within-tissue harness applied to one submitted prediction.

Per metabolite x section: Spearman rho and partial (beyond-anatomy) Spearman rho with a Moran-spectral-randomisation (MSR)
null of 1,000 surrogates of the predicted map; exclusions n_spots < 200 or measured signal in < 10% of spots.
Per metabolite: DerSimonian-Laird random-effects pooling of Fisher-z over sections (within variance = MSR null variance),
one-sided p, BH q within submission x dataset x metric x subset. Per dataset: median over metabolites (2,000-bootstrap CI),
fraction with q < 0.10, P1 = median pooled partial rho minus that of the best simple baseline (B-enzyme_producers or
B-random95 = 95th percentile over 100 expression-matched random gene sets, each pooled like a tool), paired-bootstrap CI;
P2 = fraction of metabolites with pooled partial rho > 0 at q < 0.10. POST-HOC (review-driven) additions: percentile of the
submission within its own 100 random-set values (mean u, bootstrap CI, KS vs uniform; post-hoc A1) and TOST equivalence of
the median pooled partial rho with B-random50 (median random set) and producer enzymes, margins 0.05 / 0.025, 90% CI from the
metabolite bootstrap (stats_v2). Subsets: primary (registration-QC-passing sections), all_sections, high_confidence
(primary, annotation level A or B).

v0.2.0 (POST-HOC, round-2 review; benchmark statistics v3): every table that reports n reports the true denominator
(TOST: ``n_paired_metabolites`` = metabolites with finite method and comparator; the former ``n_metabolites`` was the size of
the fixed metabolite universe and is kept, renamed, as ``n_metabolites_universe``), and every bootstrap reports attempted /
valid replicates. ``nonestimable_rule='worst_case'`` makes non-estimable bootstrap replicates count against the claim.
``sensitivity='grf'`` adds the variance-corrected (variogram-matched GRF) null of benchmark-v3.0-null as a sensitivity analysis.
"""
import os, json, time
import numpy as np, pandas as pd
from ._harness import common as C, within as W, pooling as PL, stats_v2 as SV
from . import stats_v3 as S3
from .bundle import load_bundle
from .predictions import read_predictions, to_feature_matrix

REFERENCE_METHODS = ["B-enzyme_producers", "B-random95", "B-random50", "B-anatomy", "ceiling_ridge", "ceiling_lgbm"]
SUBSETS = ["primary", "all_sections", "high_confidence"]
_BASE_CACHE = {}

def _fm(bundle):
    F = bundle.features
    return F[["block", "feature_id", "metabolite", "high_confidence", "level"]].assign(dataset=bundle.dataset_id)

def section_scores(Pf, bundle, name):
    """Section-level statistics of a feature-level prediction frame (canonical evaluate_tools.eval_within)."""
    ds = bundle.dataset_id
    res = []
    for block in bundle.blocks:
        Ob, Y, fids = bundle.target_matrix(block)
        Fb = bundle.features[bundle.features.block == block].reset_index(drop=True)
        for sec in dict.fromkeys(Ob.section_id):
            g = Pf[Pf.section_id == sec]
            if not len(g): continue
            m = (Ob.section_id == sec).values
            Os = Ob[m].reset_index(drop=True)
            P = g.set_index(g.obs_id.astype(str)).drop(columns=["section_id", "obs_id"]).reindex(Os.obs_id.astype(str).values)
            ev = [j for j, fid in enumerate(Fb.feature_id) if fid in P.columns]
            if not ev: continue
            Pm = P[[Fb.feature_id[j] for j in ev]].values.astype(float)
            okc = np.where(np.isfinite(Pm).all(0))[0]
            if not len(okc): continue
            cols = [ev[k] for k in okc]
            res.append(W.evaluate_section_maps(lambda s=sec: bundle.msr_section(s), ds, block, sec, Os, Y[m][:, cols], Pm[:, okc],
                                               Fb.feature_id.values[cols], name))
    if not res:
        raise ValueError("no feature of the prediction matrix could be evaluated (check ids and that every spot of a section is predicted)")
    S = pd.concat(res, ignore_index=True)
    return S.merge(_fm(bundle), on=["dataset", "block", "feature_id"], how="left")

def baseline_tables(bundle):
    """Canonical section rows of the reference methods, random-set MSR rows and the random-set cover (cached per bundle)."""
    key = bundle.path
    if key not in _BASE_CACHE:
        fm = _fm(bundle)
        SB = bundle.reference("canonical_section_baselines")
        SB = SB.assign(feature_id=SB.feature_id.astype(str)).merge(fm, on=["dataset", "block", "feature_id"], how="left")
        R = bundle.reference("canonical_random_msr")
        R = R.assign(feature_id=R.feature_id.astype(str)).merge(fm[["dataset", "block", "feature_id", "metabolite", "high_confidence", "level"]],
                                                                on=["dataset", "block", "feature_id"], how="left")
        R["excluded"] = (R.n_spots < C.MIN_SPOTS) | (R.signal_frac < C.MIN_SIGNAL_FRAC)
        have = SB[SB.method == "B-random95"][["dataset", "metabolite"]].drop_duplicates()
        PB = PL.pool_metabolites(SB, R, have)
        RP = PL.random_pooled(R)
        _BASE_CACHE[key] = dict(SB=SB, R=R, have=have, PB=PB, RP=RP)
    return _BASE_CACHE[key]

class EvaluationResult:
    def __init__(self, name, bundle, id_type, coverage, sections, metabolites, dataset, endpoints, percentiles, percentile_summary,
                 tost, reference, leaderboard, runtime_s, nonestimable_rule="conditional", sensitivity=None):
        self.name, self.bundle, self.id_type = name, bundle, id_type
        self.coverage, self.sections, self.metabolites = coverage, sections, metabolites
        self.dataset, self.endpoints = dataset, endpoints
        self.percentiles, self.percentile_summary, self.tost = percentiles, percentile_summary, tost
        self.reference, self.leaderboard, self.runtime_s = reference, leaderboard, runtime_s
        self.nonestimable_rule, self.sensitivity = nonestimable_rule, sensitivity or {}

    def summary(self):
        """Tidy headline table (one row per subset x statistic)."""
        rows = []
        for _, r in self.dataset.iterrows():
            rows.append(dict(subset=r.subset, statistic=r.metric, value=r.value, ci_low=r.get("ci_low"), ci_high=r.get("ci_high"), n=r.n,
                             n_boot_valid=r.get("n_boot_valid"), n_boot_attempted=r.get("n_boot_attempted"), detail=""))
        for _, r in self.endpoints.iterrows():
            rows.append(dict(subset=r.subset, statistic=r.metric, value=r.value, ci_low=r.get("ci_low"), ci_high=r.get("ci_high"), n=r.n,
                             n_boot_valid=r.get("n_boot_valid"), n_boot_attempted=r.get("n_boot_attempted"), detail=r.get("unit", "")))
        ps = self.percentile_summary
        if ps:
            rows.append(dict(subset="primary", statistic="random_set_percentile_mean_u", value=ps["mean_u"], ci_low=ps["mean_u_ci_low"],
                             ci_high=ps["mean_u_ci_high"], n=ps["n"], n_boot_valid=C.N_BOOT, n_boot_attempted=C.N_BOOT, detail=f"KS p={ps['ks_p']:.3g}; classification (CI and KS p<0.10): {ps['classification']}"))
        for _, r in self.tost.iterrows():
            rows.append(dict(subset="primary", statistic=f"TOST_vs_{r.comparator}_margin{r.margin:g}", value=r.delta_median, ci_low=r.ci90_low,
                             ci_high=r.ci90_high, n=r.n_paired_metabolites, n_boot_valid=r.n_valid, n_boot_attempted=r.n_attempted,
                             detail=f"{r.call} (90% CI; {r.rule} rule; conditional: {r.call_conditional}, worst case: {r.call_worst_case})"))
        G = self.sensitivity.get("grf")
        if G is not None:
            for _, r in G["endpoints"][G["endpoints"].null == "grf"].iterrows():
                rows.append(dict(subset="primary", statistic=f"GRF_sensitivity_{r.statistic}", value=r.estimate, ci_low=r.get("ci95_low"),
                                 ci_high=r.get("ci95_high"), n=r.n_paired_metabolites, n_boot_valid=r.get("n_valid"),
                                 n_boot_attempted=r.get("n_attempted"), detail="POST-HOC sensitivity, variance-corrected GRF null (95% CI)"))
        return pd.DataFrame(rows)

    def to_dir(self, out):
        from .report import write_report
        return write_report(self, out)

def _boot_counts(T):
    """Attempted / valid bootstrap replicates of the dataset-level CIs. metrics.boot_ci and boot_ci_paired_diff resample finite
    values only, so every replicate is estimable when n >= 1 (n = 0: no CI). Rows without a bootstrap (fractions, P2) get NA."""
    if not len(T): return T
    T = T.copy()
    boot = T.metric.str.startswith("median_") | T.metric.str.startswith("P1_")
    T["n_boot_attempted"] = np.where(boot, C.N_BOOT, np.nan)
    T["n_boot_valid"] = np.where(boot, np.where(T.n.fillna(0) > 0, C.N_BOOT, 0), np.nan)
    return T

def evaluate(prediction_matrix, bundle, name="submission", id_type="auto", tost_margins=(0.05, 0.025), verbose=False,
             nonestimable_rule="conditional", sensitivity=None, grf_cache_dir=None):
    """Evaluate a prediction matrix against a processed bundle with the benchmark-v2.0 harness.

    prediction_matrix: DataFrame or path (.tsv/.csv/.parquet) with columns section_id, obs_id and one column per entity
    (bundle feature ids, Human1 MAM ids or HMDB ids; see spatialmetabbench.predictions). Returns an EvaluationResult.
    nonestimable_rule: 'conditional' (benchmark-v2.0; non-estimable bootstrap replicates are dropped) or 'worst_case'
    (statistics v3: they count against the claim) for the headline TOST columns; both are always reported.
    sensitivity: None or 'grf' (variance-corrected variogram-matched GRF null, POST-HOC sensitivity; see sensitivity_grf).
    grf_cache_dir: directory to cache the GRF comparator maps (computed once per bundle)."""
    if sensitivity not in (None, "grf"):
        raise ValueError(f"sensitivity must be None or 'grf', got {sensitivity!r}")
    t0 = time.time()
    bundle = load_bundle(bundle)
    if name in REFERENCE_METHODS:
        raise ValueError(f"name {name!r} is reserved for a reference method")
    D = read_predictions(prediction_matrix) if isinstance(prediction_matrix, (str, os.PathLike)) else prediction_matrix
    Pf, id_type, cov = to_feature_matrix(D, bundle, id_type)
    log = (lambda *a: print(time.strftime("%H:%M:%S"), *a, flush=True)) if verbose else (lambda *a: None)
    log(f"{name}: id_type={id_type}, {Pf.shape[1] - 2} features, {Pf.section_id.nunique()} sections")
    S = section_scores(Pf, bundle, name)
    log("section rows", len(S))
    B = baseline_tables(bundle)
    Ps = PL.pool_metabolites(S)                                   # submission only (pooling is per method)
    P = pd.concat([Ps, B["PB"]], ignore_index=True)
    DSm = _boot_counts(PL.dataset_summaries(Ps))
    EP = PL.endpoints(P[(P.method == name) | P.method.isin(PL.SIMPLE + PL.RANDOM_POOLED)])
    EP = _boot_counts(EP[EP.method == name])
    # A1 percentile within the submission's own random-set distribution (primary)
    Wd = P[(P.subset == "primary") & (P.metric == "prho_pooled")].pivot_table(index="metabolite", columns="method", values="value")
    RP = B["RP"]; RP = RP[np.isfinite(RP.prho_pooled)]
    rlists = {k: g.prho_pooled.values for k, g in RP.groupby("metabolite")}
    U, ps = PL.a1_percentiles(Wd[name].dropna() if name in Wd else pd.Series(dtype=float), rlists)
    if ps:
        ps["classification"] = ("above chance" if (ps["mean_u_ci_low"] > 0.5 and ps["ks_p"] < 0.10) else
                                "below chance" if (ps["mean_u_ci_high"] < 0.5 and ps["ks_p"] < 0.10) else "consistent with chance")
    # TOST (stats_v2 metabolite bootstrap) on the fixed canonical metabolite universe
    uni = bundle.reference("tost_metabolite_universe").metabolite.tolist()
    cover = bundle.reference("random_cover")
    def cube_fn(S_):
        Sc = pd.concat([S_, B["SB"][B["SB"].method == "B-enzyme_producers"]], ignore_index=True)
        return SV.Cube(Sc, B["R"], bundle.dataset_id, "primary", "prho", cover, mets=uni)
    cube = cube_fn(S)
    TT, _ = S3.tost(cube, [name], tost_margins, rule=nonestimable_rule)
    sens = {}
    if sensitivity == "grf":
        from . import sensitivity_grf as SG
        log("GRF sensitivity (POST-HOC)")
        sens["grf"] = SG.grf_sensitivity(Pf, S, bundle, name, cube_fn, cache_dir=grf_cache_dir, verbose=verbose)
    # reference context and leaderboard
    if "REF" not in B:
        B["REF"] = PL.dataset_summaries(B["PB"][B["PB"].method.isin(REFERENCE_METHODS)])
    REF = B["REF"]
    lb = leaderboard(bundle, extra=dict(name=name, dataset=DSm, endpoints=EP, percentile=ps))
    log("done", f"{time.time() - t0:.0f}s")
    return EvaluationResult(name, bundle, id_type, cov, S, Ps, DSm, EP, U, ps, TT, REF, lb, time.time() - t0,
                            nonestimable_rule=nonestimable_rule, sensitivity=sens)

def leaderboard(bundle, extra=None, subset="primary"):
    """Canonical benchmark-v2.0 dataset-level results of the 7 tools and the reference methods (+ an optional submission)."""
    L = bundle.reference("canonical_scores_long")
    L = L[(L.dataset == bundle.dataset_id) & (L.test == "within_tissue") & (L.subset == subset) & (L.level == "dataset")]
    want = {"median_prho_pooled": "median_prho", "median_rho_pooled": "median_rho", "P1_median_prho_minus_best_simple": "P1",
            "P2_frac_beyond_anatomy_q10": "P2"}
    L = L[L.metric.isin(want)]
    rows = {}
    for _, r in L.iterrows():
        d = rows.setdefault(r.method, dict(method=r.method, kind=r.method_kind, source="canonical benchmark-v2.0"))
        k = want[r.metric]
        d[k] = r.value; d[k + "_ci_low"] = r.ci_low; d[k + "_ci_high"] = r.ci_high
        if k == "median_prho": d["n_metabolites"] = r.n
        if k == "P1": d["n_P1_paired"] = r.n
    A1 = bundle.reference("canonical_A1_percentile_summary")
    for _, r in A1.iterrows():
        if r.method in rows:
            rows[r.method]["mean_u"] = r.mean_u; rows[r.method]["mean_u_ci_low"] = r.mean_u_ci_low; rows[r.method]["mean_u_ci_high"] = r.mean_u_ci_high
    if extra:
        d = dict(method=extra["name"], kind="submission", source="this evaluation")
        Dm = extra["dataset"]; E = extra["endpoints"]
        for metric, k in want.items():
            src = Dm if metric.startswith("median") else E
            x = src[(src.subset == subset) & (src.metric == metric)]
            if len(x):
                d[k] = x.value.iloc[0]; d[k + "_ci_low"] = x.ci_low.iloc[0] if "ci_low" in x else np.nan
                d[k + "_ci_high"] = x.ci_high.iloc[0] if "ci_high" in x else np.nan
                if k == "median_prho": d["n_metabolites"] = x.n.iloc[0]
                if k == "P1": d["n_P1_paired"] = x.n.iloc[0]
        if extra.get("percentile"):
            for k in ["mean_u", "mean_u_ci_low", "mean_u_ci_high"]: d[k] = extra["percentile"][k]
        rows[d["method"] + " (submission)" if d["method"] in rows else d["method"]] = d
    out = pd.DataFrame(list(rows.values()))
    order = {"submission": 0, "tool": 1, "baseline": 2, "ceiling": 3}
    return out.assign(_o=out.kind.map(order)).sort_values(["_o", "method"]).drop(columns="_o").reset_index(drop=True)
