"""Export the SpatialMetabBench example bundle (desi_visium_godfrey2025) from the canonical benchmark-v2.0 pipeline.

Runs INSIDE the canonical project (needs its data/ and results/ trees and the canonical harness modules in
code/benchmark, imported read-only). Not runnable by external users; kept as the provenance record of the bundle.
Environment: canonical smb-py env, MKL_NUM_THREADS=OMP_NUM_THREADS=1 (= canonical bm_tools / step7_random_msr),
PYTHONDONTWRITEBYTECODE=1 (nothing is written into the canonical tree).
Usage: python export_bundle.py <smb_root> <out_bundle_dir>
"""
import os, sys, json, glob, shutil, hashlib, time
assert os.environ.get("MKL_NUM_THREADS") == "1" and os.environ.get("OMP_NUM_THREADS") == "1", "set MKL/OMP threads to 1"
ROOT, OUT = sys.argv[1], sys.argv[2]
os.environ["SMB_ROOT"] = ROOT
sys.path.insert(0, f"{ROOT}/code/benchmark"); sys.path.insert(0, f"{ROOT}/code/stats_v2")
import numpy as np, pandas as pd, scipy.sparse as sp
import bm_common as C, bm_metrics as M, run_within as RW, evaluate_tools as ET

DS = "desi_visium_godfrey2025"
TOOLS = ET.TOOLS
t00 = time.time()
def log(*a): print(time.strftime("%H:%M:%S"), f"[{time.time()-t00:6.0f}s]", *a, flush=True)
def mk(p): os.makedirs(os.path.join(OUT, p), exist_ok=True); return os.path.join(OUT, p)
def wpq(df, rel): df.to_parquet(os.path.join(OUT, rel), index=False)

assert not os.path.exists(OUT) or not os.listdir(OUT), f"{OUT} must be empty (never overwrite)"
for d in ["targets", "expression", "msr", "reference", "reference_maps", "example_predictions", "example_raw"]: mk(d)

# ------------------------------------------------------------------ obs / features / targets
T, O, F = RW.load_targets(DS)
O = RW.attach_donors(DS, O)
F = F.copy()
F["metabolite"] = np.where(F.msi_matrix.astype(str).ne(""), F.msi_matrix.astype(str), F.block.astype(str)) + "|" + F.feature_id.astype(str)
wpq(O, "obs.parquet"); wpq(F, "features.parquet")
blocks = list(dict.fromkeys(O.block))
log("obs", O.shape, "features", F.shape, "blocks", blocks, O.groupby("section_id").size().to_dict())
species = {}
expr_info = {}
for block in blocks:
    Ob = O[O.block == block].reset_index(drop=True)
    Fb = F[F.block == block].reset_index(drop=True)
    Y = (T[T.block == block].pivot_table(index="obs_id", columns="feature_id", values="value", aggfunc="first")
           .reindex(index=Ob.obs_id.values, columns=Fb.feature_id.values))
    Yw = pd.DataFrame(Y.values.astype(np.float32), columns=Fb.feature_id.values)
    Yw.insert(0, "obs_id", Ob.obs_id.values); Yw.insert(0, "section_id", Ob.section_id.values)
    wpq(Yw, f"targets/{block}.parquet")
    # expression restricted to the producer/consumer gene universe (first occurrence of each symbol, canonical order)
    E, genes = RW.load_expression(DS, Ob)
    sp_ = Ob.species.iloc[0]; species[block] = sp_
    gs = C.GeneSets(sp_)
    gi = pd.Series(np.arange(len(genes)), index=genes); gi = gi[~gi.index.duplicated()]
    keep = np.sort(gi.reindex(sorted(gs.universe)).dropna().astype(int).values)
    Eu = sp.csr_matrix(E[:, keep], dtype=np.float32)
    sp.save_npz(os.path.join(OUT, f"expression/{block}.npz"), Eu, compressed=True)
    pd.DataFrame({"gene": genes[keep]}).to_csv(os.path.join(OUT, f"expression/{block}.genes.tsv"), sep="\t", index=False)
    expr_info[block] = dict(n_spots=int(E.shape[0]), n_genes_all=int(E.shape[1]), n_genes_universe=int(len(keep)), nnz=int(Eu.nnz))
    # random gene sets (identical to run_within.random_baseline / step7_random_msr), stored as gene symbols
    Yv = Y.values.astype(np.float64); secs = Ob.section_id.values
    ev = np.zeros(len(Fb), bool)
    for s in np.unique(secs):
        m = secs == s
        if m.sum() >= C.MIN_SPOTS: ev |= (Yv[m] > 0).mean(0) >= C.MIN_SIGNAL_FRAC
    uni = gi.reindex(sorted(gs.universe)).dropna().astype(int).values
    mean = np.asarray(E[:, uni].mean(0)).ravel()
    dec = pd.qcut(pd.Series(mean).rank(method="first"), 10, labels=False).values
    bins = {u: d for u, d in zip(uni, dec)}; by_bin = {d: uni[dec == d] for d in range(10)}
    rows = []
    for j, f in enumerate(Fb.feature_id):
        if not ev[j]: continue
        p = gi.reindex(C.split_ids(Fb.producers.iloc[j])).dropna().astype(int).values
        p = [x for x in p if x in bins]
        if len(p):
            for k, s_ in enumerate(RW.random_sets(p, bins, by_bin, C.N_RANDOM_SETS, C.rng("random", DS, block, f))):
                rows.append(dict(block=block, feature_id=str(f), set_j=k, genes="|".join(genes[i] for i in s_)))
    wpq(pd.DataFrame(rows), f"reference/random_sets_{block}.parquet")
    log(block, "targets", Yw.shape, "expression", expr_info[block], "random-set features", len({r['feature_id'] for r in rows}))

# ------------------------------------------------------------------ MSR eigenbasis: degenerate eigenspaces (canonical vectors) + spectrum
deg, lam_all, deg_info = {}, {}, []
for sec, Os in O.groupby("section_id", sort=False):
    V, lam = M.moran_basis(Os[["x_um", "y_um"]].values, 6)
    gaps = -np.diff(lam)
    inc = np.zeros(len(lam), bool); inc[:-1] |= gaps < 1e-8; inc[1:] |= gaps < 1e-8
    pos = np.where(inc)[0]
    deg[f"{sec}__pos"] = pos; deg[f"{sec}__vec"] = V[:, pos].copy(); lam_all[sec] = lam
    deg_info.append(dict(section_id=sec, n=len(Os), n_degenerate=len(pos), eigenvalues=sorted(set(np.round(lam[pos], 8).tolist()))))
np.savez_compressed(os.path.join(OUT, "msr/degenerate_eigvecs.npz"), **deg)
np.savez_compressed(os.path.join(OUT, "msr/eigenvalues.npz"), **lam_all)
log("degenerate eigenspaces", deg_info)

# ------------------------------------------------------------------ canonical reference tables (read-only copies, filtered to DS)
BM = f"{ROOT}/results/benchmark"
SB = pd.read_parquet(f"{BM}/scores/within_tissue/{DS}.baselines_lgbm_ridge.section.parquet"); wpq(SB, "reference/canonical_section_baselines.parquet")
ST = pd.concat([pd.read_parquet(f"{BM}/scores/within_tissue/tools/{t}.section.parquet") for t in TOOLS], ignore_index=True)
ST = ST[ST.dataset == DS]; wpq(ST, "reference/canonical_section_tools.parquet")
RM = pd.read_parquet(f"{BM}/step7/random_msr/{DS}.parquet"); wpq(RM, "reference/canonical_random_msr.parquet")
RP = pd.read_parquet(f"{BM}/step7/random_sets_pooled_prho.parquet"); wpq(RP[RP.dataset == DS], "reference/canonical_random_sets_pooled_prho.parquet")
SL = pd.read_parquet(f"{BM}/scores_long.parquet"); wpq(SL[SL.dataset.isin([DS, "pooled_primary"])], "reference/canonical_scores_long.parquet")
shutil.copy(f"{BM}/scores/within_tissue/folds/{DS}.folds.tsv", os.path.join(OUT, "reference/canonical_folds.tsv"))
B2 = pd.read_parquet(f"{ROOT}/results/baselines_v2/section/{DS}.section.parquet"); wpq(B2, "reference/canonical_baselines_v2_section.parquet")
for name, src in [("canonical_baselines_v2_pooled_metabolite.tsv", "results/baselines_v2/pooled_metabolite.tsv"),
                  ("canonical_baselines_v2_dataset_summary.tsv", "results/baselines_v2/dataset_summary.tsv"),
                  ("canonical_A1_percentile_summary.tsv", "results/posthoc/A1_percentile_summary.tsv"),
                  ("canonical_A1_percentiles_long.tsv", "results/posthoc/A1_percentiles_long.tsv"),
                  ("canonical_tost_equivalence.tsv", "results/stats_v2/tost_equivalence.tsv"),
                  ("canonical_robustness_bootstrap.tsv", "results/stats_v2/robustness_bootstrap.tsv")]:
    X = pd.read_csv(f"{ROOT}/{src}", sep="\t")
    X = X[X.dataset.astype(str).isin([DS])] if "dataset" in X else X
    X.to_csv(os.path.join(OUT, "reference", name), sep="\t", index=False)
# metabolite universe of the stats_v2 TOST cube (sorted union over all canonical methods, primary subset, prho)
import sv_common as SV
FM = SV.feature_meta(); S_all = SV.load_sections(FM); R_all = SV.load_random(FM); cover = SV.random_cover(S_all)
cube = SV.Cube(S_all, R_all, DS, "primary", "prho", cover)
pd.DataFrame({"metabolite": cube.mets}).to_csv(os.path.join(OUT, "reference/tost_metabolite_universe.tsv"), sep="\t", index=False)
cover[cover.dataset == DS].to_csv(os.path.join(OUT, "reference/random_cover.tsv"), sep="\t", index=False)
log("cube metabolites", len(cube.mets), "sections", cube.sections)
del S_all, R_all

# ------------------------------------------------------------------ reference maps for the tool adapters
MI = C.MI
h = pd.read_csv(f"{MI}/human1_metabolites.tsv", sep="\t")
h[["human1_met_id", "hmdb", "kegg"]].to_csv(os.path.join(OUT, "reference_maps/human1_metabolite_xrefs.tsv"), sep="\t", index=False)
tu = ET.tool_universe()
tu[tu.entity_type == "metabolite"][["tool", "model_or_db", "tool_entity_id", "mapped_human1_met_ids"]].to_csv(
    os.path.join(OUT, "reference_maps/tool_metabolite_entities.tsv"), sep="\t", index=False)
mx = ET.metaflux_exchange_map()
pd.DataFrame([(k, "|".join(sorted(v))) for k, v in sorted(mx.items())], columns=["hmr_id", "human1_met_id"]).to_csv(
    os.path.join(OUT, "reference_maps/metaflux_exchange_map.tsv"), sep="\t", index=False)
gs1 = ET.human1_genesets()
pd.DataFrame({"human1_met_id": gs1.index, "producer_rxn_list": ["|".join(map(str, x)) for x in gs1.producer_rxn_list]}).to_csv(
    os.path.join(OUT, "reference_maps/human1_producer_reactions.tsv"), sep="\t", index=False)
sc_path = ET.unit_files("sccellfie", "full", DS, "LC_170")
import anndata as ad
rx_ids = list(ad.read_h5ad(sc_path, backed="r").var_names.astype(str))
er, n1, n2 = ET.sccellfie_rxn_map(rx_ids)
pd.DataFrame([(k, "|".join(sorted(v))) for k, v in sorted(er.items())], columns=["sccellfie_rxn_id", "human1_rxn_ids"]).to_csv(
    os.path.join(OUT, "reference_maps/sccellfie_reaction_map.tsv"), sep="\t", index=False)
log("reference maps written; scCellFie reactions", len(rx_ids), "mapped", n1, n2, "metaflux exchange", len(mx))

# ------------------------------------------------------------------ canonical tool predictions at feature level + validation
RW._MSR_CACHE.clear()
validation = []
cmp_cols = ["n_spots", "signal_frac", "rho", "p_one", "p_two", "var_null", "prho", "pp_one", "pp_two", "pvar_null", "excluded"]
raw_copy = {"mebocost": None, "gaze": ["LC_170"], "metaflux": ["LC_170"]}
for tool in TOOLS:
    parts, res = [], []
    for block in blocks:
        Ob = O[O.block == block].reset_index(drop=True); Fb = F[F.block == block].reset_index(drop=True)
        Yb = (T[T.block == block].pivot_table(index="obs_id", columns="feature_id", values="value", aggfunc="first")
                .reindex(index=Ob.obs_id.values, columns=Fb.feature_id.values)).values
        for sec in dict.fromkeys(Ob.section_id):
            unit = RW.unit_name(DS, sec)
            path = ET.unit_files(tool, "full", DS, unit)
            if path is None: continue
            ent = ET.load_entities(tool, path, DS, unit)
            P, cv = ET.feature_predictions(tool, ent, Fb)
            m = (Ob.section_id == sec).values; Os = Ob[m].reset_index(drop=True)
            if P.empty: continue
            P = P.reindex(Os.obs_id.values)
            keepc = [f for f in Fb.feature_id if f in P.columns]
            Pw = P[keepc].astype(np.float64).reset_index(drop=True)
            Pw.insert(0, "obs_id", Os.obs_id.values); Pw.insert(0, "section_id", sec)
            parts.append(Pw)
            # canonical evaluation path (eval_within) on the exported matrix
            ev = [j for j, fid in enumerate(Fb.feature_id) if fid in P.columns]
            Pm = P[[Fb.feature_id[j] for j in ev]].values.astype(float)
            okc = np.where(np.isfinite(Pm).all(0))[0]
            if len(okc):
                cols = [ev[k] for k in okc]
                res.append(RW.evaluate_section_maps(DS, block, sec, Os, Yb[m][:, cols], Pm[:, okc], Fb.feature_id.values[cols], ET.TU_NAME[tool]))
            if tool in raw_copy and (raw_copy[tool] is None or sec in raw_copy[tool]):
                d = mk(f"example_raw/{tool}/{unit}")
                shutil.copy(path, d)
                for extra in ["gaze_nodes.tsv", "spot_to_pool.tsv.gz"]:
                    q = os.path.join(os.path.dirname(path), extra)
                    if os.path.exists(q): shutil.copy(q, d)
                mp = f"{C.TI}/{DS}/{unit}.micropools.tsv"
                if tool == "metaflux" and os.path.exists(mp): shutil.copy(mp, d)
    Pall = pd.concat(parts, ignore_index=True)
    fcols = [f for f in F.feature_id if f in Pall.columns]
    Pall = Pall[["section_id", "obs_id"] + fcols]
    wpq(Pall, f"example_predictions/{ET.TU_NAME[tool]}.parquet")
    Rr = pd.concat(res, ignore_index=True)
    can = ST[ST.method == ET.TU_NAME[tool]].set_index(["section_id", "feature_id"])
    Rr = Rr.set_index(["section_id", "feature_id"])
    common = Rr.index.intersection(can.index)
    v = dict(tool=ET.TU_NAME[tool], n_rows_export=len(Rr), n_rows_canonical=len(can), n_common=len(common))
    for c in cmp_cols:
        a = pd.to_numeric(Rr.loc[common, c], errors="coerce").astype(float).values
        b = pd.to_numeric(can.loc[common, c], errors="coerce").astype(float).values
        fin = np.isfinite(a) & np.isfinite(b)
        v[f"maxabs_{c}"] = float(np.max(np.abs(a[fin] - b[fin]))) if fin.any() else 0.0
        v[f"nan_mismatch_{c}"] = int((np.isfinite(a) != np.isfinite(b)).sum())
    validation.append(v)
    log("tool", tool, "pred", Pall.shape, {k: v[k] for k in v if k.startswith("maxabs_") and v[k] != 0} or "exact", v["n_common"], "/", v["n_rows_canonical"])
pd.DataFrame(validation).to_csv(os.path.join(OUT, "reference/export_validation_tools.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ bundle.json + checksums
import subprocess
def git(*a): return subprocess.run(["git", "-C", f"{ROOT}/code", *a], capture_output=True, text=True).stdout.strip()
meta = dict(
    bundle_format="spatialmetabbench-bundle/1", bundle_version="0.1.0", dataset_id=DS, short_name="Godfrey 2025 (DESI-MSI + Visium)",
    tier="primary", blocks={b: dict(species=species[b], **expr_info[b]) for b in blocks},
    sections=O.groupby("section_id", sort=False).agg(n_spots=("obs_id", "size"), reg_pass=("reg_pass", "first"), donor=("donor", "first"),
                                                     block=("block", "first")).reset_index().to_dict("records"),
    benchmark_version="benchmark-v2.0", canonical_code_commit_tag=git("rev-list", "-n", "1", "benchmark-v2.0"),
    canonical_code_commit_head=git("rev-parse", "HEAD"),
    harness_unchanged_since_tag=(git("diff", "--stat", "benchmark-v2.0", "HEAD", "--", "benchmark/bm_metrics.py", "benchmark/run_within.py",
                                     "benchmark/summarise.py", "benchmark/evaluate_tools.py", "benchmark/bm_common.py", "benchmark/step7_random_msr.py") == ""),
    constants=dict(seed=C.SEED, n_surrogates=C.N_SURR, n_random_sets=C.N_RANDOM_SETS, n_boot=C.N_BOOT, min_spots=C.MIN_SPOTS,
                   min_signal_frac=C.MIN_SIGNAL_FRAC, knn_k=6, mkl_threads_tools=1),
    degenerate_eigenspaces=deg_info, exported=time.strftime("%Y-%m-%d %H:%M:%S"),
    licence="CC-BY-4.0 (derived data); source data CC0-1.0 (Harvard Dataverse doi:10.7910/DVN/GZFCWC)")
json.dump(meta, open(os.path.join(OUT, "bundle.json"), "w"), indent=1, default=str)
with open(os.path.join(OUT, "SHA256SUMS"), "w") as fh:
    for p in sorted(glob.glob(f"{OUT}/**/*", recursive=True)):
        if os.path.isfile(p) and not p.endswith("SHA256SUMS"):
            fh.write(f"{hashlib.sha256(open(p, 'rb').read()).hexdigest()}  {os.path.relpath(p, OUT)}\n")
log("done; size MB", round(sum(os.path.getsize(p) for p in glob.glob(f"{OUT}/**/*", recursive=True) if os.path.isfile(p)) / 1e6, 1))
