"""Build tutorial.ipynb from the cells below, execute it end to end (nbclient) and export tutorial.html.
Usage (from tutorial/): python build_tutorial.py"""
import nbformat, sys, time
from nbclient import NotebookClient
C = []
def md(s): C.append(nbformat.v4.new_markdown_cell(s.strip()))
def code(s): C.append(nbformat.v4.new_code_cell(s.strip()))

md("""
# SpatialMetabBench tutorial

This notebook runs end to end on the example bundle (Godfrey et al. 2025: DESI-MSI and Visium on the same tumour sections).
It covers seven steps:
1. load a bundle: spots, tissue domains, measured MSI targets with confidence levels, producer gene sets;
2. look at the canonical benchmark-v2.0 leaderboard;
3. evaluate a benchmarked tool's prediction matrix and check it against the canonical numbers;
4. generate baselines;
5. build and evaluate your own prediction (a toy method), from Python and from the command line;
6. convert raw tool output with an adapter (METAFlux, v2.0 exchange-flux mapping);
7. write a report.
""")
code("""
import os, time, subprocess, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import spatialmetabbench as smb
from spatialmetabbench import baselines, adapters
print("spatialmetabbench", smb.__version__)
BUNDLE = "../example_bundle/desi_visium_godfrey2025"
b = smb.load_bundle(BUNDLE)
b
""")
md("## 1. The bundle")
code("""
print(b.meta["short_name"], "|", b.meta["benchmark_version"], "| licence:", b.meta["licence"])
b.section_table()
""")
code("""
T = b.measured_targets()
print(len(T), "MSI features; annotation levels:", T.level.value_counts().to_dict(), "| high confidence (A/B):", int(T.high_confidence.sum()))
T[T.high_confidence][["feature_id", "formula", "adduct", "level", "hmdb_ids", "human1_met_ids"]].head(8)
""")
code("""
G = b.gene_sets()
print(int(G.has_geneset.sum()), "features with a producer/consumer gene set")
G[G.has_geneset][["feature_id", "route", "producers"]].head(5)
""")
md("A measured target and its producer-gene score, on one registration-QC-passing section:")
code("""
sec = "BC_525"
Ob, Y, fids = b.target_matrix("DESI_human")
m = (Ob.section_id == sec).values
f = G[G.has_geneset].feature_id.iloc[0]
pe = baselines.producer_enzymes(b)
fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
xy = Ob[m][["x_um", "y_um"]].values
ax[0].scatter(xy[:, 0], xy[:, 1], c=pd.Categorical(Ob[m].domain).codes, s=4, cmap="tab10"); ax[0].set_title(f"{sec}: tissue domains")
ax[1].scatter(xy[:, 0], xy[:, 1], c=Y[m][:, list(fids).index(f)], s=4, cmap="magma"); ax[1].set_title(f"measured MSI {f}")
ax[2].scatter(xy[:, 0], xy[:, 1], c=pe.loc[pe.section_id == sec, f].values, s=4, cmap="viridis"); ax[2].set_title("producer-enzyme score")
for a in ax: a.set_aspect("equal"); a.invert_yaxis(); a.set_xticks([]); a.set_yticks([])
fig.tight_layout(); plt.show()
""")
md("## 2. Canonical leaderboard (benchmark-v2.0, primary sections)")
code("""
lb = smb.leaderboard(b)
lb[["method", "kind", "median_prho", "median_prho_ci_low", "median_prho_ci_high", "P1", "P1_ci_low", "P1_ci_high", "n_P1_paired", "P2", "mean_u", "n_metabolites"]].round(3)
""")
md("""
## 3. Evaluate a benchmarked tool
`example_predictions/` holds the feature-level prediction matrices that the canonical harness scored. Re-scoring GAZE reproduces
the canonical values exactly. The full check for all 7 tools is in `tests/test_reproduce_canonical.py`.
""")
code("""
P = b.example_prediction("GAZE")
print(P.shape); display(P.iloc[:3, :6])
t = time.time(); res = smb.evaluate(P, b, name="GAZE"); print(f"evaluated in {time.time() - t:.0f} s")
s = res.summary(); s[s.subset == "primary"]
""")
code("""
L = b.reference("canonical_scores_long")
can = L[(L.dataset == b.dataset_id) & (L.method == "GAZE") & (L.subset == "primary") & (L.level == "dataset")].set_index("metric")
mine = pd.concat([res.dataset, res.endpoints])
mine = mine[mine.subset == "primary"].set_index("metric")
k = ["median_prho_pooled", "median_rho_pooled", "frac_q10_prho_pooled", "P1_median_prho_minus_best_simple", "P2_frac_beyond_anatomy_q10"]
cmp = pd.DataFrame({"this run": mine.loc[k, "value"], "canonical v2.0": can.loc[k, "value"]})
cmp["|diff|"] = (cmp["this run"] - cmp["canonical v2.0"]).abs()
cmp
""")
md("## 4. Baselines")
code("""
t = time.time()
coords = baselines.coordinates_only(b)          # supervised ridge on spatial coordinates, canonical v2.0 folds
r_coords = smb.evaluate(coords, b, name="coordinates_only")
r_pe = smb.evaluate(pe, b, name="producer_enzymes_recomputed")
print(f"{time.time() - t:.0f} s")
pd.concat([r.summary().query("subset == 'primary' and statistic in ['median_prho_pooled', 'P1_median_prho_minus_best_simple']").assign(method=r.name)
           for r in (r_coords, r_pe)])[["method", "statistic", "value", "ci_low", "ci_high", "n", "detail"]]
""")
md("""
`producer_enzymes_recomputed` reproduces the canonical B-enzyme_producers ρ and partial ρ exactly. Its MSR p-values use the tools'
eigenbasis. The canonical comparator rows, which `evaluate()` uses for P1, are shipped in the bundle. The 100 matched random gene
sets per metabolite regenerate identically:
""")
code("""
S = baselines.matched_random_sets(b)
ref = b.reference("random_sets_DESI_human")
print(len(S), "sets; identical to canonical:", S.merge(ref, on=["block", "feature_id", "set_j"]).pipe(lambda d: (d.genes_x == d.genes_y).all()))
S.head(3)
""")
md("""
## 5. Your own method
A toy method: a producer-gene score smoothed over each spot's 6 nearest neighbours. It is submitted at the feature level here.
Metabolite-level submissions with Human1 (`MAM…`) or HMDB ids are mapped to MSI features by the benchmark rule.
""")
code("""
from scipy.spatial import cKDTree
rows = []
for sec_, g in pe.groupby("section_id", sort=False):
    xy = b.obs.set_index("obs_id").loc[g.obs_id, ["x_um", "y_um"]].values
    _, nn = cKDTree(xy).query(xy, 7)
    V = g.drop(columns=["section_id", "obs_id"]).values
    sm = np.nanmean(V[nn], axis=1)
    rows.append(pd.concat([g[["section_id", "obs_id"]].reset_index(drop=True), pd.DataFrame(sm, columns=g.columns[2:])], axis=1))
toy = pd.concat(rows, ignore_index=True).dropna(axis=1, how="all")
os.makedirs("tutorial_outputs", exist_ok=True)
toy.to_csv("tutorial_outputs/toy_knn_enzyme.tsv", sep="\\t", index=False)
toy.shape
""")
code("""
r = subprocess.run(["smb", "evaluate", "--pred", "tutorial_outputs/toy_knn_enzyme.tsv", "--bundle", BUNDLE,
                    "--out", "tutorial_outputs/toy_knn_enzyme", "--name", "toy_knn_enzyme"], capture_output=True, text=True)
print(r.stdout[-3000:]); print(r.stderr[-1500:] if r.returncode else "exit 0")
""")
code("""
toy_res = smb.evaluate("tutorial_outputs/toy_knn_enzyme.tsv", b, name="toy_knn_enzyme")
toy_res.tost
""")
md("""
### v0.2.0: true denominators, valid replicates and the worst-case rule
Each TOST row reports the paired denominator (`n_paired_metabolites`: finite submission *and* comparator) and the attempted / valid
bootstrap replicates. `n_metabolites_universe` is the size of the fixed metabolite universe that the bootstrap resamples. It is not
a sample size; v0.1.0 reported it as `n_metabolites`. With `nonestimable_rule="worst_case"`, non-estimable replicates count
against the claim. scFEA covers only 5 Godfrey metabolites, and 267 of its 2,000 replicates are non-estimable:
""")
code("""
cols = ["method", "comparator", "margin", "delta_median", "n_paired_metabolites", "n_valid", "n_attempted",
        "ci90_low_conditional", "ci90_high_conditional", "call_conditional", "ci90_low_worst_case", "ci90_high_worst_case", "call_worst_case"]
r_scfea = smb.evaluate(b.example_prediction("scFEA"), b, name="scFEA", nonestimable_rule="worst_case")
pd.concat([toy_res.tost[cols], r_scfea.tost[cols]]).round(4)
""")
md("""
### v0.2.0: variance-corrected (GRF) null, sensitivity only
`sensitivity="grf"` replaces the MSR null variance of every section map with the variance under a Gaussian random field
fitted to the prediction map. The comparators get the same treatment. This is benchmark-v3.0-null variant (c): best available,
**not calibrated**, so report it as a sensitivity analysis. The first call builds the comparator maps (a few minutes) and caches
them.
""")
code("""
t = time.time()
toy_grf = smb.evaluate("tutorial_outputs/toy_knn_enzyme.tsv", b, name="toy_knn_enzyme", sensitivity="grf",
                       grf_cache_dir="tutorial_outputs/grf_cache")
print(f"{time.time() - t:.0f} s")
E = toy_grf.sensitivity["grf"]["endpoints"]
E[["null", "statistic", "estimate", "ci95_low", "ci95_high", "n_paired_metabolites", "n_valid", "n_attempted"]].round(4)
""")
md("""
**Caution about smoothing.** The toy method beats B-random95 on many metabolites, and its percentile within the random sets is
"above chance". The 100 random gene sets are scored *unsmoothed*, so part of this advantage is spatial smoothing alone, not
metabolic information. The benchmark's post-hoc baselines (baselines_v2) therefore also score micropool- and kNN-smoothed random
sets. Before you claim an improvement, compare a smoothed method against equally smoothed random sets (e.g. smooth the output of
`baselines.random_set_prediction`) and against the `coordinates_only` reference.
""")
md("""
Read the TOST table this way: the call is *equivalent* when the 90% CI of Δ = median(submission) − median(comparator) lies within ±margin.
At δ = 0.05 the margin is about as large as the Godfrey supervised ridge reference (0.052), so equivalence at that margin is weak evidence.
""")
md("## 6. Adapters: raw tool output → prediction matrix")
code("""
raw = os.path.join(BUNDLE, "example_raw/metaflux/LC_170/metaflux_flux.tsv.gz")
mf = adapters.predict("METAFlux", raw, b, "LC_170")
ex = b.example_prediction("METAFlux"); ex = ex[ex.section_id == "LC_170"].reset_index(drop=True)
cols = [c for c in mf.columns if c not in ("section_id", "obs_id")]
print("METAFlux (exchange flux) features covered on LC_170:", len(cols),
      "| max |diff| vs canonical:", float(np.nanmax(np.abs(mf[cols].values - ex[cols].values))))
""")
md("## 7. Report")
code("""
files = toy_res.to_dir("tutorial_outputs/toy_report")
print(sorted(os.path.basename(f) for f in files.values()))
from IPython.display import Image
Image(files["summary.png"])
""")
md("""
### Where to go next
- `docs/adapters.md`: the exact commands and configurations used to run the 7 tools.
- `Snakefile`: evaluate every file in `predictions/` together with the tools and baselines, and build a leaderboard (`snakemake -c 4`).
- `data_manifest.tsv`: the other benchmark datasets and their licences.
""")
nb = nbformat.v4.new_notebook(); nb.cells = C
nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
t = time.time()
NotebookClient(nb, timeout=3600, kernel_name="python3", resources={"metadata": {"path": "."}}).execute()
nbformat.write(nb, "tutorial.ipynb")
from nbconvert import HTMLExporter
html, _ = HTMLExporter().from_notebook_node(nb)
open("tutorial.html", "w").write(html)
errs = [o for c in nb.cells if c.cell_type == "code" for o in c.get("outputs", []) if o.get("output_type") == "error"]
print(f"executed {sum(c.cell_type == 'code' for c in nb.cells)} code cells in {time.time() - t:.0f} s; errors: {len(errs)}")
sys.exit(1 if errs else 0)
