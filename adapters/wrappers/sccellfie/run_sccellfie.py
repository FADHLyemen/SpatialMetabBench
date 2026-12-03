"""scCellFie 0.6.3 on one shared tool_inputs unit (Step 6). Reads ONLY data/processed/tool_inputs/<dataset>/<unit>.h5ad.
Configuration = run_sccellfie_pipeline defaults (KNN smoothing alpha=0.33, n_neighbors=10, neighbors computed by the
pipeline, threshold 'sccellfie_threshold'), database = task_data/<organism> of the pinned clone (v0.6.3);
organism = unit species (scCellFie ships a mouse database). Pseudobulk units: smooth_cells=False (KNN smoothing across
independent region/animal profiles would mix them).
usage: python run_sccellfie.py <h5ad> <species> <unit_kind> <outdir> <unit> <task_data_root>"""
import sys, os, json, time, numpy as np, scipy.sparse as sp, anndata as ad, scanpy as sc, sccellfie
from sccellfie.datasets.database import load_sccellfie_database
h5, species, kind, out, unit, root = sys.argv[1:7]
os.makedirs(out, exist_ok=True)
org = 'mouse' if species == 'mouse' else 'human'
dbdir = os.path.join(root, 'mus_musculus' if org == 'mouse' else 'homo_sapiens')
t0 = time.time()
a = ad.read_h5ad(h5)
X = a.X.data if sp.issparse(a.X) else np.asarray(a.X)
assert np.allclose(X, np.round(X)), 'X must be raw counts'
a.obs['n_counts'] = np.asarray(a.X.sum(1)).ravel()
smooth = kind != 'pseudobulk'
info = dict(unit=unit, h5ad=h5, organism=org, db=dbdir, n_obs=a.n_obs, n_vars=a.n_vars, smooth_cells=smooth,
            alpha=0.33, n_neighbors=10, sccellfie=sccellfie.__version__, scanpy=sc.__version__)
print(info, flush=True)
db = load_sccellfie_database(organism=org, task_folder=dbdir)
r = sccellfie.run_sccellfie_pipeline(a, organism=org, sccellfie_db=db, n_counts_col='n_counts', smooth_cells=smooth,
                                     alpha=0.33, n_neighbors=10, save_folder=out, save_filename=unit, verbose=True)
A = r['adata']
for nm in ('reactions', 'metabolic_tasks'):
    M = getattr(A, nm); Xm = M.X.toarray() if sp.issparse(M.X) else np.asarray(M.X)
    info[f'{nm}_shape'] = list(Xm.shape); info[f'{nm}_n_nan'] = int(np.isnan(Xm).sum())
    info[f'{nm}_frac_zero'] = float((Xm == 0).mean())
info['n_metabolic_genes_used'] = int(A.n_vars); info['elapsed_s'] = round(time.time() - t0, 1)
json.dump(info, open(os.path.join(out, 'run_info.json'), 'w'), indent=1)
print('DONE', info, flush=True)
