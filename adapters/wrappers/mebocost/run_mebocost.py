"""Step 6 benchmark — MEBOCOST 1.2.2 metabolite-presence estimate (met_est='mebocost') on one shared tool-input unit.

Input : data/processed/tool_inputs/<dataset>/<unit>.h5ad (shared; X = counts, layers['lognorm'] = log1p CP10k).
Config: plan v0.2 sections 1, 2, C — output used = metabolite presence estimate (enzyme-based, mean(product genes) -
        mean(substrate genes) of log1p CP10k, MEBOCOST default 'mean'); species-native MEBOCOST DB (MEBOCOST ships a
        mouse DB, so mouse units are NOT orthologue-mapped); spot/profile level, no pooling.
Output: <out>/<unit>.mebocost_met.tsv.gz  (rows = observations, columns = HMDB IDs), <out>/<unit>.mebocost_meta.json
usage : python run_mebocost.py --h5ad X.h5ad --species mouse --unit U --conf <src>/mebocost.abs.conf --out DIR
"""
import argparse, json, os, time, hashlib
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from mebocost import mebocost

a = argparse.ArgumentParser(); a.add_argument('--h5ad'); a.add_argument('--species'); a.add_argument('--unit')
a.add_argument('--conf'); a.add_argument('--out'); a.add_argument('--seed', type=int, default=20261122); args = a.parse_args()
np.random.seed(args.seed)   # estimator is deterministic; seed fixed for the record
os.makedirs(args.out, exist_ok=True); t0 = time.time()
ad = sc.read_h5ad(args.h5ad)
L = ad.layers['lognorm']; L = L.tocsr() if sp.issparse(L) else sp.csr_matrix(L)
# guard: lognorm must be log1p CP10k of X
rs = np.asarray(np.expm1(L[:200].toarray()).sum(1)).ravel()
assert np.allclose(rs[np.asarray(ad.X[:200].sum(1)).ravel() > 0], 1e4, rtol=1e-3), f'lognorm is not log1p CP10k (row sums {rs[:5]})'
sym = ad.var['gene_symbol'].astype(str).values
keep = ~pd.Index(sym).duplicated(keep='first') & (sym != '') & (sym != 'nan')   # first occurrence of duplicated symbols
x = sc.AnnData(X=L[:, keep].tocsc(), obs=pd.DataFrame(index=ad.obs_names.astype(str)), var=pd.DataFrame(index=sym[keep]))
x.obs['grp'] = 'all'   # estimator does not use groups; create_obj requires a group column
obj = mebocost.create_obj(adata=x, group_col='grp', condition_col=None, met_est='mebocost',
                          config_path=args.conf, species=args.species)
obj._load_config_(); t1 = time.time(); obj.estimator(); t_est = time.time() - t1
m = obj.met_mat; m = m.toarray() if sp.issparse(m) else np.asarray(m)
df = pd.DataFrame(m.T, index=obj.met_mat_columns, columns=obj.met_mat_indexer)  # obs x HMDB
df.index.name = 'obs'
f = os.path.join(args.out, f'{args.unit}.mebocost_met.tsv.gz'); df.to_csv(f, sep='\t', float_format='%.6g')
meta = dict(tool='MEBOCOST', version='1.2.2', unit=args.unit, species_db=args.species, input=args.h5ad,
            input_layer='lognorm (log1p CP10k)', n_obs=int(df.shape[0]), n_genes_used=int(keep.sum()),
            n_genes_dropped_dup_or_blank=int((~keep).sum()), n_metabolites=int(df.shape[1]),
            n_metabolites_all_zero=int((df.abs().sum(0) == 0).sum()), all_finite=bool(np.isfinite(df.values).all()),
            estimator_seconds=round(t_est, 2), total_seconds=round(time.time() - t0, 2), output=f,
            output_sha256=hashlib.sha256(open(f, 'rb').read()).hexdigest(), method="met_est='mebocost', method='mean' (package default)", seed=args.seed)
json.dump(meta, open(os.path.join(args.out, f'{args.unit}.mebocost_meta.json'), 'w'), indent=1); print(json.dumps(meta))
