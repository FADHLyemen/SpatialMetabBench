"""Step 6 benchmark — GAZE (v0.2.2 package, release v2026.11.11, mode='cohort' main model) on one shared tool-input unit.

Input : data/processed/tool_inputs/<dataset>/<unit>.h5ad (shared; X = raw counts; var.ensembl_id, var.human_symbol).
Transform (decision logged): GAZE was trained on linear TPM (CAMP RNA, 2,184-gene schema; median 7.1, max 2.2e4).
  UMI-count spots/pseudobulk -> linear CPM using full-transcriptome totals (UMI counts carry no gene-length bias, so
  CPM is the TPM analogue). Mouse units -> human genes via the shared var.human_symbol (HCOP 1:1), then GAZE's own
  symbol->Ensembl schema. Schema genes absent from the unit are NaN ("unmeasured"; supported by GAZEPredictor).
  Duplicate mappings to one Ensembl ID are summed. No per-dataset rescaling (the tool estimates no normalisation).
Output: <out>/<unit>.gaze_pred.tsv.gz (rows = observations, columns = graph metabolite node IDs; relative abundance on the
        CAMP training scale), <out>/gaze_nodes.tsv (node -> HMDB/KEGG/name/trained-target flag), <out>/<unit>.gaze_meta.json
"""
import argparse, json, os, time, hashlib
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, torch, mudata as mu
from gaze import GAZEPredictor

a = argparse.ArgumentParser()
for k in ['h5ad', 'species', 'unit', 'release', 'out']: a.add_argument('--' + k)
a.add_argument('--threads', type=int, default=2); a.add_argument('--mode', default='cohort'); a.add_argument('--seed', type=int, default=20261122); args = a.parse_args()
torch.manual_seed(args.seed); np.random.seed(args.seed)   # inference is deterministic; seed fixed for the record
torch.set_num_threads(args.threads)
try: torch.set_num_interop_threads(args.threads)
except RuntimeError: pass
os.makedirs(args.out, exist_ok=True); t0 = time.time()
A = os.path.join(args.release, 'external/artifacts')
tmpl = mu.read_h5mu(os.path.join(A, 'camp_reanalysis.h5mu'))['rna'].var
schema = tmpl['ensembl_gene_id'].astype(str).tolist()
sym2ens = dict(zip(tmpl['source_gene_symbol'].astype(str).str.upper(), tmpl['ensembl_gene_id'].astype(str)))
x = ad.read_h5ad(args.h5ad)
C = x.X.tocsr() if sp.issparse(x.X) else sp.csr_matrix(x.X)
assert np.allclose(C[:200].data, np.round(C[:200].data)), 'X is not integer counts'
tot = np.asarray(C.sum(1)).ravel(); assert (tot > 0).all()
cpm = sp.diags(1e6 / tot) @ C
v = x.var
if args.species == 'human':
    ens = v['ensembl_id'].astype(str).values.copy()
    fill = ~pd.Series(ens).isin(schema).values          # fall back to symbol for genes whose Ensembl ID is not in the schema
    ens[fill] = [sym2ens.get(s.upper(), '') for s in v['gene_symbol'].astype(str).values[fill]]
else:
    ens = np.array([sym2ens.get(str(s).upper(), '') if isinstance(s, str) and s else '' for s in v['human_symbol'].values])
ok = pd.Series(ens).isin(schema).values
cols = pd.Index(ens[ok]); sub = cpm[:, np.where(ok)[0]].tocsc()
# sum duplicates
uniq, inv = np.unique(cols, return_inverse=True)
M = sp.csr_matrix((np.ones(len(inv)), (np.arange(len(inv)), inv)), shape=(len(inv), len(uniq)))
D = pd.DataFrame((sub @ M).toarray().astype(np.float32), index=x.obs_names.astype(str), columns=uniq)
rna = D.reindex(columns=schema)            # missing schema genes -> NaN
n_missing = int(rna.isna().all(0).sum())
pred_model = GAZEPredictor.from_release(args.release, mode=args.mode)
t1 = time.time(); P = pred_model.predict_rna(rna); t_pred = time.time() - t1
P.index.name = 'obs'
f = os.path.join(args.out, f'{args.unit}.gaze_pred.tsv.gz'); P.to_csv(f, sep='\t', float_format='%.6g')
nodes_f = os.path.join(args.out, 'gaze_nodes.tsv')
if not os.path.exists(nodes_f):
    g = torch.load(os.path.join(A, 'graph.pt'), weights_only=False)
    rows = []
    for n in P.columns:
        r = dict(node=int(n))
        for at in ['hmdb_ids', 'kegg_ids', 'node_names', 'names', 'measured_flags']:
            if hasattr(g, at):
                try:
                    val = getattr(g, at)[int(n)]
                    r[at] = val.item() if isinstance(val, torch.Tensor) else val
                except Exception: r[at] = None
        rows.append(r)
    pd.DataFrame(rows).to_csv(nodes_f, sep='\t', index=False)
meta = dict(tool='GAZE', version='package 0.2.2 (e2467ff); release v2026.11.11; mode=' + args.mode, unit=args.unit,
            species_input=args.species, ortholog_route=('none' if args.species == 'human' else 'var.human_symbol (HCOP 1:1) -> GAZE schema symbol'),
            transform='linear CPM (full-transcriptome totals)', n_obs=int(P.shape[0]), n_schema_genes=len(schema),
            n_schema_genes_measured=len(schema) - n_missing, n_schema_genes_missing_NaN=n_missing,
            n_metabolite_nodes=int(P.shape[1]), all_finite=bool(np.isfinite(P.values).all()),
            predict_seconds=round(t_pred, 2), seconds_per_obs=round(t_pred / P.shape[0], 4), total_seconds=round(time.time() - t0, 2),
            threads=args.threads, seed=args.seed, output=f, output_sha256=hashlib.sha256(open(f, 'rb').read()).hexdigest())
json.dump(meta, open(os.path.join(args.out, f'{args.unit}.gaze_meta.json'), 'w'), indent=1); print(json.dumps(meta))
