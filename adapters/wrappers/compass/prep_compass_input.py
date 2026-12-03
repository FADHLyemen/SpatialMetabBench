#!/usr/bin/env python
"""Build a Compass input matrix (genes x samples, CPM) from a shared tool_inputs unit.

Uses ONLY files listed in the unit's <unit>.json (sha256 verified).
Preference (plan v0.2 C: mouse -> human orthologues; Compass run with --species homo_sapiens):
  micropooled_cp10k_hs_tsv (mouse) / micropooled_cp10k_tsv (human)   [spot units: shared micropools]
  log1p_cp10k_hs_tsv (mouse) / log1p_cp10k_tsv (human) -> expm1       [pseudobulk units]
CPM = CP10k * 100 (Compass docs: depth-scaled linear values, e.g. CPM/TPM).
--cols a:b keeps columns a..b-1 (0-based, file order) for chunked runs (lambda=0 -> samples independent).
--max-samples K keeps the first K columns (pilot).
"""
import argparse, json, hashlib, os
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('--unit-json', required=True)
ap.add_argument('--out', required=True)
ap.add_argument('--max-samples', type=int, default=0)
ap.add_argument('--cols', default='')
a = ap.parse_args()

j = json.load(open(a.unit_json)); d = os.path.dirname(a.unit_json); f = j['files']
human = j['species'] == 'human'
order = (['micropooled_cp10k_tsv'] if human else ['micropooled_cp10k_hs_tsv']) + \
        (['log1p_cp10k_tsv'] if human else ['log1p_cp10k_hs_tsv'])
key = next(k for k in order if k in f)
path = os.path.join(d, f[key])
h = hashlib.sha256(open(path, 'rb').read()).hexdigest()
assert h == j['checksums'][f[key]], f'checksum mismatch {path}'
x = pd.read_csv(path, sep='\t', index_col=0)
if key.startswith('log1p'):
    x = np.expm1(x)
x.index = x.index.astype(str)
ndup = int(x.index.duplicated().sum())
if ndup:
    x = x.groupby(level=0).sum()
n_all = x.shape[1]
if a.cols:
    s, e = (int(v) for v in a.cols.split(':'))
    x = x.iloc[:, s:e]
elif a.max_samples and a.max_samples < n_all:
    x = x.iloc[:, :a.max_samples]
cs = x.sum(0)
x = x * 100.0
x.to_csv(a.out, sep='\t', float_format='%.6g')
info = dict(unit=j['unit'], dataset=j['dataset'], species=j['species'], source_key=key, source_file=f[key],
            source_sha256=h, n_genes=int(x.shape[0]), n_samples_total=int(n_all), n_samples_used=int(x.shape[1]),
            cols=a.cols, first_col=str(x.columns[0]), last_col=str(x.columns[-1]),
            duplicated_genes_summed=ndup, cp10k_colsum_median=float(cs.median()), cp10k_colsum_min=float(cs.min()),
            cp10k_colsum_max=float(cs.max()), scale='CPM = CP10k x 100')
json.dump(info, open(a.out + '.json', 'w'), indent=1)
print(json.dumps(info))
