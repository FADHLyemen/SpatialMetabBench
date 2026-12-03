#!/usr/bin/env python
# REDACTED RECORD (public release v0.2.0): site-specific paths, user and host names were replaced by placeholders (<SMB_ROOT>, <SHARED_ENVS>, <PROJECT_STORAGE>, <HOME>, <user>, <slurm_account>, <cluster-node>); see adapters/REDACTION.md. Kept as a provenance record; not runnable as-is.
"""Merge chunked Compass outputs into one reactions.tsv per unit (columns in shared-input file order).
Writes <unit>/reactions.tsv and <unit>/merge_status.json; never overwrites chunk outputs."""
import sys, os, json, glob, gzip
import pandas as pd
P = '<SMB_ROOT>'
O = P + '/results/benchmark/tool_runs/compass/full'
plan = pd.read_csv(sys.argv[1], sep='\t')
for (ds, un), g in plan.groupby(['dataset', 'unit'], sort=False):
    ud = f'{O}/{ds}/{un}'
    parts, missing = [], []
    for _, r in g.sort_values('col_start').iterrows():
        cd = f"{ud}/chunks/c{r.col_start:04d}-{r.col_end:04d}"
        f = cd + '/reactions.tsv'
        if os.path.exists(f):
            parts.append(pd.read_csv(f, sep='\t', index_col=0))
        else:
            missing.append(cd)
    j = json.load(open(f'{P}/data/processed/tool_inputs/{ds}/{un}.json'))
    n_exp = int(g.col_end.max())
    st = dict(dataset=ds, unit=un, n_samples_expected=n_exp, n_chunks=len(g), n_chunks_done=len(parts),
              missing_chunks=missing, complete=False)
    if parts:
        m = pd.concat(parts, axis=1)
        st.update(n_samples_done=int(m.shape[1]), n_reactions=int(m.shape[0]), n_nan=int(m.isna().sum().sum()))
        if not missing and m.shape[1] == n_exp and not m.columns.duplicated().any():
            m.to_csv(f'{ud}/reactions.tsv', sep='\t')
            st['complete'] = True
    json.dump(st, open(f'{ud}/merge_status.json', 'w'), indent=1)
    print(json.dumps({k: v for k, v in st.items() if k != 'missing_chunks'}), 'missing', len(missing))
