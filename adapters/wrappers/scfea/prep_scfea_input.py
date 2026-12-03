"""Convert a shared tool input (data/processed/tool_inputs/<dataset>/<unit>.log1p_cp10k.tsv.gz, genes x obs, tab)
to the comma-separated genes x cells CSV that scFEA.py reads (pd.read_csv(..., index_col=0)). Format conversion only:
values unchanged (log1p CP10k; scFEA re-logs only if max > 50). Duplicate gene symbols: keep the row with the highest mean.
usage: python prep_scfea_input.py <tsv.gz> <out.csv>"""
import sys, json, pandas as pd
src, out = sys.argv[1], sys.argv[2]
df = pd.read_csv(src, sep='\t', index_col=0)
n0 = df.shape[0]
df = df.loc[df.index.notna()]
df['_m'] = df.mean(axis=1); df = df.sort_values('_m', ascending=False)
df = df[~df.index.duplicated(keep='first')].drop(columns='_m')
df.to_csv(out)
json.dump(dict(src=src, genes_in=n0, genes_out=int(df.shape[0]), obs=int(df.shape[1]), max=float(df.values.max())),
          open(out + '.prep.json', 'w'), indent=1)
print('prep', n0, df.shape, float(df.values.max()))
