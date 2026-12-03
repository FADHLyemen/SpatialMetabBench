# REDACTED RECORD (public release v0.2.0): site-specific paths, user and host names were replaced by placeholders (<SMB_ROOT>, <SHARED_ENVS>, <PROJECT_STORAGE>, <HOME>, <user>, <slurm_account>, <cluster-node>); see adapters/REDACTION.md. Kept as a provenance record; not runnable as-is.
"""MGFEA pilot runner (benchmark Step 6). Unsupervised only - RefGraphFEA (MALDI-supervised) is never used.
Spatial units (obsm['spatial_um']): MGFEA tutorial 'spatial' pipeline (commit 1c12a26) - HVG 500, define_genesffea(num_hvg=500),
STAGATE (TF) denoising with rad_cutoff = 150 um (= tutorial 1000 px on the SMA 6.86 px/um image, first-ring neighbours),
6-NN spatial graph, SpatialGraphFEA(pc_N=1024, lr=1e-5, 100 epochs, loss_w=0.99, coexp=True).
Spatial units with < 1024 spots: pc_N = n_obs (PCA cannot exceed n_obs components; ADAPTATION, flagged).
Pseudobulk units (no coordinates): tutorial 'single cell' GraphFEA (lr=1e-5, 100 epochs, loss_w=0.5) without MAGIC and with
pc_N = min(1024, n_obs) because PCA cannot exceed n_obs components (ADAPTATION, flagged in outputs).
Input expression: layers['lognorm'] (log1p CP10k, shared input) instead of the tutorial's normalize_total+log1p.
Graph: IMM_mouse.h5ad (mouse) / Recon.h5ad (human), tutorial cofactor list removed.
Cells units without coordinates (Ransick scRNA): tutorial 'single cell' GraphFEA (HVG 2000, MAGIC, batch 1000, lr 1e-5, 100 epochs, loss_w 0.5), graph as above.
MGFEA_KEEP_MODEL=0 skips copying model.pth (full runs).
usage: python run_mgfea.py <unit.h5ad> <mouse|human> <outdir> [seed] [spots|cells|pseudobulk]"""
import sys, os, time, json, numpy as np, pandas as pd, scanpy as sc, scipy as sp, torch
h5, species, out = sys.argv[1], sys.argv[2], sys.argv[3]; seed = int(sys.argv[4]) if len(sys.argv) > 4 else 20261122
ukind = sys.argv[5] if len(sys.argv) > 5 else None
KEEP_MODEL = os.environ.get('MGFEA_KEEP_MODEL', '1') == '1'
os.makedirs(out, exist_ok=True); np.random.seed(seed); torch.manual_seed(seed)
# MGFEA rewrites its loss figure every 2 epochs; on the shared NFS file system this stalled epochs (16 s -> ~200 s). Write the loss figure
# and model checkpoint to node-local scratch and copy them to <out> at the end (no change to the tool itself).
import shutil
LOC = os.path.join(os.environ.get('TMPDIR', '/tmp'), 'mgfea_' + os.path.basename(out.rstrip('/'))); os.makedirs(LOC, exist_ok=True)
from MGFEA import preprocess
from MGFEA.multiGraphFEA import SpatialGraphFEA, GraphFEA
GD = '<SHARED_ENVS>/mgfea/share/MGFEA-src/data/gsmmmodel/'
gfile = 'IMM_mouse.h5ad' if species == 'mouse' else 'Recon.h5ad'
t0 = time.time()
graph = sc.read_h5ad(GD + gfile)
cof = ['oh1_c','fe3_c','h2o_c','o2_c','h_c','pi_c','hco3_c','na1_c','co2_c','so3_c','ppi_c','k_c','o2s_c','h2o2_c','nh4_c','k_c','ca2_c','cl_c',
       'i_c','cyan_c','fe2_c','so4_c','tsul_c','zn2_c','fe2_c','tsul_c','fad_c','fadh2_c','nadp_c','nadph_c','nad_c','nadh_c','atp_c','amp_c','adp_c','coa_c']
idcol = 'id' if 'id' in graph.obs else None
n_cof = int(graph.obs[idcol].isin(cof).sum()) if idcol else 0
if idcol: graph = graph[~graph.obs[idcol].isin(cof), ]
ad = sc.read_h5ad(h5)
ad.X = ad.layers['lognorm'].copy()
ad.var_names = ad.var['gene_symbol'].astype(str).values
ad = ad[:, ~ad.var_names.duplicated()].copy()
ad.var['symbol'] = ad.var_names
spatial = 'spatial_um' in ad.obsm
if ukind is None: ukind = 'spots' if spatial else 'pseudobulk'
cells_mode = (not spatial) and ukind == 'cells'
meta = dict(h5ad=h5, species=species, graph=gfile, graph_shape=list(graph.shape), cofactors_removed=n_cof, n_obs=int(ad.n_obs),
            n_genes_in=int(ad.n_vars), mode='SpatialGraphFEA' if spatial else ('GraphFEA(single-cell tutorial mode)' if cells_mode else 'GraphFEA(pseudobulk adaptation)'), unit_kind=ukind, seed=seed)
graph_genes = set(g for s in graph.var['genes'] for g in str(s).split(';'))
meta['graph_genes_found'] = int(len(graph_genes & set(ad.var_names))); meta['graph_genes_total'] = len(graph_genes)
print(meta, flush=True)
if cells_mode:
    # MGFEA tutorial 'single cell' cell: HVG 2000, filter_genes(min_cells=1), MAGIC on all genes, define_genesffea(num_hvg=2000)
    import magic
    sc.pp.highly_variable_genes(ad, n_top_genes=2000)
    sc.pp.filter_genes(ad, min_cells=1)
    var_keep = ad.var.copy()
    ad = magic.MAGIC(random_state=seed).fit_transform(ad, genes='all_genes')
    for col in var_keep.columns:
        if col not in ad.var: ad.var[col] = var_keep.loc[ad.var_names, col].values
    ad.X = sp.sparse.csr_matrix(ad.X)
    g2 = preprocess.define_genesffea(ad, graph, num_hvg=2000)
else:
    sc.pp.highly_variable_genes(ad, n_top_genes=500)
    g2 = preprocess.define_genesffea(ad, graph, num_hvg=500)
ad3 = ad[:, ad.var['genes4fea'].to_list()].copy(); ad3.var['highly_variable'] = True
meta.update(genes_model=int(ad3.n_vars), reactions_model=int(g2.n_vars), metabolites_model=int(g2.n_obs))
t1 = time.time()
if spatial:
    import tensorflow as tf, STAGATE
    tf.compat.v1.set_random_seed(seed)
    ad3.obsm['spatial'] = np.asarray(ad3.obsm['spatial_um'], dtype=float)
    STAGATE.Cal_Spatial_Net(ad3, rad_cutoff=150); STAGATE.Stats_Spatial_Net(ad3)
    meta['stagate_edges_per_spot'] = float(ad3.uns['Spatial_Net'].shape[0] / ad3.n_obs)
    tf.compat.v1.disable_eager_execution()
    import inspect
    kw = dict(random_seed=seed) if 'random_seed' in inspect.signature(STAGATE.train_STAGATE).parameters else {}
    meta['stagate_seed_arg'] = bool(kw)
    ad3 = STAGATE.train_STAGATE(ad3, alpha=0, save_reconstrction=True, **kw)
    ad3.X = sp.sparse.csr_matrix(ad3.layers['STAGATE_ReX'])
    t2 = time.time()
    ei = preprocess.adj2adjindex(preprocess.feature2adj(ad3.obsm['spatial'], k=6))
    pcn = int(min(1024, ad3.n_obs)); pcn -= pcn % 2; meta['pc_N'] = pcn; meta['pc_N_adapted'] = pcn < 1024  # even: sgAE gene encoder uses 2*int(pc_N/2) inputs; PCA needs n_obs >= pc_N (ADAPTATION if < 1024)
    fea = SpatialGraphFEA(ad3, ei, g2, pc_N=pcn, lr=0.00001, train_epoch_num=100, loss_w=0.99,
                          save_lossfig=LOC + '/loss.jpg', save_model=LOC + '/model.pth', coexp=True)
else:
    t2 = t1
    pcn = int(min(1024, ad3.n_obs)); meta['pc_N'] = pcn; meta['pc_N_adapted'] = pcn < 1024
    ad3.X = sp.sparse.csr_matrix(ad3.X)
    bs = 1000 if cells_mode else int(ad3.n_obs); meta['batch_size'] = bs
    fea = GraphFEA(ad3, g2, train_epoch_num=100, batch_size=bs, pc_N=pcn, loss_w=0.5, lr=0.00001,
                   save_lossfig=LOC + '/loss.jpg', save_model=LOC + '/model.pth')
x, z = fea.run(); t3 = time.time()
for fn in (('loss.jpg', 'model.pth') if KEEP_MODEL else ('loss.jpg',)):
    if os.path.exists(os.path.join(LOC, fn)): shutil.copy(os.path.join(LOC, fn), os.path.join(out, fn))
m = np.asarray(z.dot(g2.X.todense().T))
pd.DataFrame(z, index=ad3.obs_names, columns=g2.var.index).to_csv(out + '/flux.csv.gz')
pd.DataFrame(m, index=ad3.obs_names, columns=g2.obs.index.to_list()).to_csv(out + '/metabolite.csv.gz')
g2.obs.to_csv(out + '/metabolite_annotation.csv'); g2.var.to_csv(out + '/reaction_annotation.csv.gz')
meta.update(flux_finite=bool(np.isfinite(z).all()), metab_finite=bool(np.isfinite(m).all()),
            n_const_metab=int((m.std(0) == 0).sum()), metab_sd_median=float(np.median(m.std(0))),
            t_preproc=t1 - t0, t_stagate=t2 - t1, t_mgfea=t3 - t2, t_total=time.time() - t0)
json.dump(meta, open(out + '/run_summary.json', 'w'), indent=1); print(meta)
