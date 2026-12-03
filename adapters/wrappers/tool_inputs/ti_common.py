#!/usr/bin/env python
# REDACTED RECORD (public release v0.2.0): site-specific paths, user and host names were replaced by placeholders (<SMB_ROOT>, <SHARED_ENVS>, <PROJECT_STORAGE>, <HOME>, <user>, <slurm_account>, <cluster-node>); see adapters/REDACTION.md. Kept as a provenance record; not runnable as-is.
"""Export the shared, versioned transcriptome inputs read by every Step 6 tool (Compass, scFEA, METAFlux, scCellFie,
MEBOCOST, MGFEA) and by the baselines. One h5ad + dense TSV(.gz) set + Compass micropools per dataset unit.

Usage:  export_tool_inputs.py --dataset <id> --out <tool_inputs_dir> [--units u1,u2] [--seed 20261122]
        export_tool_inputs.py --pilot --out <dir>          (exports the 4 pilot units and writes PILOT.tsv)
Reads data/processed/<id>/ (Step 2/3 outputs) and, for kidney_regional_scrna_ransick2019 only, data/raw (read-only)
to recover integer UMI counts. Never reads MSI intensities (only MSI section metadata to choose KPMP participants).
"""
import os, sys, re, json, gzip, hashlib, argparse, time, datetime, tarfile, glob, io
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad

ROOT = os.environ.get("SMB_ROOT", "<SMB_ROOT>")   # relocatable (Snakefile exports SMB_ROOT)
PROC = f"{ROOT}/data/processed"; RAW = f"{ROOT}/data/raw"
GEM = f"{PROC}/reference/metabolite_ids/sources/gem/Mouse-GEM/data"
COMPASS_REPO = f"{PROC}/reference/metabolite_ids/sources/tools/wagnerlab-berkeley_Compass"
COMPASS_MC = f"{COMPASS_REPO}/compass/compass/microclustering.py"
CELLS_PER_POOL = 10
HERE = os.path.dirname(os.path.abspath(__file__))
VERSION = "tool_inputs_v1"

def log(*a):
    print(f"[{datetime.datetime.now():%Y-%m-%d %H:%M:%S}]", *a, flush=True)

def sha256_file(p, bs=1 << 22):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(bs), b""): h.update(b)
    return h.hexdigest()

def code_sha():
    h = hashlib.sha256()
    for f in sorted(glob.glob(f"{HERE}/*.py")): h.update(open(f, "rb").read())
    h.update(open(COMPASS_MC, "rb").read()); return h.hexdigest()[:16]

def safe(u): return re.sub(r"[^A-Za-z0-9._-]+", "_", str(u)).strip("_")

# ----------------------------------------------------------------------------------------------- gene maps
_MAPS = {}
def read_var_zarr(path):
    import zarr
    from anndata.io import read_elem
    return read_elem(zarr.open(path, mode="r")["var"])

def human_ens_lookup():
    if "hs" not in _MAPS:
        f = sorted(glob.glob(f"{PROC}/kpmp_visium/sections/*.h5ad"))[0]
        v = ad.read_h5ad(f, backed="r").var
        m = pd.Series(v["gene_ids"].astype(str).values, index=v.index.astype(str))
        _MAPS["hs"] = m[~m.index.duplicated()]
    return _MAPS["hs"]

def mouse_ens_lookup():
    if "mm" not in _MAPS:
        v = read_var_zarr(f"{PROC}/sma_vicari2024/sma_vicari2024.zarr/tables/st_mouse")
        m = pd.Series(v["gene_ids"].astype(str).values, index=v.index.astype(str))
        m = m[~m.index.duplicated()]
        mgi = pd.read_csv(f"{GEM}/MGI_gene_ID_mapping.tsv", sep="\t", dtype=str, encoding="utf-8-sig")
        mgi = mgi.dropna(subset=["Ensembl_gene_id"]); mgi = mgi[~mgi.symbol.duplicated(keep=False)]
        extra = pd.Series(mgi.Ensembl_gene_id.values, index=mgi.symbol.values)
        _MAPS["mm"] = pd.concat([m, extra[~extra.index.isin(m.index)]])
    return _MAPS["mm"]

def hcop_one_to_one():
    """HCOP human<->mouse orthologues shipped with Mouse-GEM (data/human2MouseOrthologs.tsv).
    One-to-one = among reciprocal-best rows (best == bestReverse == 'Yes'), the HGNC id occurs once AND the MGI id occurs once.
    (Counting all rows would drop genes such as GAPDH whose extra low-support HCOP hits are not best matches.)"""
    if "hcop" not in _MAPS:
        H = pd.read_csv(f"{GEM}/human2MouseOrthologs.tsv", sep="\t", dtype=str)
        B = H[(H.best == "Yes") & (H.bestReverse == "Yes")]
        ch = B.fromGeneId.map(B.fromGeneId.value_counts()); cm = B.toGeneId.map(B.toGeneId.value_counts())
        O = B[(ch == 1) & (cm == 1)].copy()
        mgi = pd.read_csv(f"{GEM}/MGI_gene_ID_mapping.tsv", sep="\t", dtype=str, encoding="utf-8-sig").dropna(subset=["Ensembl_gene_id"])
        mgi["MGI_accession_id"] = mgi.MGI_accession_id.str.strip('"')
        e2m = mgi.groupby("Ensembl_gene_id").MGI_accession_id.agg(lambda s: sorted(set(s)))
        e2m = e2m[e2m.map(len) == 1].map(lambda s: s[0])
        _MAPS["hcop"] = dict(by_mgi=dict(zip(O.toGeneId, O.fromSymbol)), by_symbol=dict(zip(O.toSymbol, O.fromSymbol)),
                             ens2mgi=e2m.to_dict(), n_rows=len(H), n_reciprocal_best=len(B), n_one_to_one=len(O))
    return _MAPS["hcop"]

def annotate_var(symbols, ensembl, species):
    symbols = pd.Index(symbols).astype(str)
    ens = pd.Series(ensembl if ensembl is not None else [""] * len(symbols), index=range(len(symbols))).fillna("").astype(str)
    look = human_ens_lookup() if species == "human" else mouse_ens_lookup()
    miss = (ens == "") | (ens == "nan")
    ens[miss] = [look.get(s, "") for s in symbols[miss.values]]
    var = pd.DataFrame({"gene_symbol": symbols.values, "ensembl_id": ens.values,
                        "ensembl_source": np.where(miss.values, np.where(ens.values != "", "symbol_lookup", ""), "source_table")})
    if species == "human":
        var["human_symbol"] = var.gene_symbol; var["human_map_method"] = "identity(human)"
    else:
        M = hcop_one_to_one(); hs, how = [], []
        for s, e in zip(var.gene_symbol, var.ensembl_id):
            m = M["ens2mgi"].get(e)
            if m is not None and m in M["by_mgi"]: hs.append(M["by_mgi"][m]); how.append("HCOP1:1 via Ensembl->MGI")
            elif s in M["by_symbol"]: hs.append(M["by_symbol"][s]); how.append("HCOP1:1 via mouse symbol")
            else: hs.append(""); how.append("unmapped")
        var["human_symbol"] = hs; var["human_map_method"] = how
        d = var.human_symbol.ne("") & var.human_symbol.duplicated(keep=False)
        if d.any():  # keep Ensembl-based assignment, else first occurrence
            order = var[d].assign(_p=var[d].human_map_method.str.contains("Ensembl").map({True: 0, False: 1})).sort_values("_p", kind="stable")
            drop = order.index[order.human_symbol.duplicated(keep="first")]
            var.loc[drop, "human_symbol"] = ""; var.loc[drop, "human_map_method"] = "unmapped(duplicate human target)"
    var.index = pd.Index(ad.utils.make_index_unique(pd.Index(var.gene_symbol)))
    return var

# ----------------------------------------------------------------------------------------------- helpers
STD = ["section_id", "subject_id", "condition", "disease_group", "region_or_domain", "domain_source", "cell_type", "x_um", "y_um"]

def finish_obs(obs, dataset, section, prefix_ids=True):
    obs = obs.copy()
    obs["source_obs_name"] = obs.index.astype(str)
    if prefix_ids:
        ids = [n if ":" in n else f"{section}:{n}" for n in obs.index.astype(str)]
    else:
        ids = list(obs.index.astype(str))
    obs.index = pd.Index(ids, name="spot_id")
    assert obs.index.is_unique, f"{dataset}/{section}: spot ids not unique"
    obs["dataset_id"] = dataset
    for c in STD:
        if c not in obs.columns:
            obs[c] = obs["condition"] if (c == "disease_group" and "condition" in obs.columns) else (np.nan if c in ("x_um", "y_um") else "")
    for c in obs.columns:
        if obs[c].dtype.name in ("category", "object"): obs[c] = obs[c].astype(str)
    return obs[["dataset_id"] + STD + [c for c in obs.columns if c not in STD + ["dataset_id"]]]

def to_csr32(X):
    X = sp.csr_matrix(X, dtype=np.float32); X.sum_duplicates(); X.eliminate_zeros(); return X

def check_integer(X, what):
    d = X.data
    if d.size and (np.any(d < 0) or np.any(np.abs(d - np.round(d)) > 1e-4)):
        raise ValueError(f"{what}: X is not non-negative integer counts")

def make_unit(X, obs, var_symbols, var_ensembl, species, dataset, unit, kind, obsm=None, uns=None):
    X = to_csr32(X); check_integer(X, f"{dataset}/{unit}")
    X.data = np.round(X.data).astype(np.float32)
    var = annotate_var(var_symbols, var_ensembl, species)
    a = ad.AnnData(X=X, obs=obs, var=var)
    for k, v in (obsm or {}).items(): a.obsm[k] = np.asarray(v, dtype=np.float32) if not isinstance(v, pd.DataFrame) else v
    a.uns.update(uns or {}); a.uns["unit_kind"] = kind; a.uns["species"] = species
    tot = np.asarray(a.X.sum(1)).ravel()
    a.obs["total_counts"] = tot; a.obs["n_genes_detected"] = np.diff(a.X.indptr)
    n0 = int((tot == 0).sum())
    if n0: a = a[tot > 0].copy()
    a.uns["n_dropped_zero_count_obs"] = n0
    return a

def lognorm(X):
    tot = np.asarray(X.sum(1)).ravel(); s = sp.diags((1e4 / tot).astype(np.float32))
    C = (s @ X).tocsr().astype(np.float32); L = C.copy(); L.data = np.log1p(L.data); return C, L

def write_dense_tsv_gz(path, M_obs_x_gene, genes, cols, fmt):
    """Dense genes x obs TSV (first column 'gene'), gzip level 1. Zeros written as '0'."""
    M = sp.csc_matrix(M_obs_x_gene)  # columns = genes -> iterate genes
    n = M.shape[0]; base = ["0"] * n
    tmp = path + ".tmp"
    with gzip.open(tmp, "wt", compresslevel=1, newline="") as f:
        f.write("gene\t" + "\t".join(cols) + "\n")
        for j, g in enumerate(genes):
            lo, hi = M.indptr[j], M.indptr[j + 1]
            row = base.copy()
            if hi > lo:
                vals = M.data[lo:hi]
                strs = [str(int(v)) for v in vals] if fmt == "int" else [f"{v:.6g}" for v in vals]
                for i, s in zip(M.indices[lo:hi], strs): row[i] = s
            f.write(g + "\t" + "\t".join(row) + "\n")
    os.replace(tmp, path)

def compass_microcluster_fn(seed):
    """Load Compass's own microcluster() (pinned repo commit) with its PCA/Leiden/KMeans seeds set to `seed`."""
    src = open(COMPASS_MC).read()
    a = "from ..globals import PCA_SEED, LEIDEN_SEED, KMEANS_SEED"; b = "from ..utils import read_knn_ind, read_knn_dist"
    assert a in src and b in src, "Compass microclustering.py changed: imports not found"
    src = src.replace(a, f"PCA_SEED = LEIDEN_SEED = KMEANS_SEED = {int(seed)}").replace(b, "read_knn_ind = read_knn_dist = None")
    ns = {"__name__": "compass_microclustering_pinned"}; exec(compile(src, COMPASS_MC, "exec"), ns)
    return ns["microcluster"]

def micropool(C, obs_names, gene_names, seed):
    """C: obs x genes CP10k (sparse). Compass --microcluster-size 10 recipe on the CP10k matrix (Compass input = linear normalised)."""
    mc = compass_microcluster_fn(seed)
    D = pd.DataFrame(C.T.toarray().astype(np.float32), index=gene_names, columns=obs_names)
    pools = mc(D, cellsPerPartition=CELLS_PER_POOL, n_jobs=2)
    memb = np.empty(len(obs_names), dtype=np.int64); memb[:] = -1
    for k, idx in pools.items(): memb[np.asarray(idx, dtype=int)] = int(k)
    assert (memb >= 0).all()
    return memb

def pool_matrix(X, memb, how):
    ks = np.unique(memb); P = sp.csr_matrix((np.ones(len(memb)), (np.searchsorted(ks, memb), np.arange(len(memb)))), shape=(len(ks), len(memb)))
    S = (P @ X).tocsr()
    if how == "mean": S = (sp.diags(1.0 / np.asarray(P.sum(1)).ravel()) @ S).tocsr()
    return S.astype(np.float32), [f"cluster_{int(k)}" for k in ks]

# ----------------------------------------------------------------------------------------------- write one unit
def write_unit(a, outdir, dataset, unit, seed, source, extra=None):
    os.makedirs(outdir, exist_ok=True); u = safe(unit); t0 = time.time()
    C, L = lognorm(a.X); a.layers["lognorm"] = L
    a.uns["provenance"] = dict(version=VERSION, code_sha=code_sha(), created=datetime.datetime.now().isoformat(timespec="seconds"),
                               source=source, normalisation="layers['lognorm'] = log1p(counts / total_counts * 1e4) (natural log)",
                               X="raw integer counts stored as float32", seed=int(seed))
    files = {}
    h5 = f"{outdir}/{u}.h5ad"; a.write_h5ad(h5 + ".tmp.h5ad"); os.replace(h5 + ".tmp.h5ad", h5); files["h5ad"] = h5
    genes = list(a.var_names); cols = list(a.obs_names)
    files["counts_tsv"] = f"{outdir}/{u}.counts.tsv.gz"; write_dense_tsv_gz(files["counts_tsv"], a.X, genes, cols, "int")
    files["log1p_cp10k_tsv"] = f"{outdir}/{u}.log1p_cp10k.tsv.gz"; write_dense_tsv_gz(files["log1p_cp10k_tsv"], L, genes, cols, "float")
    species = a.uns["species"]; hsmask = (a.var.human_symbol != "").values
    if species == "mouse":
        hs = list(a.var.human_symbol[hsmask])
        files["counts_hs_tsv"] = f"{outdir}/{u}.counts.hs.tsv.gz"; write_dense_tsv_gz(files["counts_hs_tsv"], a.X[:, hsmask], hs, cols, "int")
        files["log1p_cp10k_hs_tsv"] = f"{outdir}/{u}.log1p_cp10k.hs.tsv.gz"; write_dense_tsv_gz(files["log1p_cp10k_hs_tsv"], L[:, hsmask], hs, cols, "float")
    n_pools = None
    if a.uns["unit_kind"] in ("spots", "cells"):
        memb = micropool(C, cols, genes, seed)
        pd.DataFrame({"spot_id": cols, "microcluster": memb}).to_csv(f"{outdir}/{u}.micropools.tsv", sep="\t", index=False)
        files["micropools_tsv"] = f"{outdir}/{u}.micropools.tsv"
        Pm, pn = pool_matrix(C, memb, "mean"); Ps, _ = pool_matrix(a.X, memb, "sum"); n_pools = len(pn)
        files["micropooled_cp10k_tsv"] = f"{outdir}/{u}.micropooled_cp10k.tsv.gz"; write_dense_tsv_gz(files["micropooled_cp10k_tsv"], Pm, genes, pn, "float")
        files["micropooled_counts_tsv"] = f"{outdir}/{u}.micropooled_counts.tsv.gz"; write_dense_tsv_gz(files["micropooled_counts_tsv"], Ps, genes, pn, "int")
        if species == "mouse":
            files["micropooled_cp10k_hs_tsv"] = f"{outdir}/{u}.micropooled_cp10k.hs.tsv.gz"
            write_dense_tsv_gz(files["micropooled_cp10k_hs_tsv"], Pm[:, hsmask], list(a.var.human_symbol[hsmask]), pn, "float")
    X = a.X; hc = hashlib.sha256()
    for arr in (X.indptr.astype(np.int64), X.indices.astype(np.int64), X.data.astype(np.float32)): hc.update(arr.tobytes())
    hc.update("\n".join(cols).encode()); hc.update("\n".join(genes).encode())
    tot = np.asarray(X.sum(0)).ravel()
    meta = dict(dataset=dataset, unit=u, unit_label=str(unit), unit_kind=a.uns["unit_kind"], species=species,
                n_spots=int(a.n_obs), n_genes=int(a.n_vars), n_pools=n_pools,
                n_dropped_zero_count_obs=int(a.uns.get("n_dropped_zero_count_obs", 0)),
                human_symbol_mapped_fraction=round(float(hsmask.mean()), 4),
                human_symbol_mapped_count_fraction=round(float(tot[hsmask].sum() / tot.sum()), 4),
                n_sections=int(a.obs.section_id.nunique()), n_subjects=int(a.obs.subject_id.nunique()),
                median_total_counts=float(np.median(a.obs.total_counts)), content_sha256=hc.hexdigest(),
                files={k: os.path.basename(v) for k, v in files.items()},
                checksums={os.path.basename(v): sha256_file(v) for v in files.values()},
                source=source, code_sha=code_sha(), seed=int(seed), seconds=round(time.time() - t0, 1))
    meta.update(extra or {})
    json.dump(meta, open(f"{outdir}/{u}.json.tmp", "w"), indent=1); os.replace(f"{outdir}/{u}.json.tmp", f"{outdir}/{u}.json")
    log(f"wrote {dataset}/{u}: {a.n_obs} obs x {a.n_vars} genes, pools={n_pools}, hs_frac={meta['human_symbol_mapped_fraction']}, {meta['seconds']}s")
    return meta

def is_done(outdir, unit):
    p = f"{outdir}/{safe(unit)}.json"
    if not os.path.exists(p): return False
    m = json.load(open(p))
    return m.get("code_sha") == code_sha() and all(os.path.exists(f"{outdir}/{f}") for f in m["files"].values())
