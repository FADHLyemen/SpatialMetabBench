#!/usr/bin/env python
"""Dataset/unit definitions for the Step 6 shared tool inputs (analysis plan v0.2, section B). See ti_common.py."""
import os, sys, json, glob, tarfile, argparse
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ti_common import *

def rz(p): return ad.read_zarr(p)

def obsm_frames(a, keys):
    out = {}
    for k in keys:
        if k in a.obsm:
            cols = a.uns.get(f"{k}_columns", None)
            M = np.asarray(a.obsm[k])
            out[k] = pd.DataFrame(M, index=None, columns=[str(c) for c in cols] if cols is not None and len(cols) == M.shape[1] else [f"{k}_{i}" for i in range(M.shape[1])])
    return out

def _attach_frames(a, frames):
    for k, df in frames.items():
        orig = [str(c) for c in df.columns]
        df = df.copy(); df.index = a.obs_names
        df.columns = ad.utils.make_index_unique(pd.Index([c.replace("/", "_") for c in orig]))
        a.obsm[k] = df; a.uns[f"{k}_original_columns"] = orig

def split_sections(A, dataset, species, kind, source, obsm_keys=(), units=None):
    for sec in sorted(A.obs.section_id.astype(str).unique()):
        if units and safe(sec) not in units: continue
        b = A[A.obs.section_id.astype(str) == sec]
        frames = obsm_frames(b, obsm_keys)
        obs = finish_obs(b.obs, dataset, sec)
        ens = b.var["gene_ids"].values if "gene_ids" in b.var.columns else None
        u = make_unit(b.X, obs, b.var_names, ens, species, dataset, sec, kind, uns={"source_table": source})
        keep = obs.index.isin(u.obs_names)
        frames = {k: v[keep] for k, v in frames.items()}; _attach_frames(u, frames)
        if "spatial_um" in b.obsm: u.obsm["spatial_um"] = np.asarray(b.obsm["spatial_um"], dtype=np.float64)[keep]
        else: u.obsm["spatial_um"] = u.obs[["x_um", "y_um"]].to_numpy(dtype=np.float64)
        yield sec, u, source

# ----------------------------------------------------------------------------------------------- datasets
def sma(units=None):
    z = f"{PROC}/sma_vicari2024/sma_vicari2024.zarr/tables"
    for t, sp_ in (("st_mouse", "mouse"), ("st_human", "human")):
        A = rz(f"{z}/{t}")
        yield from split_sections(A, "sma_vicari2024", sp_, "spots", f"sma_vicari2024.zarr/tables/{t}",
                                  obsm_keys=[k for k in A.obsm if k.startswith("deconv")], units=units)

def godfrey(units=None):
    A = rz(f"{PROC}/desi_visium_godfrey2025/desi_visium_godfrey2025.zarr/tables/st"); A.layers.clear()
    yield from split_sections(A, "desi_visium_godfrey2025", "human", "spots", "desi_visium_godfrey2025.zarr/tables/st", units=units)

def openfish(units=None):
    for z in sorted(glob.glob(f"{PROC}/openfish_li2026/sections/*.zarr")):
        sec = os.path.basename(z)[:-5]
        if units and safe(sec) not in units: continue
        A = rz(f"{z}/tables/st_cells")
        yield from split_sections(A, "openfish_li2026", "mouse", "cells", f"openfish_li2026/sections/{sec}.zarr/tables/st_cells")

def magpie(units=None):
    z = f"{PROC}/williams2026_magpie_lung/williams2026_magpie_lung.zarr/tables"
    for t in sorted(x for x in os.listdir(z) if x.startswith("st_")):
        if units and safe(t[3:]) not in units: continue
        A = rz(f"{z}/{t}")
        yield from split_sections(A, "williams2026_magpie_lung", "mouse", "spots", f"williams2026_magpie_lung.zarr/tables/{t}", obsm_keys=["cell2location_abundance"])

def ccrcc(units=None):
    z = f"{PROC}/hu2024_ccrcc/hu2024_ccrcc.zarr/tables"
    for t in sorted(x for x in os.listdir(z) if x.startswith("st_")):
        A = rz(f"{z}/{t}")
        if units and safe(A.obs.section_id.iloc[0]) not in units: continue
        yield from split_sections(A, "hu2024_ccrcc", "human", "spots", f"hu2024_ccrcc.zarr/tables/{t}")

def smint(units=None):
    z = f"{PROC}/kriel2026_smint_glioma/kriel2026_smint_glioma.zarr/tables"
    A = rz(f"{z}/st_P1_xenium")
    rv = read_var_zarr(f"{z}/st_P1_xenium_raw")
    A.var["gene_ids"] = [rv["gene_ids"].get(g, "") if g in rv.index else "" for g in A.var_names]
    yield from split_sections(A, "kriel2026_smint_glioma", "human", "cells",
                              "kriel2026_smint_glioma.zarr/tables/st_P1_xenium (author SMINT segmentation; paired with Ven2C MSI author cell aggregate)", units=units)

def kpmp_selection():
    """Visium sections of participants with Visium + KPMP spatial metabolomics or lipidomics MSI (region_level_matching.tsv; section metadata only)."""
    rows = []
    for m in ("kpmp_spatial_metabolomics", "kpmp_spatial_lipidomics"):
        t = pd.read_csv(f"{PROC}/{m}/region_level_matching.tsv", sep="\t", usecols=["subject_id", "visium_section", "disease_group"]).drop_duplicates()
        t["msi"] = m.replace("kpmp_spatial_", ""); rows.append(t)
    T = pd.concat(rows)
    S = T.groupby("subject_id").agg(msi=("msi", lambda s: "+".join(sorted(set(s)))), disease_group=("disease_group", "first")).reset_index()
    vs = pd.read_csv(f"{PROC}/kpmp_visium/visium_sections.tsv", sep="\t")
    sel = vs[vs.subject_id.isin(S.subject_id)].merge(S[["subject_id", "msi"]], on="subject_id")
    return sel.sort_values("section_id").reset_index(drop=True)

def kpmp(units=None, collect=None):
    sel = kpmp_selection()
    lab = pd.read_parquet(f"{PROC}/kpmp_regions/visium_region_labels.parquet")
    lab = lab.set_index("barcode")
    labcols = ["compartment", "compartment_fine", "zone", "step2_domain", "frac_glom", "frac_pt", "frac_distal_collecting",
               "frac_interstitium_vessels", "frac_cortical", "frac_medullary"]
    for _, r in sel.iterrows():
        sec = r.section_id
        if units and safe(sec) not in units and collect is None: continue
        A = ad.read_h5ad(f"{PROC}/kpmp_visium/sections/{sec}.h5ad")
        frames = obsm_frames(A, ["deconv_compartment", "deconv_l1", "deconv_l2"])
        obs = A.obs.copy()
        L = lab.reindex(obs.index.astype(str))
        miss = int(L.compartment.isna().sum())
        for c in labcols:
            v = L[c]
            obs["kpmp_region_" + c] = v.astype(object).values if v.dtype.name in ("category", "object") else v.values
        obs["kpmp_region_compartment"] = obs["kpmp_region_compartment"].fillna("no_label")
        obs["msi_modalities"] = r.msi
        obs = finish_obs(obs, "kpmp_visium", sec, prefix_ids=False)
        u = make_unit(A.X, obs, A.var_names, A.var["gene_ids"].values, "human", "kpmp_visium", sec, "spots",
                      uns={"source_table": f"kpmp_visium/sections/{sec}.h5ad", "kpmp_region_labels": "kpmp_regions/visium_region_labels.parquet",
                           "n_spots_without_region_label": miss})
        keep = obs.index.isin(u.obs_names); _attach_frames(u, {k: v[keep] for k, v in frames.items()})
        u.obsm["spatial_um"] = u.obs[["x_um", "y_um"]].to_numpy(dtype=np.float64)
        if collect is not None: collect.append((sec, u.obs[["subject_id", "disease_group", "kpmp_region_compartment"]].copy(), u.X, list(u.var_names), u.var["ensembl_id"].values))
        if units and safe(sec) not in units: continue
        yield sec, u, f"kpmp_visium/sections/{sec}.h5ad + kpmp_regions/visium_region_labels.parquet"

def kpmp_pseudobulk(collected):
    """participant x compartment pseudobulk (raw count sums): compartment in {all, proximal_tubule, non_proximal, mixed}."""
    genes = collected[0][3]; assert all(c[3] == genes for c in collected)
    rows, mats = [], []
    by_sub = {}
    for sec, o, X, g, e in collected: by_sub.setdefault(o.subject_id.iloc[0], []).append((sec, o, X))
    for sub in sorted(by_sub):
        parts = by_sub[sub]
        O = pd.concat([p[1] for p in parts]); X = sp.vstack([p[2] for p in parts]).tocsr()
        for comp in ("all", "proximal_tubule", "non_proximal", "mixed"):
            m = np.ones(len(O), bool) if comp == "all" else (O.kpmp_region_compartment.values == comp)
            if m.sum() == 0: continue
            mats.append(sp.csr_matrix(X[m].sum(0))); rows.append(dict(spot_id=f"{sub}|{comp}", subject_id=sub, disease_group=O.disease_group.iloc[0],
                        condition=O.disease_group.iloc[0], region_or_domain=comp, domain_source="kpmp_regions (Visium deconvolution compartment)",
                        section_id="+".join(p[0] for p in parts), n_spots=int(m.sum())))
    obs = pd.DataFrame(rows).set_index("spot_id")
    obs = finish_obs(obs, "kpmp_visium", "pseudobulk", prefix_ids=False)
    u = make_unit(sp.vstack(mats), obs, genes, collected[0][4], "human", "kpmp_visium", "participant_compartment_pseudobulk", "pseudobulk",
                  uns={"source_table": "sum of exported KPMP Visium unit counts by participant x kpmp_region_compartment"})
    return u

def ransick_raw_counts():
    """Integer UMI counts for the authors' final cells. Until the 2026-11-25 Step 2 fix the harmonised h5ad X (GSE129798 *_DGE_final) was log1p(CP10k)
    (expm1 row sums = 1e4), so counts are taken from GSE129798_Mouse_Adult_DGE.tar.gz (all cells, raw DGE) and checked."""
    import scipy.io as sio
    raw = f"{RAW}/kidney_regional_scrna_ransick2019/GSE129798_Mouse_Adult_DGE.tar.gz"
    with tarfile.open(raw) as t:
        rd = lambda n: [l.decode().strip().strip('"') for l in t.extractfile(n).read().splitlines() if l.strip()]
        bc = rd("Mouse_Adult_DGE/barcodes.tsv"); genes = [g.split("\t")[0].strip('"') for g in rd("Mouse_Adult_DGE/genes.tsv")]
        M = sio.mmread(t.extractfile("Mouse_Adult_DGE/matrix.mtx"))  # COO
    def fit(lst, n):
        if len(lst) == n: return lst
        if len(lst) == n + 1: return lst[1:]
        raise ValueError(f"{len(lst)} vs {n}")
    if M.shape[0] in (len(genes), len(genes) - 1) and M.shape[1] in (len(bc), len(bc) - 1):
        genes = fit(genes, M.shape[0]); bc = fit(bc, M.shape[1]); M = M.T.tocsr()
    else:
        genes = fit(genes, M.shape[1]); bc = fit(bc, M.shape[0]); M = M.tocsr()
    return M, pd.Index(bc), pd.Index(genes), raw

def ransick(units=None, collect=None):
    H = ad.read_h5ad(f"{PROC}/kidney_regional_scrna_ransick2019/kidney_regional_scrna_ransick2019.h5ad", backed="r")
    M, bc, genes, raw = ransick_raw_counts()
    pos = bc.get_indexer(H.obs_names)
    nmiss = int((pos < 0).sum()); log(f"ransick: raw DGE {M.shape} nnz {M.nnz}, final cells {H.n_obs}, unmatched {nmiss}")
    if nmiss: raise ValueError(f"ransick: {nmiss} final barcodes not in raw DGE")
    R = M[pos].astype(np.float32); del M
    check_integer(R, "ransick raw DGE")
    # validation: expm1(final) == raw / rowsum * 1e4 ?
    gpos = genes.get_indexer(H.var_names); ok = gpos >= 0
    # since the 2026-11-25 Step 2 fix (benchmark-v1.2) X holds raw counts and the author log1p(CP10k) values are a layer
    E = (H.layers["log1p_cp10k_author"] if "log1p_cp10k_author" in H.layers else H.X)[:3000]
    E = np.expm1(E.toarray() if hasattr(E, "toarray") else np.asarray(E))
    Rs = R[:3000].toarray()
    v_all = Rs[:, gpos[ok]] / Rs.sum(1, keepdims=True) * 1e4
    v_fin = Rs[:, gpos[ok]] / Rs[:, gpos[ok]].sum(1, keepdims=True) * 1e4
    err_all = float(np.max(np.abs(v_all - E[:, ok]))); err_fin = float(np.max(np.abs(v_fin - E[:, ok])))
    log(f"ransick validation on 3000 cells: max|CP10k(raw, all genes) - expm1(final)| = {err_all:.4g}; using final genes only = {err_fin:.4g}; final genes found in raw {ok.sum()}/{len(ok)}")
    if min(err_all, err_fin) > 1.0:  # > 1 CP10k unit -> not the same cells/normalisation
        raise ValueError("ransick: raw DGE does not reproduce the final normalised matrix")
    val = dict(ransick_validation_max_abs_cp10k_diff_allgenes=err_all, ransick_validation_max_abs_cp10k_diff_finalgenes=err_fin,
               ransick_final_genes_in_raw=int(ok.sum()), ransick_raw_genes=int(len(genes)))
    HO = H.obs.copy(); HO["region_or_domain"] = HO.region_or_domain.astype(str)
    src = f"counts: data/raw/kidney_regional_scrna_ransick2019/GSE129798_Mouse_Adult_DGE.tar.gz (raw DGE) rows = final cells of kidney_regional_scrna_ransick2019.h5ad; labels from the harmonised h5ad"
    for sec in sorted(HO.section_id.astype(str).unique()):
        m = (HO.section_id.astype(str) == sec).values
        if collect is not None: collect.append((HO[m], R[m]))
        if units and safe(sec) not in units: continue
        obs = finish_obs(HO[m], "kidney_regional_scrna_ransick2019", sec, prefix_ids=False)
        u = make_unit(R[m], obs, genes, None, "mouse", "kidney_regional_scrna_ransick2019", sec, "cells", uns={"source_table": src, **val})
        yield sec, u, src
    if collect is not None: collect.append(("genes", genes, val, src))

def ransick_pseudobulk(collected):
    *parts, (_, genes, val, src) = collected
    O = pd.concat([p[0] for p in parts]); X = sp.vstack([p[1] for p in parts]).tocsr()
    grp = (O.subject_id.astype(str) + "|" + O.region_or_domain.astype(str)).values
    ks = sorted(set(grp)); idx = pd.Index(ks).get_indexer(grp)
    P = sp.csr_matrix((np.ones(len(grp)), (idx, np.arange(len(grp)))), shape=(len(ks), len(grp)))
    obs = pd.DataFrame(index=ks); obs["subject_id"] = [k.split("|")[0] for k in ks]; obs["region_or_domain"] = [k.split("|")[1] for k in ks]
    obs["n_cells"] = np.asarray(P.sum(1)).ravel().astype(int); obs["condition"] = "healthy_adult_C57BL6J"; obs["domain_source"] = "author (dissection zone)"
    obs["section_id"] = [O.section_id[(O.subject_id.astype(str) == s) & (O.region_or_domain.astype(str) == r)].astype(str).iloc[0] for s, r in zip(obs.subject_id, obs.region_or_domain)]
    obs["sex"] = [O.sex[O.subject_id.astype(str) == s].astype(str).iloc[0] for s in obs.subject_id]
    obs = finish_obs(obs, "kidney_regional_scrna_ransick2019", "pb", prefix_ids=False)
    return make_unit(P @ X, obs, genes, None, "mouse", "kidney_regional_scrna_ransick2019", "region_pseudobulk", "pseudobulk",
                     uns={"source_table": "sum of raw counts (" + src + ") by animal x zone", **val})

def humphreys(units=None, collect=None):
    vs = pd.read_csv(f"{PROC}/kidney_iri_visium_xenium_humphreys2025/visium_sections.tsv", sep="\t")
    for sec in vs.section_id:
        A = ad.read_h5ad(f"{PROC}/kidney_iri_visium_xenium_humphreys2025/visium/{sec}.h5ad")
        frames = obsm_frames(A, ["celltype_proportions"])
        if "celltype_proportions" in frames and "celltype_proportions_names" in A.uns:
            frames["celltype_proportions"].columns = [str(c) for c in A.uns["celltype_proportions_names"]]
        obs = finish_obs(A.obs, "kidney_iri_visium_xenium_humphreys2025", sec)
        if collect is not None: collect.append((obs, A.X, list(A.var_names), A.var["gene_ids"].values))
        if units and safe(sec) not in units: continue
        u = make_unit(A.X, obs, A.var_names, A.var["gene_ids"].values, "mouse", "kidney_iri_visium_xenium_humphreys2025", sec, "spots",
                      uns={"source_table": f"kidney_iri_visium_xenium_humphreys2025/visium/{sec}.h5ad"})
        keep = obs.index.isin(u.obs_names); _attach_frames(u, {k: v[keep] for k, v in frames.items()})
        u.obsm["spatial_um"] = u.obs[["x_um", "y_um"]].to_numpy(dtype=np.float64)
        yield sec, u, f"kidney_iri_visium_xenium_humphreys2025/visium/{sec}.h5ad"

def humphreys_pseudobulk(collected):
    genes = collected[0][2]; assert all(c[2] == genes for c in collected)
    rows, mats = [], []
    for obs, X, g, e in collected:
        sec = obs.section_id.iloc[0]
        for reg in sorted(obs.region_or_domain.unique()):
            m = (obs.region_or_domain == reg).values
            mats.append(sp.csr_matrix(X[m].sum(0))); rows.append(dict(spot_id=f"{sec}|{reg}", section_id=sec, subject_id=obs.subject_id.iloc[0],
                        condition=obs.condition.iloc[0], region_or_domain=reg, domain_source=obs.domain_source.iloc[0], n_spots=int(m.sum())))
    obs = finish_obs(pd.DataFrame(rows).set_index("spot_id"), "kidney_iri_visium_xenium_humphreys2025", "pb", prefix_ids=False)
    return make_unit(sp.vstack(mats), obs, genes, collected[0][3], "mouse", "kidney_iri_visium_xenium_humphreys2025", "region_pseudobulk", "pseudobulk",
                     uns={"source_table": "sum of Visium raw counts by section (timepoint) x region_or_domain"})

def li(units=None):
    P = ad.read_h5ad(f"{PROC}/kidney_regional_atlas_li2024/region_pseudobulk_rna.h5ad")
    cond = {}
    for f in sorted(glob.glob(f"{PROC}/kidney_regional_atlas_li2024/rna/GSM*.h5ad")):
        o = ad.read_h5ad(f, backed="r").obs
        for s, c, pc in o[["subject_id", "condition", "patient_category"]].astype(str).drop_duplicates().itertuples(index=False):
            cond[s] = (c, pc)
    src = "kidney_regional_atlas_li2024/region_pseudobulk_rna.h5ad (subject x region x cell type raw count sums)"
    o = P.obs.copy(); o["subject_id"] = o.subject_id.astype(str); o["region_or_domain"] = o.region.astype(str)
    o["condition"] = [cond.get(s, ("", ""))[0] for s in o.subject_id]; o["patient_category"] = [cond.get(s, ("", ""))[1] for s in o.subject_id]
    o["domain_source"] = "author (renal region of the sample)"; o["section_id"] = o.subject_id + "|" + o.region_or_domain
    o["cell_type"] = o.cell_type.astype(str)
    if not units or "region_celltype_pseudobulk" in units:
        obs = finish_obs(o.drop(columns=["region"]), "kidney_regional_atlas_li2024", "pb", prefix_ids=False)
        yield "region_celltype_pseudobulk", make_unit(P.X, obs, P.var_names, None, "human", "kidney_regional_atlas_li2024",
                                                       "region_celltype_pseudobulk", "pseudobulk", uns={"source_table": src}), src
    if not units or "region_pseudobulk" in units:
        grp = (o.subject_id + "|" + o.region_or_domain).values; ks = sorted(set(grp)); idx = pd.Index(ks).get_indexer(grp)
        G = sp.csr_matrix((np.ones(len(grp)), (idx, np.arange(len(grp)))), shape=(len(ks), len(grp)))
        ob = pd.DataFrame(index=ks); ob["subject_id"] = [k.split("|")[0] for k in ks]; ob["region_or_domain"] = [k.split("|")[1] for k in ks]
        ob["section_id"] = ks; ob["n_cells"] = np.asarray(G @ o.n_cells.values.reshape(-1, 1)).ravel().astype(int)
        ob["condition"] = [cond.get(s, ("", ""))[0] for s in ob.subject_id]; ob["patient_category"] = [cond.get(s, ("", ""))[1] for s in ob.subject_id]
        ob["domain_source"] = "author (renal region of the sample)"
        ob = finish_obs(ob, "kidney_regional_atlas_li2024", "pb", prefix_ids=False)
        yield "region_pseudobulk", make_unit(G @ P.X, ob, P.var_names, None, "human", "kidney_regional_atlas_li2024", "region_pseudobulk",
                                             "pseudobulk", uns={"source_table": src + " summed over cell types"}), src + " summed over cell types"

DATASETS = {"sma_vicari2024": sma, "desi_visium_godfrey2025": godfrey, "openfish_li2026": openfish, "williams2026_magpie_lung": magpie,
            "hu2024_ccrcc": ccrcc, "kriel2026_smint_glioma": smint, "kpmp_visium": kpmp, "kidney_regional_scrna_ransick2019": ransick,
            "kidney_iri_visium_xenium_humphreys2025": humphreys, "kidney_regional_atlas_li2024": li}
PSEUDO = {"kpmp_visium": ("participant_compartment_pseudobulk", kpmp_pseudobulk),
          "kidney_regional_scrna_ransick2019": ("region_pseudobulk", ransick_pseudobulk),
          "kidney_iri_visium_xenium_humphreys2025": ("region_pseudobulk", humphreys_pseudobulk)}

def kpmp_pilot_section():
    """Smallest KPMP Visium section (>= 500 spots) of a participant with metabolomics MSI and with both proximal_tubule and
    non_proximal present in both modalities with use_for_evaluation=True (kpmp_regions/participant_region_pairs.tsv)."""
    pr = pd.read_csv(f"{PROC}/kpmp_regions/participant_region_pairs.tsv", sep="\t")
    ok = pr[pr.region.isin(["proximal_tubule", "non_proximal"]) & pr.present_both & pr.use_for_evaluation]
    subs = ok.groupby("subject_id").region.nunique(); subs = set(subs[subs == 2].index)
    sel = kpmp_selection(); sel = sel[sel.subject_id.isin(subs) & sel.msi.str.contains("metabolomics") & (sel.n_spots >= 500)]
    sel = sel[~sel.subject_id.duplicated(keep=False)].sort_values(["n_spots", "section_id"])
    return sel.iloc[0]

def pilot_units():
    k = kpmp_pilot_section()
    return [("Visium mouse (SMA, same-section MSI)", "sma_vicari2024", "V11L12-109_A1", "smallest SMA mouse section (2,675 spots; FMP-10 MSI)"),
            ("Visium human (DESI-Visium Godfrey, same-section MSI)", "desi_visium_godfrey2025", "LC_170", "smallest Godfrey section (1,027 spots)"),
            ("Visium human kidney (KPMP, participant-level MSI)", "kpmp_visium", safe(k.section_id),
             f"smallest section >=500 spots of a participant with metabolomics MSI and PT + non-PT present in both modalities (subject {k.subject_id}, {k.disease_group}, {int(k.n_spots)} spots)"),
            ("scRNA region pseudobulk (Ransick mouse kidney)", "kidney_regional_scrna_ransick2019", "region_pseudobulk", "animal x zone pseudobulk (12 profiles)")]

def run_dataset(ds, out, seed, units=None, force=False):
    """units=None -> every unit of the dataset; else only the named units (safe names)."""
    outdir = f"{out}/{ds}"; os.makedirs(outdir, exist_ok=True)
    fn = DATASETS[ds]; metas = []
    pb_name = PSEUDO[ds][0] if ds in PSEUDO else None
    need_pb = bool(pb_name) and (units is None or pb_name in units) and (force or not is_done(outdir, pb_name))
    sec_units = None if units is None else [u for u in units if u != pb_name]
    if sec_units is not None and not sec_units and not need_pb:
        log(f"{ds}: requested units up to date"); return
    collected = [] if need_pb else None
    kw = {"collect": collected} if ds in PSEUDO else {}
    for unit, a, source in fn(units=(sec_units if sec_units else (["__none__"] if sec_units is not None else None)), **kw):
        if not force and is_done(outdir, unit): log(f"{ds}/{unit}: up to date, skipped"); continue
        metas.append(write_unit(a, outdir, ds, unit, seed, source))
    if need_pb:
        a = PSEUDO[ds][1](collected)
        metas.append(write_unit(a, outdir, ds, pb_name, seed, a.uns["source_table"]))
    log(f"{ds}: wrote {len(metas)} unit(s)")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset"); ap.add_argument("--out", required=True); ap.add_argument("--units", default=None)
    ap.add_argument("--seed", type=int, default=int(os.environ.get("SMB_SEED", 20261122))); ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--force", action="store_true"); ap.add_argument("--stamp", default=None)
    a = ap.parse_args()
    if a.pilot:
        P = pilot_units()
        for dtype, ds, unit, why in P: run_dataset(ds, a.out, a.seed, units=[unit], force=a.force)
        rows = []
        for dtype, ds, unit, why in P:
            m = json.load(open(f"{a.out}/{ds}/{unit}.json"))
            rows.append(dict(data_type=dtype, dataset=ds, unit=unit, path=f"{a.out}/{ds}/{m['files']['h5ad']}", n_spots=m["n_spots"],
                             n_genes=m["n_genes"], species=m["species"], unit_kind=m["unit_kind"], n_pools=m["n_pools"], reason=why))
        pd.DataFrame(rows).to_csv(f"{a.out}/PILOT.tsv", sep="\t", index=False); log("wrote PILOT.tsv")
    else:
        run_dataset(a.dataset, a.out, a.seed, units=a.units.split(",") if a.units else None, force=a.force)
    if a.stamp: open(a.stamp, "w").write(json.dumps(dict(code_sha=code_sha(), done=datetime.datetime.now().isoformat(timespec="seconds"))) + "\n")

if __name__ == "__main__":
    main()
