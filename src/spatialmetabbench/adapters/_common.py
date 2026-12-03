"""Entity -> MSI-feature mapping shared by all adapters (canonical code/benchmark/evaluate_tools.py, benchmark-v2.0).

A feature (MSI ion) maps to every tool entity whose Human1 metabolite ids (or HMDB ids) intersect the feature's candidate
ids; with > 1 entity the prediction is the mean of the entities' within-unit z-scores (z over all rows of the unit).
Features a tool cannot output are 'not covered', never imputed."""
import os, re
import numpy as np, pandas as pd
from .._harness.common import split_ids

def read_table(path):
    if path.endswith(".csv") or path.endswith(".csv.gz"):
        return pd.read_csv(path, index_col=0)
    return pd.read_csv(path, sep="\t", index_col=0)

def zcols(df):
    v = df.astype(float)
    sd = v.std(0).replace(0, np.nan)
    return (v - v.mean(0)) / sd

def feature_ids(F):
    """Per feature: (Human1 ids incl. mouse1, HMDB ids) as in evaluate_tools.feature_predictions."""
    feats_h1 = [set(split_ids(a)) | set(split_ids(b)) for a, b in zip(F.human1_met_ids, F.get("mouse1_met_ids", pd.Series("", index=F.index)))]
    feats_hm = [set(split_ids(a)) for a in F.hmdb_ids]
    return feats_h1, feats_hm

def entities_to_features(Mt, e_h1, e_hm, F):
    """Mt: obs x entity values (one unit); e_h1 / e_hm: entity -> set of Human1 / HMDB ids; F: bundle features (one block).
    Returns (obs x feature DataFrame, Series feature -> n entities)."""
    Mt = Mt.copy(); Mt.columns = Mt.columns.astype(str)
    Z = zcols(Mt)
    feats_h1, feats_hm = feature_ids(F)
    cols, cover = {}, {}
    for fid, h1, hm in zip(F.feature_id, feats_h1, feats_hm):
        es = [n for n in Z.columns if (e_h1.get(n, set()) & h1) or (e_hm.get(n, set()) & hm)]
        if es:
            cols[fid] = Z[es].mean(1); cover[fid] = len(es)
    return pd.DataFrame(cols), pd.Series(cover, dtype=float)

def human1_xrefs(bundle):
    """(HMDB -> Human1 ids, KEGG -> Human1 ids) from Human-GEM metabolites (reference_maps/human1_metabolite_xrefs.tsv)."""
    h = bundle.reference_map("human1_metabolite_xrefs")
    hm, kg = {}, {}
    for m, a, b in zip(h.human1_met_id, h.hmdb, h.kegg):
        for x in split_ids(a): hm.setdefault(x, set()).add(m)
        for x in split_ids(b): kg.setdefault(x, set()).add(m)
    return hm, kg

def tool_entity_mets(bundle, tool, model_filter=None):
    """tool entity id -> set of Human1 metabolite ids (benchmark tool universe, metabolite entities)."""
    t = bundle.reference_map("tool_metabolite_entities")
    t = t[t.tool == tool]
    if model_filter:
        t = t[t.model_or_db.astype(str).str.contains(model_filter, regex=False)]
    out = {}
    for e, m in zip(t.tool_entity_id.astype(str), t.mapped_human1_met_ids):
        s = set(split_ids(m))
        if s: out.setdefault(e, set()).update(s)
    return out

def spot_expand(df, micropools=None, spot_to_pool=None):
    """Map pool-level outputs (Compass cluster_k / METAFlux pools) to spots (canonical evaluate_tools.spot_expand).
    micropools: path of the tool-input <unit>.micropools.tsv; spot_to_pool: path of METAFlux spot_to_pool.tsv.gz."""
    idx = pd.Index(df.index.astype(str))
    if idx.str.startswith("cluster_").all() and micropools and os.path.exists(micropools):
        mp = pd.read_csv(micropools, sep="\t")
        sc = next(c for c in mp.columns if "spot" in c.lower() or "obs" in c.lower() or c == mp.columns[0])
        pc = next(c for c in mp.columns if c != sc and ("pool" in c.lower() or "cluster" in c.lower()))
        lab = mp[pc].astype(str)
        lab = np.where(lab.str.startswith("cluster_"), lab, "cluster_" + lab)
        m = pd.Series(lab, index=mp[sc].astype(str).values)
        if not set(m.values) & set(idx):
            return df
        return df.reindex(m.values).set_axis(m.index, axis=0)
    if spot_to_pool and os.path.exists(spot_to_pool):
        s = pd.read_csv(spot_to_pool, sep="\t", index_col=0)
        return df.reindex(s["pool"].astype(str).values).set_axis(s.index.astype(str), axis=0)
    return df

def to_prediction_frame(P, section_id, obs_ids, feature_order):
    """Reindex an obs x feature frame to the bundle spots of a section -> rows (section_id, obs_id, features...)."""
    P = P.reindex(pd.Index(obs_ids).astype(str))
    keep = [f for f in feature_order if f in P.columns]
    out = P[keep].astype(np.float64).reset_index(drop=True)
    out.insert(0, "obs_id", list(obs_ids)); out.insert(0, "section_id", section_id)
    return out
