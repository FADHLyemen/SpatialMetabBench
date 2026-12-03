"""Compass (wagnerlab-berkeley/Compass 6084e47, package 1.0.0), RECON2_mat, lambda 0, Gurobi 12.0.1, run per micropool.
Reaction potential = -log(1 + penalty) (reactions.tsv, directed reactions x pools). Metabolite m: net = mean potential of
directed reactions producing m - mean potential of directed reactions consuming m (stoichiometry from the model.json.gz the
run wrote; metabolites on both sides, i.e. transport, are neither); RECON2 metabolite -> Human1 ids (tool universe)."""
import os, re, gzip, json, glob
import numpy as np, pandas as pd
from ._common import read_table, entities_to_features, tool_entity_mets, spot_expand, to_prediction_frame

def compass_model(run_dir, model=None):
    mp = ([model] if model else []) or glob.glob(f"{run_dir}/model.json.gz") or sorted(glob.glob(f"{run_dir}/chunks/*/model.json.gz")) or \
         glob.glob(os.path.join(os.path.dirname(os.path.dirname(run_dir)), "_reference", "model.json.gz"))
    if not mp:
        return None
    with gzip.open(mp[0], "rt") as fh:
        m = json.load(fh)
    strip = lambda x: re.sub(r"\[[a-z]+\]$", "", x)
    out = {}
    for rid, r in m["reactions"].items():
        prod = {strip(k) for k, v in (r.get("products") or {}).items() if v}
        cons = {strip(k) for k, v in (r.get("reactants") or {}).items() if v}
        out[rid] = (prod - cons, cons - prod)
    return out

def metabolite_scores(path, model=None):
    pen = read_table(path).astype(float)
    pot = (-np.log1p(pen)).T
    st = compass_model(os.path.dirname(path), model)
    if st is None:
        raise FileNotFoundError("Compass model.json.gz not found next to reactions.tsv (pass model=...)")
    prod, cons = {}, {}
    for j, rid in enumerate(pot.columns.astype(str)):
        if rid not in st: continue
        p, c = st[rid]
        for m_ in p: prod.setdefault(m_, []).append(j)
        for m_ in c: cons.setdefault(m_, []).append(j)
    P = pot.values
    out = {}
    for m_ in sorted(set(prod) | set(cons)):
        a = P[:, prod[m_]].mean(1) if m_ in prod else np.zeros(P.shape[0])
        b = P[:, cons[m_]].mean(1) if m_ in cons else np.zeros(P.shape[0])
        out[m_] = a - b
    return pd.DataFrame(out, index=pot.index)

def predict(output, bundle, section_id, micropools=None, model=None):
    met = spot_expand(metabolite_scores(output, model), micropools)
    em = tool_entity_mets(bundle, "Compass", "RECON2")
    e_h1 = {n: em.get(n, set()) for n in met.columns.astype(str)}
    O = bundle.obs[bundle.obs.section_id == section_id]
    F = bundle.features[bundle.features.block == O.block.iloc[0]].reset_index(drop=True)
    P, cv = entities_to_features(met, e_h1, {}, F)
    return to_prediction_frame(P, section_id, O.obs_id.astype(str).values, F.feature_id)
