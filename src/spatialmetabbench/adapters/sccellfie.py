"""scCellFie (task_data v0.6.3): reaction activity per spot (<unit>_reactions.h5ad; needs `anndata`).
Metabolite m: MAX activity over the scCellFie reactions mapped (tool universe, else exact BiGG/Recon3D id) to the Human1
reactions producing m (prespecified producer_rxn_list). Not z-scored."""
import numpy as np, pandas as pd
from .._harness.common import split_ids
from ._common import to_prediction_frame, feature_ids

def predict(output, bundle, section_id):
    import anndata as ad
    a = ad.read_h5ad(output)
    X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    R = pd.DataFrame(X, index=a.obs_names.astype(str), columns=a.var_names.astype(str))
    rm = bundle.reference_map("sccellfie_reaction_map")
    er = {e: set(split_ids(m)) for e, m in zip(rm.sccellfie_rxn_id, rm.human1_rxn_ids)}
    mar2ent = {}
    for e, ms in er.items():
        if e not in R.columns: continue
        for m in ms: mar2ent.setdefault(m, set()).add(e)
    pr = bundle.reference_map("human1_producer_reactions")
    prod = {m: set(split_ids(x)) for m, x in zip(pr.human1_met_id, pr.producer_rxn_list)}
    O = bundle.obs[bundle.obs.section_id == section_id]
    F = bundle.features[bundle.features.block == O.block.iloc[0]].reset_index(drop=True)
    feats_h1, _ = feature_ids(F)
    cols = {}
    for fid, h1 in zip(F.feature_id, feats_h1):
        rx = set()
        for m in h1:
            if m in prod: rx |= prod[m]
        es = sorted(set().union(*[mar2ent.get(r, set()) for r in rx])) if rx else []
        if es:
            cols[fid] = R[es].astype(float).max(1)
    return to_prediction_frame(pd.DataFrame(cols, index=R.index), section_id, O.obs_id.astype(str).values, F.feature_id)
