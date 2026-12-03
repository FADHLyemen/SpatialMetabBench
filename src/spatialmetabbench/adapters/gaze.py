"""GAZE 0.2.2 (e2467ff) + release v2026.11.11 (f8e6ecf), mode cohort: predicted metabolite nodes per spot.
Mapping: node HMDB ids directly; Human1 ids via Human-GEM HMDB and KEGG cross-references (gaze_nodes.tsv)."""
import os
import pandas as pd
from .._harness.common import split_ids
from ._common import read_table, entities_to_features, human1_xrefs, to_prediction_frame

def predict(output, bundle, section_id, nodes=None):
    g = read_table(output)
    nodes = nodes or os.path.join(os.path.dirname(output), "gaze_nodes.tsv")
    nd = pd.read_csv(nodes, sep="\t", index_col=0)
    g.columns = g.columns.astype(str); nd.index = nd.index.astype(str)
    hm2, kg2 = human1_xrefs(bundle)
    get = lambda n, col: set(split_ids(nd.loc[n, col])) if (n in nd.index and col in nd.columns) else set()
    from ._common import zcols  # noqa: F401  (z-scoring happens in entities_to_features)
    e_hm = {n: get(n, "hmdb_ids") for n in g.columns}
    e_h1 = {n: set().union(*[hm2.get(h, set()) for h in e_hm[n]], *[kg2.get(k, set()) for k in get(n, "kegg_ids")]) for n in g.columns}
    O = bundle.obs[bundle.obs.section_id == section_id]
    F = bundle.features[bundle.features.block == O.block.iloc[0]].reset_index(drop=True)
    P, cv = entities_to_features(g, e_h1, e_hm, F)
    return to_prediction_frame(P, section_id, O.obs_id.astype(str).values, F.feature_id)
