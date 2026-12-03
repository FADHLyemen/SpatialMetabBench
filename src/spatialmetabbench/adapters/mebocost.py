"""MEBOCOST 1.2.2 (kaifuchenlab/MEBOCOST 3e0be6f): metabolite presence estimate per spot, columns = HMDB ids.
Mapping: HMDB id directly, or via Human-GEM HMDB cross-references to Human1 ids."""
from ._common import read_table, entities_to_features, human1_xrefs, to_prediction_frame

def predict(output, bundle, section_id):
    Mt = read_table(output)                                  # obs x HMDB
    hm2 = human1_xrefs(bundle)[0]
    cols = Mt.columns.astype(str)
    e_hm = {n: {n} for n in cols}
    e_h1 = {n: set().union(*[hm2.get(h, set()) for h in e_hm[n]]) for n in cols}
    O = bundle.obs[bundle.obs.section_id == section_id]
    F = bundle.features[bundle.features.block == O.block.iloc[0]].reset_index(drop=True)
    P, cv = entities_to_features(Mt, e_h1, e_hm, F)
    return to_prediction_frame(P, section_id, O.obs_id.astype(str).values, F.feature_id)
