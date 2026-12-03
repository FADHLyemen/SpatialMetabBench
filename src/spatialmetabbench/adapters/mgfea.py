"""MGFEA (1c12a26 + STAGATE 48ce7f8), even pc_N wrapper fix: metabolite.csv(.gz) = metabolite state, MGFEA metabolite ids ->
Human1 ids (benchmark tool universe)."""
from ._common import read_table, entities_to_features, tool_entity_mets, to_prediction_frame

def predict(output, bundle, section_id):
    Mt = read_table(output)
    em = tool_entity_mets(bundle, "MGFEA")
    e_h1 = {n: em.get(n, set()) for n in Mt.columns.astype(str)}
    O = bundle.obs[bundle.obs.section_id == section_id]
    F = bundle.features[bundle.features.block == O.block.iloc[0]].reset_index(drop=True)
    P, cv = entities_to_features(Mt, e_h1, {}, F)
    return to_prediction_frame(P, section_id, O.obs_id.astype(str).values, F.feature_id)
