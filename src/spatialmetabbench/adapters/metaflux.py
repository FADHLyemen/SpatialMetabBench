"""METAFlux (c904a9c), bulk compute_flux per micropool (~10 spots; per pseudobulk for pseudobulk units).
benchmark-v2.0 mapping: the EXCHANGE flux of metabolite m - flux of METAFlux 'Exchange/demand reactions' with one non-zero S
entry (v > 0 secretion, v < 0 uptake), HMR id -> Human1 MAR -> its single Human1 metabolite (reference_maps/metaflux_exchange_map.tsv).
v1.2 used net production S.v, which is ~0 under METAFlux's S.v = 0 constraint (corrected in v2.0).
Pool-level fluxes are expanded to spots with the tool-input micropools table (or spot_to_pool.tsv.gz)."""
import os
from .._harness.common import split_ids
from ._common import read_table, entities_to_features, spot_expand, to_prediction_frame

def exchange_map(bundle):
    t = bundle.reference_map("metaflux_exchange_map")
    return {h: set(split_ids(m)) for h, m in zip(t.hmr_id, t.human1_met_id)}

def predict(output, bundle, section_id, micropools=None, spot_to_pool=None):
    flux = read_table(output).astype(float)                   # reactions (HMR) x pools
    mx = exchange_map(bundle)
    ex = [h for h in flux.index.astype(str) if h in mx]
    met = flux.loc[ex].T.copy()
    d = os.path.dirname(output)
    unit = section_id
    micropools = micropools or next((os.path.join(d, f) for f in os.listdir(d) if f.endswith(".micropools.tsv")), None)
    spot_to_pool = spot_to_pool or os.path.join(d, "spot_to_pool.tsv.gz")
    met = spot_expand(met, micropools, spot_to_pool)
    e_h1 = {n: mx.get(n, {n} if str(n).startswith("MAM") else set()) for n in met.columns.astype(str)}
    O = bundle.obs[bundle.obs.section_id == section_id]
    F = bundle.features[bundle.features.block == O.block.iloc[0]].reset_index(drop=True)
    P, cv = entities_to_features(met, e_h1, {}, F)
    return to_prediction_frame(P, section_id, O.obs_id.astype(str).values, F.feature_id)
