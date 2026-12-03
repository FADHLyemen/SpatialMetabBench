"""Tool adapters: raw output of a benchmarked tool for one section -> feature-level prediction matrix for evaluate().

Each adapter reproduces the benchmark-v2.0 output->metabolite mapping (canonical code/benchmark/evaluate_tools.py):

  tool       output read                         metabolite-level prediction
  Compass    reactions.tsv (+ model.json.gz)      net potential: mean potential (-log(1+penalty)) of reactions producing m minus
                                                  of reactions consuming m (RECON2_mat model written by the run; transport excluded)
  scFEA      output/balance.csv                   metabolite balance (inflow - outflow), scFEA M168 metabolite -> Human1
  METAFlux   metaflux_flux.tsv.gz                 EXCHANGE flux of m (v > 0 secretion), v2.0 mapping; pools -> spots
  scCellFie  <unit>_reactions.h5ad                max reaction activity over Human1 reactions producing m (not z-scored)
  MEBOCOST   <unit>.mebocost_met.tsv.gz           metabolite presence estimate (HMDB columns)
  MGFEA      metabolite.csv.gz                    metabolite state
  GAZE       <unit>.gaze_pred.tsv.gz + gaze_nodes predicted metabolite nodes (HMDB / KEGG ids)

All but scCellFie z-score each entity within the unit and average the entities matching a feature. Exact run commands,
versions and configurations: docs/adapters.md.
"""
from . import compass, scfea, metaflux, sccellfie, mebocost, mgfea, gaze

ADAPTERS = {"Compass": compass, "scFEA": scfea, "METAFlux": metaflux, "scCellFie": sccellfie, "MEBOCOST": mebocost,
            "MGFEA": mgfea, "GAZE": gaze}

def predict(tool, output, bundle, section_id, **kw):
    """Feature-level prediction rows (section_id, obs_id, features...) of `tool` for one bundle section."""
    from ..bundle import load_bundle
    return ADAPTERS[tool].predict(output, load_bundle(bundle), section_id, **kw)
