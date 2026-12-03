"""Prediction matrices submitted for evaluation.

Format: one row per spot, columns ``section_id``, ``obs_id`` and one column per predicted entity. Entities are either
  * bundle feature ids (``feature``; e.g. ``mz_303.23225``) - used as given (the tools' feature-level matrices), or
  * metabolite identifiers - ``human1`` (Human-GEM ``MAM01362``; compartment suffix ignored) or ``hmdb`` (``HMDB0000122``).
    They are mapped to MSI features exactly as the benchmark mapped tool outputs: within each section every entity is
    z-scored over the submitted spots, and a feature's prediction is the mean z-score of all entities whose ids
    intersect the feature's candidate ids (Human1 ids directly; HMDB ids directly or via Human-GEM HMDB cross-references).
Larger values must mean higher predicted abundance (the benchmark's expected sign is +).
Accepted files: .tsv/.tsv.gz/.csv/.csv.gz/.parquet."""
import os, re
import numpy as np, pandas as pd
from .adapters._common import entities_to_features, human1_xrefs

ID_TYPES = ("feature", "human1", "hmdb")

def read_predictions(path):
    p = str(path)
    if p.endswith(".parquet"):
        D = pd.read_parquet(p)
    elif p.endswith(".csv") or p.endswith(".csv.gz"):
        D = pd.read_csv(p)
    else:
        D = pd.read_csv(p, sep="\t")
    return D

def detect_id_type(cols, bundle):
    cols = [str(c) for c in cols]
    fids = set(bundle.features.feature_id)
    n_f = sum(c in fids for c in cols)
    n_h1 = sum(bool(re.fullmatch(r"MAM\d{5}[a-z]?", c)) for c in cols)
    n_hm = sum(bool(re.fullmatch(r"HMDB\d{5,7}", c)) for c in cols)
    best = max([("feature", n_f), ("human1", n_h1), ("hmdb", n_hm)], key=lambda t: t[1])
    if best[1] == 0:
        raise ValueError("cannot recognise prediction columns: expected bundle feature ids, Human1 (MAMxxxxx) or HMDB ids")
    return best[0]

def validate(D, bundle):
    if not {"section_id", "obs_id"} <= set(D.columns):
        raise ValueError("prediction matrix needs columns 'section_id' and 'obs_id'")
    D = D.copy()
    D["section_id"] = D.section_id.astype(str); D["obs_id"] = D.obs_id.astype(str)
    if D.duplicated(["section_id", "obs_id"]).any():
        raise ValueError("duplicated (section_id, obs_id) rows in the prediction matrix")
    unknown = set(D.section_id) - set(bundle.sections)
    if unknown:
        raise ValueError(f"sections not in bundle {bundle.dataset_id}: {sorted(unknown)[:5]}")
    O = bundle.obs.assign(obs_id=bundle.obs.obs_id.astype(str))
    known = set(zip(O.section_id, O.obs_id))
    n_unknown = sum((s, o) not in known for s, o in zip(D.section_id, D.obs_id))
    if n_unknown:
        raise ValueError(f"{n_unknown} rows with obs_id not in the bundle (spots must be the bundle's target spots)")
    return D

def to_feature_matrix(D, bundle, id_type="auto"):
    """Return (feature-level prediction frame, id_type, coverage table)."""
    D = validate(D, bundle)
    ent = [c for c in D.columns if c not in ("section_id", "obs_id")]
    if id_type == "auto":
        id_type = detect_id_type(ent, bundle)
    if id_type not in ID_TYPES:
        raise ValueError(f"id_type must be one of {ID_TYPES} or 'auto'")
    F = bundle.features
    if id_type == "feature":
        keep = [c for c in ent if c in set(F.feature_id)]
        out = D[["section_id", "obs_id"] + keep].copy()
        cov = pd.DataFrame({"feature_id": keep, "n_entities": 1})
        return out, id_type, cov
    hm2h1, _ = human1_xrefs(bundle)
    if id_type == "human1":
        e_h1 = {e: {re.sub(r"(MAM\d{5})[a-z]$", r"\1", e)} for e in ent}; e_hm = {}
    else:
        e_hm = {e: {e} for e in ent}; e_h1 = {e: set(hm2h1.get(e, set())) for e in ent}
    parts, covs = [], []
    for sec, g in D.groupby("section_id", sort=False):
        block = bundle.obs.loc[bundle.obs.section_id == sec, "block"].iloc[0]
        Fb = F[F.block == block].reset_index(drop=True)
        Mt = g.set_index("obs_id")[ent]
        P, cv = entities_to_features(Mt, e_h1, e_hm, Fb)
        P.insert(0, "obs_id", P.index.astype(str)); P.insert(0, "section_id", sec)
        parts.append(P.reset_index(drop=True))
        covs.append(pd.DataFrame({"section_id": sec, "feature_id": cv.index, "n_entities": cv.values}))
    out = pd.concat(parts, ignore_index=True)
    return out, id_type, pd.concat(covs, ignore_index=True)
