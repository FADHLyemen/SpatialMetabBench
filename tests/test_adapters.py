"""Tool adapters reproduce the canonical feature-level predictions from raw tool outputs."""
import glob, os
import numpy as np, pandas as pd, pytest
from spatialmetabbench import adapters as AD
from spatialmetabbench.predictions import to_feature_matrix

def _cmp(A, ex, sec):
    E = ex[ex.section_id == sec].reset_index(drop=True)
    cols = [c for c in E.columns if c not in ("section_id", "obs_id") and np.isfinite(E[c].values).any()]
    assert (A.obs_id.values == E.obs_id.values).all()
    a = A.reindex(columns=cols).values.astype(float); b = E[cols].values.astype(float)
    assert (np.isnan(a) == np.isnan(b)).all()
    return float(np.nanmax(np.abs(a - b))) if np.isfinite(a).any() else 0.0

@pytest.mark.parametrize("tool,pattern", [("MEBOCOST", "*.mebocost_met.tsv.gz"), ("GAZE", "*.gaze_pred.tsv.gz"), ("METAFlux", "metaflux_flux.tsv.gz")])
def test_adapter_reproduces_canonical(bundle, tool, pattern):
    ex = bundle.example_prediction(tool)
    files = sorted(glob.glob(os.path.join(bundle.path, "example_raw", tool.lower(), "*", pattern)))
    assert files, "no raw example outputs"
    for f in files:
        sec = os.path.basename(os.path.dirname(f))
        A = AD.predict(tool, f, bundle, sec)
        assert _cmp(A, ex, sec) <= 1e-12

def test_generic_hmdb_submission_equals_mebocost(bundle):
    """A metabolite-level (HMDB) submission is mapped to features exactly like the benchmark mapped MEBOCOST."""
    parts = []
    for f in sorted(glob.glob(os.path.join(bundle.path, "example_raw", "mebocost", "*", "*.tsv.gz"))):
        sec = os.path.basename(os.path.dirname(f))
        r = pd.read_csv(f, sep="\t", index_col=0); r.index = r.index.astype(str)
        r = r.reindex(bundle.obs[bundle.obs.section_id == sec].obs_id.astype(str))
        r.insert(0, "obs_id", r.index); r.insert(0, "section_id", sec); parts.append(r.reset_index(drop=True))
    Pf, id_type, cov = to_feature_matrix(pd.concat(parts, ignore_index=True), bundle)
    assert id_type == "hmdb"
    ex = bundle.example_prediction("MEBOCOST")
    Pf = Pf.set_index(["section_id", "obs_id"]).reindex(pd.MultiIndex.from_frame(ex[["section_id", "obs_id"]]))
    cols = [c for c in ex.columns if c not in ("section_id", "obs_id")]
    assert sorted(Pf.columns) == sorted(cols)
    assert float(np.nanmax(np.abs(Pf[cols].values - ex[cols].values))) == 0.0
