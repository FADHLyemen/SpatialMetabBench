"""Baseline generators against the canonical baseline statistics."""
import numpy as np, pandas as pd, pytest
from conftest import record
from spatialmetabbench import baselines as BL
from spatialmetabbench.evaluate import section_scores

def test_matched_random_sets_identical(bundle):
    S = BL.matched_random_sets(bundle)
    ref = bundle.reference("random_sets_DESI_human")
    m = S.merge(ref, on=["block", "feature_id", "set_j"], how="outer", suffixes=("", "_ref"), indicator=True)
    assert (m._merge == "both").all() and (m.genes == m.genes_ref).all()

def test_random_set_msr_statistics(bundle, results_dir):
    """Regenerated per-set MSR statistics (step7_random_msr) for 3 features x 4 primary sections = canonical."""
    S = BL.matched_random_sets(bundle)
    feats = set(S.feature_id.unique()[:3])
    RS = BL.random_set_section_stats(bundle, features=feats, sections={"BC_515_Section_1", "BC_525", "LC_170", "LC_276"}, sets=S)
    can = bundle.reference("canonical_random_msr").assign(feature_id=lambda d: d.feature_id.astype(str))
    m = RS.merge(can, on=["section_id", "feature_id", "set_j"], suffixes=("", "_c"))
    assert len(m) == len(RS) > 0
    rows = []
    for c in ["rho", "var_null", "prho", "pp_one", "pvar_null"]:
        d = float(np.nanmax(np.abs(m[c] - m[c + "_c"])))
        rows.append(dict(tool="random_sets", level="section", column=c, n=len(m), max_abs_diff=d, nan_mismatch=0))
        assert d == 0.0 if c == "pp_one" else d <= 1e-10
    record(results_dir, "reproduction_detail.tsv", rows)

def test_producer_enzymes(bundle, results_dir):
    """B-enzyme_producers predictions reproduce canonical rho / partial rho exactly. (Canonical MSR p-values of this baseline
    used the 8-MKL-thread eigenbasis of bm_within; evaluate() therefore uses the shipped canonical rows as comparator.)"""
    S = section_scores(BL.producer_enzymes(bundle), bundle, "producer_enzymes")
    can = bundle.reference("canonical_section_baselines")
    can = can[can.method == "B-enzyme_producers"].assign(feature_id=lambda d: d.feature_id.astype(str))
    m = S.merge(can, on=["section_id", "feature_id"], suffixes=("", "_c"))
    assert len(m) == len(can)
    rows = []
    for c in ["rho", "prho"]:
        d = float(np.nanmax(np.abs(m[c] - m[c + "_c"])))
        rows.append(dict(tool="producer_enzymes", level="section", column=c, n=len(m), max_abs_diff=d, nan_mismatch=0))
        assert d <= 1e-10
    record(results_dir, "reproduction_detail.tsv", rows)

def test_coordinates_only(bundle, results_dir):
    """POST-HOC coordinates-only ridge (baselines_v2 'B2-coords'). Exact on the canonical MKL build; on other BLAS the float32
    eigendecomposition inside the ridge differs at round-off level, so rho is checked to 1e-4 and MSR p to 2 surrogates."""
    S = section_scores(BL.coordinates_only(bundle), bundle, "coords")
    can = bundle.reference("canonical_baselines_v2_section")
    can = can[can.method == "B2-coords"].assign(feature_id=lambda d: d.feature_id.astype(str))
    m = S.merge(can, on=["section_id", "feature_id"], suffixes=("", "_c"))
    assert len(m) == len(can)
    rows = []
    for c, tol in [("rho", 1e-4), ("prho", 1e-4), ("p_one", 2.5 / 1001), ("pp_one", 2.5 / 1001)]:
        d = float(np.nanmax(np.abs(m[c] - m[c + "_c"])))
        rows.append(dict(tool="coordinates_only", level="section", column=c, n=len(m), max_abs_diff=d, nan_mismatch=0))
        assert d <= tol
    record(results_dir, "reproduction_detail.tsv", rows)

def test_folds_match_canonical(bundle):
    F = BL.folds_table(bundle)
    can = bundle.reference("canonical_folds")
    assert F[["fold", "flag", "n_test", "n_train", "test_sections", "train_sections"]].astype(str).values.tolist() == \
           can[["fold", "flag", "n_test", "n_train", "test_sections", "train_sections"]].astype(str).values.tolist()
