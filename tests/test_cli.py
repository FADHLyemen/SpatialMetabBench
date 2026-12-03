"""CLI end to end on the example bundle."""
import os, subprocess, sys
import pandas as pd

def test_cli_evaluate(bundle, tmp_path):
    pred = tmp_path / "gaze.tsv"
    bundle.example_prediction("GAZE").to_csv(pred, sep="\t", index=False, float_format="%.17g")
    out = tmp_path / "out"
    r = subprocess.run([sys.executable, "-m", "spatialmetabbench.cli", "evaluate", "--pred", str(pred), "--bundle", bundle.path,
                        "--out", str(out), "--name", "GAZE", "--quiet"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    for f in ["summary.tsv", "section_scores.tsv", "metabolite_scores.tsv", "endpoints.tsv", "tost_equivalence.tsv",
              "random_set_percentiles.tsv", "leaderboard.tsv", "run_info.json", "summary.png"]:
        assert (out / f).exists(), f
    s = pd.read_csv(out / "summary.tsv", sep="\t")
    p1 = s[(s.subset == "primary") & (s.statistic == "P1_median_prho_minus_best_simple")].value.iloc[0]
    L = bundle.reference("canonical_scores_long")
    c = L[(L.dataset == bundle.dataset_id) & (L.method == "GAZE") & (L.subset == "primary") & (L.metric == "P1_median_prho_minus_best_simple")].value.iloc[0]
    assert abs(p1 - c) < 1e-9                                     # via a %.17g text round trip

def test_cli_info_and_leaderboard(bundle):
    for cmd in (["info"], ["leaderboard"], ["verify"]):
        r = subprocess.run([sys.executable, "-m", "spatialmetabbench.cli", *cmd, "--bundle", bundle.path], capture_output=True, text=True)
        assert r.returncode == 0, r.stderr[-2000:]

def test_invalid_submission_rejected(bundle):
    import pytest
    from spatialmetabbench import evaluate
    with pytest.raises(ValueError):
        evaluate(pd.DataFrame({"section_id": ["nope"], "obs_id": ["x"], "HMDB0000122": [1.0]}), bundle)
    with pytest.raises(ValueError):
        evaluate(pd.DataFrame({"section_id": ["BC_525"], "obs_id": ["x"], "foo": [1.0]}), bundle)
