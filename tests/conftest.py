import os, json, pytest
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
DEFAULT = os.path.join(REPO, "example_bundle", "desi_visium_godfrey2025")
RESULTS = os.environ.get("SMB_TEST_RESULTS", os.path.join(REPO, "tests", "_results"))

def pytest_configure(config):
    os.makedirs(RESULTS, exist_ok=True)

@pytest.fixture(scope="session")
def bundle():
    from spatialmetabbench import load_bundle
    p = os.environ.get("SMB_BUNDLE", DEFAULT)
    if not os.path.exists(os.path.join(p, "bundle.json")):
        pytest.skip(f"example bundle not found at {p} (set SMB_BUNDLE)")
    return load_bundle(p)

@pytest.fixture(scope="session")
def results_dir():
    return RESULTS

def record(results_dir, name, rows):
    """Append comparison rows to a TSV kept as test evidence."""
    import pandas as pd
    p = os.path.join(results_dir, name)
    df = pd.DataFrame(rows)
    df.to_csv(p, sep="\t", index=False, mode="a", header=not os.path.exists(p), float_format="%.3g")
