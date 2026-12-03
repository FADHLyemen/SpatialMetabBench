# Reference values for the v0.2.0 tests (POST-HOC, round-2 review)

Small tables copied verbatim from the benchmark's statistics-v3 and null-v3 outputs (Godfrey 2025 dataset only; no raw data):

| file | source in the benchmark project | used by |
|---|---|---|
| `stats_v3_godfrey_metabolite_bootstrap.tsv` | `results/stats_v3/robustness_bootstrap_v3.tsv` (scheme `metabolite`, deltas of the 7 tools) | `tests/test_stats_v3.py` |
| `stats_v3_godfrey_tost.tsv` | `results/stats_v3/tost_equivalence_v3.tsv` (bootstrap `metabolite`) | `tests/test_stats_v3.py` |
| `null_v3_godfrey_endpoints.tsv` | `results/null_v3/endpoints_null_v3.tsv` (variants `canonical`, `c_grf`; scheme `metabolite`) | `tests/test_sensitivity_grf.py` |
| `null_v3_godfrey_tost.tsv` | `results/null_v3/tost_null_v3.tsv` (variants `canonical`, `c_grf`; scheme `metabolite`) | `tests/test_sensitivity_grf.py` |
| `null_v3_godfrey_p2.tsv` | `results/null_v3/p2_null_v3.tsv` (variants `canonical`, `c_grf`) | `tests/test_sensitivity_grf.py` |
| `null_v3_godfrey_maps_tools.tsv.gz` | `results/null_v3/maps/desi_visium_godfrey2025.*.parquet` (7 tools + producer enzymes) | `tests/test_sensitivity_grf.py` |
| `null_v3_godfrey_maps_random_sets0-4.tsv.gz` | same, random gene sets 0-4 | `tests/test_sensitivity_grf.py` |
