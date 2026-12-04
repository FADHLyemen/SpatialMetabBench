# Changelog

## 0.2.0 — 2026-12-03
Public release. Canonical statistics remain those of **benchmark-v2.0**; the exact-reproduction tests pass with the same
comparisons and tolerances as in 0.1.0. One edit in `tests/test_reproduce_canonical.py::test_tost`: the canonical TOST column
`n_metabolites` (the metabolite-universe size) is now compared against the renamed output column `n_metabolites_universe` (same
values), and two assertions were added: `call_conditional` and `ci95_excludes_0` must equal the canonical table.
Round-2 review statistics fixes (POST-HOC; benchmark statistics v3 and null v3):
- **True paired denominators.** The TOST table reported `n_metabolites` = size of the fixed metabolite universe of the dataset
  cube (416 for Godfrey) for every method. It now reports `n_paired_metabolites` (metabolites with a finite pooled value for both
  the method and the comparator; e.g. Compass 25, scFEA 5) and keeps the universe size, renamed, as `n_metabolites_universe`.
  `summary.tsv` reports the paired n for TOST rows; the leaderboard adds `n_P1_paired`.
- **Valid / attempted bootstrap replicates** in every output that reports n: TOST (`n_attempted`, `n_valid`, `pct_valid`,
  `n_nonestimable`, per-replicate paired-n median / minimum), dataset medians and P1 (`n_boot_attempted`, `n_boot_valid`),
  `summary.tsv` (`n_boot_valid`, `n_boot_attempted`).
- **Worst-case rule for non-estimable replicates**: `evaluate(..., nonestimable_rule="worst_case")` /
  `smb evaluate --nonestimable-rule worst_case` (a non-estimable replicate counts against the claim, so a cell with > 5%
  non-estimable replicates cannot be declared equivalent). Both rules are always reported (`*_conditional`, `*_worst_case`);
  the default stays `conditional` (= benchmark-v2.0).
- **Variance-corrected spatial null (sensitivity mode)**: `evaluate(..., sensitivity="grf")` / `smb evaluate --sensitivity grf`
  re-estimates the within-section variance of every map with a variogram-matched Gaussian random field (benchmark-v3.0-null
  variant c; *best available, not calibrated*) and recomputes median partial rho, P1, deltas vs B-random50 / producer enzymes,
  TOST (both rules) and P2. Comparator maps are regenerated from the bundle and can be cached (`grf_cache_dir`).
  New module `spatialmetabbench.sensitivity_grf`; outputs `sensitivity_grf_*.tsv`.
- New module `spatialmetabbench.stats_v3`. The vendored `_harness/` (benchmark-v2.0) is unchanged.
- Tests: `tests/test_stats_v3.py` (paired n, valid replicates, both rules vs the benchmark's stats-v3 tables) and
  `tests/test_sensitivity_grf.py` (GRF maps and endpoints vs the benchmark's null-v3 tables); reference values in `tests/data/`.
- Release hygiene: site-specific paths, user and host names redacted from the provenance records (`adapters/REDACTION.md`,
  `RELEASE_AUDIT.md`); `.zenodo.json`; history restarted from the cleaned tree.
- The example bundle is unchanged (`smb_example_desi_visium_godfrey2025_v0.1.0.tar.gz`, same SHA256).

## 0.1.0 — 2026-12-02
First public release of the benchmarking interface. Statistics are those of the canonical benchmark **benchmark-v2.0**.
- `spatialmetabbench` Python package (MIT): bundle loader, `evaluate()` running the v2.0 within-tissue harness (MSR null,
  partial Spearman, DerSimonian–Laird pooling, BH q, P1 vs best simple baseline (B-enzyme_producers / B-random95), P2,
  B-random50, random-set percentile (post-hoc A1), TOST equivalence (stats_v2, metabolite bootstrap)), baseline generators
  (producer enzymes, matched random gene sets, coordinates-only ridge), TSV + figure report, CLI `smb`.
- MSR eigenbasis canonicalisation: degenerate Moran eigenspaces are replaced by the stored canonical vectors, so MSR
  p-values reproduce exactly on any BLAS/LAPACK (verified on MKL 2026.1 and OpenBLAS 0.3.33).
- Adapters for the 7 benchmarked tools (Compass, scFEA, METAFlux (v2.0 exchange-flux mapping), scCellFie, MEBOCOST, MGFEA,
  GAZE) with recorded run commands, wrappers and environment locks.
- Example bundle `desi_visium_godfrey2025` (7 sections, 14,816 spots, 416 MSI features; ~100 MB; CC-BY-4.0 derived data of
  CC0 source data), including the 7 tools' feature-level predictions and canonical reference statistics.
- Tests: exact reproduction of the canonical v2.0 numbers for all 7 tools (section, metabolite, dataset, P1/P2, A1, TOST).
- Not included in 0.1.0: cross-dataset pooled estimates (need SMA, whose source licence CC BY-NC 3.0 is incompatible with an
  open bundle), unit-level tests (KPMP; data-use agreement), donor/family bootstrap TOST variants, LightGBM ceiling generator.
