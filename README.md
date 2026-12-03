# SpatialMetabBench

<!-- badges: the DOI badge is a placeholder until the Zenodo DOI is minted (see ZENODO_CHECKLIST.md) -->
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![Release](https://img.shields.io/github/v/release/FADHLyemen/SpatialMetabBench)](https://github.com/FADHLyemen/SpatialMetabBench/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Example bundle: CC BY 4.0](https://img.shields.io/badge/example%20bundle-CC%20BY%204.0-lightgrey.svg)](example_bundle/desi_visium_godfrey2025/PROVENANCE.md)

**Benchmark your spatial metabolite predictions against mass-spectrometry imaging (MSI).**
SpatialMetabBench packages the evaluation harness of a benchmark of seven transcriptome-based metabolic-inference tools
(Compass, scFEA, METAFlux, scCellFie, MEBOCOST, MGFEA, GAZE) that were scored against spatial metabolomics measured on the
same or adjacent tissue sections. You submit a **prediction matrix** (spots × metabolites). SpatialMetabBench scores it
exactly as the published benchmark (version `benchmark-v2.0`) scored the seven tools, and places it next to them and next
to simple baselines.

The package ships with a ~100 MB **example bundle** (Godfrey et al. 2025, DESI-MSI + Visium on the same breast and lung
cancer sections). You do not need the 1.5 TB of raw data behind the full benchmark.

> Status: v0.2.0. One open bundle (Godfrey 2025). The canonical statistics are identical to benchmark-v2.0, and the test
> suite reproduces the canonical numbers of all 7 tools exactly (see *Reproducibility*). v0.2.0 adds the round-2 review
> fixes: true paired denominators and valid/attempted bootstrap-replicate counts in every output that reports n, a
> worst-case rule for non-estimable replicates, and a variance-corrected (GRF) spatial null as a sensitivity mode
> (see *v0.2.0 options* and `CHANGELOG.md`).

## Install

```bash
git clone https://github.com/FADHLyemen/SpatialMetabBench.git && cd SpatialMetabBench
python -m venv .venv && . .venv/bin/activate          # Python >= 3.10
pip install -e ".[test]"                              # add ,adapters for the scCellFie adapter (anndata)
# example bundle (not in git, ~96 MB): release asset of v0.2.0 (the bundle itself is unchanged since v0.1.0)
curl -LO https://github.com/FADHLyemen/SpatialMetabBench/releases/download/v0.2.0/smb_example_desi_visium_godfrey2025_v0.1.0.tar.gz
tar -xzf smb_example_desi_visium_godfrey2025_v0.1.0.tar.gz -C example_bundle/   # -> example_bundle/desi_visium_godfrey2025/
smb verify --bundle example_bundle/desi_visium_godfrey2025
pytest                                                # exact reproduction of benchmark-v2.0 (+ v0.2.0 tests); SMB_SKIP_SLOW=1 skips the GRF tests
```

The runtime dependencies are pinned minimal versions: numpy, scipy, pandas, pyarrow and matplotlib.

## Quick start

```bash
smb info        --bundle example_bundle/desi_visium_godfrey2025       # sections, spots, targets, confidence levels
smb leaderboard --bundle example_bundle/desi_visium_godfrey2025       # canonical v2.0 results of the 7 tools + baselines
smb evaluate    --pred my_predictions.tsv --bundle example_bundle/desi_visium_godfrey2025 --out results/my_method
smb baselines   --bundle example_bundle/desi_visium_godfrey2025 --out baselines/   # producer enzymes, coordinates-only
```

```python
import spatialmetabbench as smb
b = smb.load_bundle("example_bundle/desi_visium_godfrey2025")
res = smb.evaluate("my_predictions.tsv", b, name="my_method")
res.summary()            # tidy headline table
res.to_dir("results/my_method")   # TSVs + summary.png
```

The executed tutorial is in `tutorial/tutorial.ipynb` (HTML: `tutorial/tutorial.html`).

## What to submit

The input is a table (`.tsv`, `.csv`, `.parquet`) with one row per spot. It has the columns `section_id` and `obs_id` (the
bundle's spot ids; see `Bundle.obs`), followed by **one column per predicted entity**:

| entity ids | example | how they are matched to MSI features |
|---|---|---|
| bundle feature ids | `mz_303.23225` | used as given (feature-level predictions, e.g. from the tool adapters) |
| Human-GEM (Human1) metabolite ids | `MAM01362` (compartment suffix ignored) | z-scored within each section; a feature receives the mean z-score of all entities whose ids intersect its candidate annotations |
| HMDB ids | `HMDB0000122` | as above, directly or via Human-GEM HMDB cross-references |

Rules:
- Predict **every target spot of a section**. A feature is evaluated in a section only if its prediction is finite at all of the section's spots.
- Higher values must mean higher predicted abundance. The expected sign is +.
- Only within-section spatial patterns are scored. Scale and offset per section are irrelevant, because the scores are rank-based.

## What is computed (benchmark-v2.0)

For every metabolite × section, the harness computes:
- Spearman ρ and **partial (beyond-anatomy) Spearman ρ**. For partial ρ, tissue-domain indicators are regressed out of the predicted and the measured rank maps.
- A **Moran spectral randomisation (MSR)** null of 1,000 sign-randomised surrogates of the predicted map (kNN k = 6), which preserves its spatial autocorrelation. The null gives one-sided p-values and the within-section variance used for pooling.
- Exclusions: sections with < 200 spots, and metabolites detected in < 10% of a section's spots.

For every metabolite, sections are pooled by **DerSimonian–Laird** random effects on Fisher z, and Benjamini–Hochberg q is computed across metabolites.

Per dataset, three subsets are reported: `primary` (registration-QC-passing sections), `all_sections` and `high_confidence` (annotation level A/B). The dataset-level statistics are:
- median pooled ρ and partial ρ with a 2,000-bootstrap CI, and the fraction of metabolites with q < 0.10;
- **P1**: median pooled partial ρ minus that of the best simple baseline, with a paired-bootstrap CI. The candidate baselines are
  - **B-enzyme_producers**, the mean expression of the metabolite's producer genes;
  - **B-random95**, the 95th percentile over 100 expression-matched random gene sets, each pooled exactly like a tool.
- **P2**: the fraction of metabolites with pooled partial ρ > 0 at q < 0.10.
- **B-random50**: the median random gene set. It is the "typical random predictor".

Post-hoc analyses, added after review:
- the **percentile** of the submission within its own 100 random-set values: mean u with a bootstrap CI and a KS test against uniform. 0.5 = chance.
- **TOST equivalence** of the median pooled partial ρ with B-random50 and with producer enzymes. The margins are 0.05 and 0.025, and the 90% CI comes from a metabolite bootstrap.

### v0.2.0 options (POST-HOC, round-2 review)

```bash
smb evaluate --pred my_predictions.tsv --bundle example_bundle/desi_visium_godfrey2025 --out results/my_method \
             --nonestimable-rule worst_case --sensitivity grf --grf-cache .grf_cache
```

- **Denominators.** Every n is a true count. TOST rows report `n_paired_metabolites` (finite method *and* comparator);
  `n_metabolites_universe` is the size of the fixed metabolite universe the bootstrap resamples (v0.1.0 reported it as
  `n_metabolites`, which is not a sample size). P1 and P2 report their paired n, and the leaderboard adds `n_P1_paired`.
- **Bootstrap replicates.** Bootstrapped statistics report attempted and valid replicates (`n_attempted`/`n_valid` in TOST,
  `n_boot_attempted`/`n_boot_valid` in `summary.tsv`, `dataset_scores.tsv`, `endpoints.tsv`). A replicate is non-estimable
  when it has < 3 paired metabolites (e.g. scFEA on Godfrey: 1,733 of 2,000 valid).
- **`--nonestimable-rule`.** `conditional` (default, = benchmark-v2.0) drops non-estimable replicates. `worst_case` counts
  them against the claim (−∞ for the lower and +∞ for the upper percentile), so a cell with > 5% non-estimable replicates
  cannot be declared equivalent. Both intervals and calls are always reported (`*_conditional`, `*_worst_case`).
- **`--sensitivity grf`.** The canonical MSR null underestimates the variance of a correlation between two smooth maps, and the
  bias differs between methods. This mode re-estimates every section-level variance from an exponential+nugget Gaussian random
  field fitted to the prediction map (six distance-band Moran statistics, exact residualisation traces). The comparators
  (producer enzymes, the 100 random sets) get the same treatment from the bundle. It then recomputes median partial ρ, P1, the
  deltas vs B-random50 and producer enzymes, TOST (both rules) and P2 (`sensitivity_grf_*.tsv`). This is benchmark-v3.0-null
  variant (c), *best available, not calibrated*: report it as a sensitivity analysis, never as the headline. The first run
  builds the comparator maps (a few minutes on 4 cores); `--grf-cache` stores them.

Main outputs of `evaluate` / `smb evaluate`:

| file | content |
|---|---|
| `summary.tsv` | one row per subset × headline statistic |
| `section_scores.tsv` | per metabolite × section statistics |
| `metabolite_scores.tsv` | per metabolite pooled statistics |
| `endpoints.tsv` | P1, P2 |
| `random_set_percentiles.tsv` | percentile u per metabolite |
| `tost_equivalence.tsv` | TOST equivalence results (paired n, valid/attempted replicates, conditional and worst-case CIs and calls) |
| `leaderboard.tsv` | submission next to the canonical tools and baselines |
| `summary.png` | summary figure |
| `sensitivity_grf_*.tsv` | only with `--sensitivity grf`: endpoints, TOST, descriptor coverage and per-map v_c under the GRF null |

## Example bundle: Godfrey 2025 (canonical v2.0 results, primary sections)

7 sections from 6 patients, of which 4 pass registration QC (≤ 110 µm), 14,816 Visium spots and 416 DESI-MSI features
(annotation levels: 12 B, 7 C, 397 D). 154 features have producer gene sets. Output of `smb leaderboard` (median pooled
partial ρ [95% CI]; P1 vs best simple baseline):

| method | median partial ρ | P1 | n P1 (paired) | P2 | mean percentile u | n (pooled) |
|---|---|---|---|---|---|---|
| Compass | −0.008 [−0.022, 0.010] | −0.022 [−0.070, 0.002] | 25 | 0.000 | 0.466 | 26 |
| scFEA | 0.016 [−0.193, 0.111] | −0.056 [−0.327, 0.224] | 5 | 0.000 | 0.596 | 5 |
| METAFlux | −0.004 [−0.010, 0.001] | −0.022 [−0.066, −0.012] | 29 | 0.030 | 0.437 | 33 |
| scCellFie | −0.000 [−0.016, 0.040] | −0.011 [−0.026, 0.018] | 16 | 0.062 | 0.679 | 16 |
| MEBOCOST | −0.004 [−0.009, 0.011] | −0.019 [−0.038, −0.002] | 24 | 0.080 | 0.542 | 25 |
| MGFEA | −0.012 [−0.027, 0.007] | −0.031 [−0.074, −0.006] | 28 | 0.000 | 0.437 | 31 |
| GAZE | −0.010 [−0.017, 0.009] | −0.022 [−0.041, 0.001] | 30 | 0.000 | 0.496 | 32 |
| B-enzyme_producers | 0.047 [0.038, 0.073] | | | | 0.551 | 145 |
| B-random50 / B-random95 | 0.050 / 0.082 | | | | | 145 |
| ceiling_ridge (supervised, leave-patient-out) | 0.052 [0.042, 0.063] | 0.043 [0.025, 0.068] | 145 | 0.406 | 0.890 | 416 |

*n (pooled)*: metabolites with a pooled partial ρ for the method. *n P1 (paired)*: metabolites with finite values for the method
and both simple baselines; this is the denominator of P1. The TOST tables report their own paired n (e.g. Compass 25, scFEA 5)
and valid replicates (scFEA 1,733 of 2,000 under the metabolite bootstrap). Before v0.2.0 the TOST n was the universe size, 416.

## Baselines

`spatialmetabbench.baselines` regenerates the v2.0 baselines from the bundle:
- `producer_enzymes(bundle)`: B-enzyme_producers.
- `matched_random_sets(bundle)`: the 100 random gene sets per feature, with the canonical seeds. `random_set_prediction(bundle, j)` gives the prediction of set j, and `random_set_section_stats(bundle)` gives the MSR statistics from which B-random95 / B-random50 are pooled.
- `coordinates_only(bundle)`: a post-hoc supervised ridge on spatial coordinates with quadratic terms and 0.5-mm RBFs. It is trained with the canonical v2.0 folds: leave-one-donor-out, and for single-donor blocks 5-fold spatial blocks with a 200-µm buffer. `folds_table(bundle)` gives the folds, so that supervised submissions can respect them.

## Tool adapters

`spatialmetabbench.adapters.predict(tool, raw_output, bundle, section_id)` converts a tool's raw output for one section into
the feature-level matrix the benchmark scored. `docs/adapters.md` lists, for each tool:
- the version and commit;
- the exact per-unit command and configuration (with the recorded run-log rows);
- the wrapper scripts and environment locks used.

Mappings at a glance:
- **METAFlux** is scored by its **exchange flux**. This is the v2.0 correction: v1.2 used net S·v, which is ≈ 0 by construction.
- **Compass**: net reaction potential of producing minus consuming reactions.
- **scFEA**: metabolite balance.
- **scCellFie**: maximum activity over the producing reactions.
- **MEBOCOST, MGFEA, GAZE**: their metabolite outputs.

## Reproducibility

- `tests/test_reproduce_canonical.py` re-scores the 7 tools' stored predictions. It requires the following to equal the canonical benchmark-v2.0 values:
  - every section-level statistic, including all MSR p-values;
  - every pooled metabolite row;
  - every dataset median and CI, P1 and P2;
  - the percentile summary and TOST.

  Count-based quantities must be identical; continuous ones must agree within 1e-10 (floating-point round-off).
- The MSR null depends on the eigenvectors of the spatial-weight matrix. In degenerate eigenspaces, BLAS/LAPACK builds return different (equally valid) bases. The bundle therefore stores the canonical vectors of those eigenspaces (≤ 13 per section) and substitutes them, which makes results BLAS-independent.
- Verified on MKL 2026.1 (the canonical build) and OpenBLAS 0.3.33.
- v0.2.0 tests: `tests/test_stats_v3.py` checks the paired denominators, valid-replicate counts and both rules against the
  benchmark's statistics-v3 tables; `tests/test_sensitivity_grf.py` checks the GRF maps and endpoints against the benchmark's
  null-v3 tables (reference values in `tests/data/`). Test logs: `test_reports/v0.2.0/`.
- The coordinates-only ridge is exact on the canonical build. On other builds it agrees to ≤ 1e-4 in ρ, because of a float32 eigendecomposition inside the ridge.

## Data, licences and citing

- Software: MIT (`LICENSE`).
- Example bundle: CC-BY-4.0 derived data. The source data are CC0-1.0 (Harvard Dataverse doi:10.7910/DVN/GZFCWC).
- Gene sets and identifier maps derive from Human-GEM (CC-BY-4.0).
- `data_manifest.tsv` lists every dataset of the full benchmark with its licence and whether it can be redistributed as a bundle.
- KPMP data and non-commercial-licence data are not redistributed.
- The bundle's `example_predictions/` and `example_raw/` are outputs of the benchmarked tools run on the CC0 source data. They
  are redistributed with attribution: cite the tool (see `docs/adapters.md`). Tool licences: Compass, MEBOCOST BSD-3-Clause;
  METAFlux, scCellFie, MGFEA, GAZE MIT; scFEA is free for academic, non-commercial use (no scFEA code is redistributed here).
- Provenance records under `adapters/` and `tools/build_bundle/` are redacted (site paths replaced by placeholders;
  `adapters/REDACTION.md`). The release audit is in `RELEASE_AUDIT.md`.

Please cite the benchmark (`CITATION.cff`; the software DOI will be added after Zenodo archiving, see `ZENODO_CHECKLIST.md`). If you use the example bundle, also cite:
- Godfrey TM *et al.* Integrating ambient ionization mass spectrometry imaging and spatial transcriptomics on the same cancer tissues to identify RNA–metabolite correlations. *Angew Chem Int Ed* 64, e202502028 (2025). doi:10.1002/anie.202502028
- Robinson JL *et al.* An atlas of human metabolism. *Sci Signal* 13, eaaz1482 (2020). doi:10.1126/scisignal.aaz1482 (Human-GEM)
- When you compare to a benchmarked tool, cite that tool's original publication as well (see `docs/adapters.md`).

## Repository layout

```
src/spatialmetabbench/        package (bundle, evaluate, baselines, report, cli, adapters/, stats_v3, sensitivity_grf,
                              _harness/ = vendored v2.0 harness, unchanged)
tests/                        pytest suite (exact reproduction of canonical v2.0 numbers; v0.2.0 stats-v3 and GRF tests; tests/data/)
tutorial/                     executed tutorial notebook (+ HTML)
docs/adapters.md              tool adapters: commands, configs, mappings
adapters/                     recorded wrappers, env locks, run-log excerpts of the 7 tools
example_bundle/               example bundle (release asset; PROVENANCE.md, SHA256SUMS)
tools/build_bundle/           how the bundle was exported from the canonical pipeline (provenance only)
Snakefile                     workflow: baselines + evaluation of all prediction files + leaderboard
data_manifest.tsv             datasets of the full benchmark, licences, redistribution status
```
